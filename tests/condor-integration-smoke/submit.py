import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile


run_dir = Path(__file__).resolve().parent
ssh = ["ssh", "-o", "BatchMode=yes", "-S", str(Path.home() / ".ssh/condor-control/hex-gpu"), "hex-gpu"]


def remote(*args):
    return subprocess.run(
        [*ssh, shlex.join(args)], check=True, text=True, stdout=subprocess.PIPE
    ).stdout


def main(name, stage, *args):
    attempt = Path(tempfile.mkdtemp(prefix=f"{name}-", dir=run_dir / "log"))
    event_log = attempt / "events.log"
    submit_file = attempt / "job.sub"
    fit_transfer = ""
    if stage == "fit":
        fit_transfer = (
            "transfer_output_files = chain.root\n"
            f'transfer_output_remaps = "chain.root={run_dir / args[1]}"\n'
        )
    submit_file.write_text(
        f"""universe = vanilla
executable = {run_dir}/worker.sh
arguments = {run_dir} {stage} {" ".join(args)}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
{fit_transfer}request_cpus = 8
request_memory = 6GB
request_disk = 512MB
batch_name = mach3-tiny-{name}
notification = Never
periodic_remove = (CurrentTime - QDate) > 1800
output = {attempt}/stdout.log
error = {attempt}/stderr.log
log = {event_log}
queue 1
"""
    )
    job = remote("condor_submit", "-terse", "-maxjobs", "1", str(submit_file)).split()[0]
    print(f"{name}: submitted {job}; logs: {attempt}", flush=True)
    try:
        remote("condor_wait", "-wait", "1800", str(event_log), job)
        if not re.search(r"\(1\) Normal termination \(return value 0\)", event_log.read_text()):
            raise RuntimeError(f"{name}: job {job} did not exit successfully; see {attempt}")
    except (Exception, KeyboardInterrupt):
        subprocess.run([*ssh, f"condor_rm {job}"], check=False)
        raise


if __name__ == "__main__":
    os.chdir(run_dir)
    main(*sys.argv[1:])
