import importlib.util
from pathlib import Path

base = Path(__file__).resolve().parent
reference = base.parents[1] / "MO_mpihalf/rhat/run.py"
spec = importlib.util.spec_from_file_location("reference_rhat", reference)
diagnostic = importlib.util.module_from_spec(spec)
spec.loader.exec_module(diagnostic)
diagnostic.BASE = base
diagnostic.SOURCE = base.parent

if __name__ == "__main__":
    expected = {f"parallel_window_{window}_job_{job}.root"
                for window in range(60) for job in range(5)}
    found = {path.name for path in diagnostic.SOURCE.glob("parallel_window_*_job_*.root")
             if path.is_file()}
    if found != expected:
        raise RuntimeError(f"Missing jobs: {sorted(expected - found)}; unexpected: {sorted(found - expected)}")
    diagnostic.main()
