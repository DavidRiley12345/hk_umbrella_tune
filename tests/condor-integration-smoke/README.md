> Historical copy from [README.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-condor-smoke/README.md); original retained. Commands and relative paths may refer to the original location.

> The chains, combined files, solver outputs and logs were copied to [data storage](/data/neutrino02/driley/hk_umbrella_window_allocation/condor-integration-smoke/). The original workflow and its files remain in place.

# Glasgow HTCondor smoke workflow

This is a CPU-only integration test, not a replacement for the Compute
Canada Slurm workflow in `MaCh3-batch-manager`. It uses the batch manager's
umbrella config generator and combine script, and the workspace's Glasgow
builds of `JointFit`, `UmbrellaSolver`, and `UmbrellaPlotting`.

From `ppepc88`, authenticate to `hex-gpu` with the SSH control socket at
`~/.ssh/condor-control/hex-gpu`. Then, from this directory:

```bash
export PATH="$HOME/miniconda3/envs/mach3_core_batch/bin:$PATH"
python prepare.py  # Generate inputs for a fresh run; skip when resuming.
snakemake
```

The test uses three windows (-120, -90, -60 degrees), one 100-step burn-in
per window, and three 100-step continuations per window. Adaptation is disabled
because the production adaptation doesn't start within 100 steps. Each
chain is checked for its expected entry count before processing. Three
combined window chains feed the solver and then the plotting program.
The short chains test the plumbing, not physics convergence.
The fits use seed `0` (ROOT auto-seeding) so independent chains have
matching embedded settings for the strict combine step.

Each local Snakemake rule submits and waits for one Condor job. The default
profile sets `cores: 9` so all nine ready continuations can be queued without
waiting for a local slot. Each Condor job separately requests eight CPUs,
matching the Compute Canada fit templates. Condor decides when those jobs
can start. Each fit validates its ROOT output on the worker before Condor
transfers it to the shared run directory.

Per-job Condor submit files, output, and event logs are under `log/`.
Fit outputs are in `chains/`, merged chains in `combined/`, the solver
output in `solved.root`, and analysis PNGs in `plots/`.
