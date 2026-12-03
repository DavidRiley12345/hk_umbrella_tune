---
name: mach3-submit-jobs
description: Prepare, dry-run, launch, monitor, or resume the standard MaCh3 Snakemake workflow on Glasgow HTCondor or Compute Canada Slurm.
---

# Run MaCh3 jobs

## Use the same workflow as the user

- Interpret "run jobs" as running the standard MaCh3-batch-manager Snakemake workflow. Use the same runner, Snakefile, configuration, profile, and target that the user would use. See the [batch-manager documentation](../../../MaCh3-batch-manager/README.md).
- Identify the run directory, target, and scheduler from the request and runner configuration. If these conflict or are unclear, clarify before submitting. If the standard workflow does not support the requested site or target, report the gap rather than silently switching to raw scheduler submission or an alternative Snakefile.
- Keep Glasgow HTCondor and Compute Canada Slurm supported side by side. Use the site-specific profile and environment. For Glasgow, keep Snakemake on the workstation and use the authenticated connection to the configured submit host for the scheduler commands. Use the existing Slurm path on Compute Canada; do not apply Glasgow-specific changes to it.

## Prepare, launch, and resume

- Dry-run the intended target with the same configuration and profile before a new launch or a changed resume. Check which stages will run, the expected outputs and run directory, and any jobs already active for that runner. Submit only when requested.
- Treat CPUs per job and submission concurrency as separate settings. Use the runner's declared resources and limits, and let Snakemake queue ready jobs up to those limits. Let the scheduler decide when jobs can start.
- Report the runner, target, log location, and job IDs where available. To resume, use the same Snakemake runner and preserve completed work; do not submit duplicate jobs or rerun successful stages unnecessarily.

## Let Snakemake define completion

- Routine validation belongs in the workflow. Use its declared outputs, dependencies, and validation rules so manual and agent-launched runs produce the same results, reports, and logs for the same configuration and target. A scheduler exit code alone is not workflow completion.
- Report the results of the workflow's built-in checks. Do not select or add ad hoc validations at completion. Run additional validation only when explicitly requested. If a routine check is missing, report that gap rather than quietly substituting a one-off check.
- Smoke tests are opt-in exceptions, not the normal submission path. Run them only when requested, in an isolated workspace or existing shared-data project subdirectory outside the source repositories. Do not promote their settings, scripts, or outputs into the standard workflow.
