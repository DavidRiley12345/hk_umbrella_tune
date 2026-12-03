---
name: gather
description: Gather the most useful plots from a test or investigation into tests/<test-name>, with an explanatory report and links to the original data outputs.
---

# Gather an investigation

Use this workflow when the user requests `/gather` or asks to collect the
interesting plots and results of an investigation.

1. Identify the investigation from the current conversation and project status.
   If the intended test is unclear, ask. Otherwise choose a descriptive
   date-prefixed name, such as `2026-11-18-dcp-window-mixing`.
2. Create `tests/<test-name>/` at the workspace root, outside the three
   source repositories. Do not mix unrelated tests. If the destination
   already exists, preserve its contents; do not overwrite without approval.
3. Inspect the existing results and their completion metadata. Select a small,
   useful set of finished plots covering the main result, controls and caveats.
   Copy the PDFs into `plots/` directly; do not move originals or copy large
   chains. Keep logs in `log/` and any other support files in subfolders.
   Gathering does not authorize rerunning analyses, launching jobs, changing
   production code or regenerating plots.
4. Write `README.md` containing:
   - question, collection date, dataset and selection;
   - links to every collected plot, each with a short explanation;
   - main measured findings and limitations, distinguishing evidence from
     hypotheses;
   - links to the original data outputs, tables, diagnostic ROOT directories,
     manifests, configurations, scripts and logs needed to reproduce the plots;
   - exact fractions/jobs included and any pending outputs or stale plots.
   Use relative links within the collection and explicit absolute links to
   external data. State that external links require access to the original
   storage and that this is a snapshot, not an automatic refresh.
5. Save `support/plot_sources.csv` recording each copied plot's relative path,
   original absolute path and SHA-256. Verify copies match their sources and
   report links resolve. Do not claim scientific revalidation merely from
   successful copying.
6. Add a brief link to the collection in `status.md` if that report exists.
   Return a link to the collection README and note any missing results.

Scope: this skill is installed for this workspace. It does not silently
change global preferences or reorganize other projects.
