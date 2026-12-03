#!/usr/bin/env python3
"""Reuse pilot diagnostics, reconstructing scale changes within each ordering."""

import importlib.util
from pathlib import Path

import numpy as np


RUN = Path(__file__).resolve().parents[1]
SOURCE = (
    RUN.parent / "ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127"
    / "analysis/plot_ordering_specific_adaptation_pilot.py"
)


def scale_tables(data):
    source = data["source_order"]
    steps = data["steps"]
    scale = data["scale"]
    accepted = data["accepted"]
    summary, changes = [], []
    events = np.zeros(len(steps), dtype=bool)
    for sign in (1, -1):
        indices = np.flatnonzero(source == sign)
        if not len(indices):
            raise ValueError(f"No proposals sourced from ordering {sign:+d}")

        # A scale update is visible the next time this ordering is used.
        before, after = indices[:-1], indices[1:]
        delta = scale[after] - scale[before]
        changed = delta != 0
        active = (steps[before] > 50_000) & (steps[before] < 100_000)
        if np.any(changed & ~active & (steps[before] != 0)):
            raise ValueError("Unexpected scale change outside the adaptation window")
        updated = changed & active
        updates = before[updated]
        events[updates] = True
        if np.any(data["posterior_order"][updates] != sign):
            raise ValueError("An ordering transition changed its source scale")
        if not np.array_equal(delta[updated] > 0, accepted[updates]):
            raise ValueError("Scale change direction disagrees with acceptance")
        up = int(accepted[updates].sum())
        summary.append({
            "ordering_sign": sign,
            "posterior_samples": int(np.count_nonzero(data["posterior_order"] == sign)),
            "proposal_steps": len(indices),
            "accepted_proposals": int(accepted[indices].sum()),
            "rm_scale_update_events": len(updates),
            "rm_scale_up_events": up,
            "rm_scale_down_events": len(updates) - up,
            "rm_update_acceptance_fraction": up / len(updates) if len(updates) else "",
            "initial_rm_scale": data["initial_rm_scale"],
            "first_proposal_scale": scale[indices[0]],
            "last_proposal_scale": scale[indices[-1]],
        })
        for i, j, difference, is_update in zip(
            before[changed], after[changed], delta[changed], updated[changed]
        ):
            changes.append({
                "preceding_proposal_step": int(steps[i]),
                "next_observation_in_source_ordering": int(steps[j]),
                "source_ordering_sign": sign,
                "scale_before": scale[i],
                "scale_after": scale[j],
                "scale_change": difference,
                "change_type": "Robbins-Monro update" if is_update else "initialization",
                "preceding_step_accepted": int(accepted[i]),
            })
    return summary, sorted(changes, key=lambda row: row["preceding_proposal_step"]), events


def plot_scale_evolution(path, preview, data, summary, _events):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(12, 6))
    for row in summary:
        sign = row["ordering_sign"]
        mask = data["source_order"] == sign
        name = "NO (positive)" if sign == 1 else "IO (negative)"
        ax.step(data["steps"][mask], data["scale"][mask], where="post",
                label=f"{name}: {row['rm_update_acceptance_fraction']:.1%} update acceptance")
    for step, name in ((3_000, "StartUpdate"), (50_000, "StartThrow"), (100_000, "EndUpdate")):
        ax.axvline(step, color="grey", linestyle=":", label=f"{name}: {step:,}")
    ax.set(title="Ordering-specific Robbins–Monro scales (23% update target)",
           xlabel="MCMC step (scale observed at proposals from each ordering)",
           ylabel="GlobalStepScale_xsec_cov", yscale="log")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path)
    fig.savefig(preview, dpi=120)
    plt.close(fig)


def main():
    spec = importlib.util.spec_from_file_location("pilot_analysis", SOURCE)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {SOURCE}")
    analysis = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analysis)
    analysis.RUN_DIR = RUN
    analysis.CHAIN = RUN / "output/burnin_window_0.root"
    analysis.LOG = RUN / "logs/local_jointfit.log"
    if "Using separate Robbins-Monro scales for the positive and negative sectors of delm2_23" not in analysis.LOG.read_text():
        raise ValueError("Run log does not confirm ordering-aware adaptation")
    analysis.PRODUCTS = tuple(
        name.replace("center_m174", "center_m90").replace("_negative_no_samples", "_negative")
        for name in analysis.PRODUCTS
    )
    plotter = analysis.load_existing_plotter()
    plot = plotter.plot

    def stage_diagnostics(records, destination):
        plot(records, destination)
        # The reused driver expects these two staging names before publishing.
        for index in (0, 3):
            output = destination / analysis.PRODUCTS[index]
            output.rename(output.with_name(output.name.replace("center_m90", "center_m174")))

    plotter.plot = stage_diagnostics
    analysis.load_existing_plotter = lambda: plotter
    analysis.scale_tables = scale_tables
    analysis.plot_scale_evolution = plot_scale_evolution
    analysis.main()


if __name__ == "__main__":
    main()
