#!/usr/bin/env python3
"""Analyze the HK1-year pilot using the established oscillation diagnostics."""

import importlib.util
import tempfile
from pathlib import Path


RUN_DIR = Path(
    "/data/neutrino02/driley/hk_umbrella_window_allocation/"
    "asimov_peak_hk1yr_ordering_adaptation_pilot_20261127"
)
SOURCE_ANALYSIS = Path(
    "/data/neutrino02/driley/hk_umbrella_window_allocation/"
    "ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127/"
    "analysis/plot_ordering_specific_adaptation_pilot.py"
)
PRODUCTS = (
    "plots/fit_0_center_m90_oscillation_diagnostics.pdf",
    "plots/fit_0_center_m90_ordering_split_diagnostics.pdf",
    "plots/global_robbins_monro_scale_evolution.pdf",
    "support/previews/fit_0_center_m90_oscillation_diagnostics.png",
    "support/previews/fit_0_center_m90_ordering_split_positive.png",
    "support/previews/fit_0_center_m90_ordering_split_negative.png",
    "support/previews/global_robbins_monro_scale_evolution.png",
    "results/ordering_proposal_acceptance.csv",
    "results/accepted_order_transitions.csv",
    "results/global_scale_summary.csv",
    "results/global_scale_changes.csv",
    "results/oscillation_parameter_diagnostics.csv",
)


def load_analysis():
    spec = importlib.util.spec_from_file_location(
        "ordering_specific_adaptation_analysis", SOURCE_ANALYSIS
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load established analysis: {SOURCE_ANALYSIS}")
    analysis = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analysis)
    analysis.RUN_DIR = RUN_DIR
    analysis.CHAIN = RUN_DIR / "output/burnin_window_0.root"
    analysis.LOG = RUN_DIR / "logs/local_jointfit.log"
    analysis.EXPECTED_STEPS = 150_000
    analysis.TARGET_ACCEPTANCE = 0.23
    analysis.START_UPDATE = 3_000
    analysis.START_THROW = 50_000
    analysis.END_UPDATE = 100_000
    return analysis


def global_scale_tables(data, analysis):
    import numpy as np

    steps = data["steps"]
    scale = data["scale"]
    delta = np.diff(scale)
    proposal_steps = steps[:-1]
    adaptive_window = (
        (proposal_steps > analysis.START_THROW)
        & (proposal_steps < analysis.END_UPDATE)
    )
    changed = delta != 0
    if np.any(adaptive_window & ~changed):
        raise ValueError("The shared Robbins-Monro scale did not change on every active step")

    rm_events = adaptive_window & changed
    rm_accepted = data["accepted"][:-1][rm_events]
    scale_up = delta[rm_events] > 0
    if not np.array_equal(scale_up, rm_accepted):
        raise ValueError("Global scale changes do not reconcile with accepted steps")

    scale_at_throw = int(np.flatnonzero(steps == analysis.START_THROW)[0])
    scale_after_setup = int(np.flatnonzero(steps == analysis.START_THROW + 1)[0])
    scale_at_update_end = int(np.flatnonzero(steps == analysis.END_UPDATE)[0])
    update_count = int(rm_events.sum())
    accepted_updates = int(scale_up.sum())
    rows = [{
        "scale_scope": "shared_global",
        "chain_steps": len(steps),
        "target_acceptance": analysis.TARGET_ACCEPTANCE,
        "initial_scale": float(scale[0]),
        "scale_at_start_throw": float(scale[scale_at_throw]),
        "scale_after_matrix_setup": float(scale[scale_after_setup]),
        "scale_after_last_adaptive_update": float(scale[scale_at_update_end]),
        "scale_at_chain_end": float(scale[-1]),
        "rm_update_proposals": update_count,
        "rm_accepted_proposals": accepted_updates,
        "rm_rejected_proposals": update_count - accepted_updates,
        "rm_update_acceptance_fraction": (
            accepted_updates / update_count if update_count else ""
        ),
        "scale_up_events": accepted_updates,
        "scale_down_events": update_count - accepted_updates,
        "note": (
            "One GlobalStepScale_xsec_cov branch was saved; the executed binary "
            "predates the ordering-aware scale changes, so no separate sector scales "
            "were recorded."
        ),
    }]

    changes = []
    for index in np.flatnonzero(changed):
        active = bool(adaptive_window[index])
        changes.append({
            "scale_recorded_at_step": int(steps[index + 1]),
            "preceding_proposal_step": int(steps[index]),
            "scale_before": float(scale[index]),
            "scale_after": float(scale[index + 1]),
            "scale_change": float(delta[index]),
            "change_type": "Robbins-Monro update" if active else "setup or initialization",
            "preceding_step_accepted": int(data["accepted"][index]),
        })
    return rows, changes, rm_events


def plot_global_scale(path, preview, data, summary, rm_events, analysis):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.backends.backend_pdf import PdfPages

    steps = data["steps"]
    scale = data["scale"]
    accepted = summary[0]["rm_accepted_proposals"]
    total = summary[0]["rm_update_proposals"]
    rate = accepted / total if total else float("nan")

    fig, ax = plt.subplots(figsize=(12, 6.5))
    ax.plot(steps, scale, color="#276FBF", linewidth=0.85,
            label="Shared global scale")
    for step, label, color in (
        (analysis.START_UPDATE, "StartUpdate = 3,000", "#777777"),
        (analysis.START_THROW, "StartThrow = 50,000", "#E07A1F"),
        (analysis.END_UPDATE, "EndUpdate = 100,000", "#111111"),
    ):
        ax.axvline(step, color=color, linestyle=":", linewidth=1.2, label=label)
    ax.set_yscale("log")
    ax.set_xlim(0, len(steps) - 1)
    ax.set_xlabel("MCMC step (scale recorded for the proposal)")
    ax.set_ylabel("GlobalStepScale_xsec_cov")
    ax.set_title(
        "Shared global Robbins-Monro scale evolution\n"
        f"scale updates: {accepted:,}/{total:,} accepted "
        f"({rate:.1%}; target {analysis.TARGET_ACCEPTANCE:.0%})"
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    with PdfPages(path) as pdf:
        pdf.savefig(fig, dpi=150)
    fig.savefig(preview, dpi=120)
    plt.close(fig)


def main():
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.backends.backend_pdf import PdfPages

    analysis = load_analysis()
    for relative in PRODUCTS:
        target = RUN_DIR / relative
        if target.exists():
            raise FileExistsError(f"Refusing to overwrite previous output: {target}")

    plotter = analysis.load_existing_plotter()
    data = analysis.read_chain(plotter)
    proposal_summary = analysis.proposal_rows(data)
    transition_summary = analysis.transition_rows(data)
    scale_summary, scale_changes, rm_events = global_scale_tables(data, analysis)
    parameter_summary = analysis.diagnostics_rows(data, plotter)

    start_parameters = data["config"]["General"]["MCMC"]["StartParameters"]
    initial_order = int(np.sign(float(start_parameters[4])))
    if initial_order != int(data["source_order"][0]):
        raise ValueError("Initial ordering does not match the first proposal's source sector")

    with tempfile.TemporaryDirectory(
        prefix=".pilot_analysis_", dir=str(RUN_DIR)
    ) as temporary:
        stage = Path(temporary)
        stage_plotter = stage / "plotter_output"
        record = {
            "job": 0,
            "center_deg": data["center_deg"],
            "steps": data["steps"].tolist(),
            "parameters": {
                name: values.tolist() for name, values in data["values"].items()
            },
        }
        plotter.plot([record], stage_plotter)

        staged_outputs = {
            PRODUCTS[0]: stage_plotter
            / "plots/fit_0_center_m90_oscillation_diagnostics.pdf",
            PRODUCTS[3]: stage_plotter
            / "support/previews/fit_0_center_m90_oscillation_diagnostics.png",
        }

        split_pdf = stage / PRODUCTS[1]
        split_pdf.parent.mkdir(parents=True, exist_ok=True)
        with PdfPages(split_pdf) as pdf:
            for sign, preview_index in ((1, 4), (-1, 5)):
                preview = stage / PRODUCTS[preview_index]
                preview.parent.mkdir(parents=True, exist_ok=True)
                analysis.plot_ordering_page(pdf, preview, data, plotter, sign)
                staged_outputs[PRODUCTS[preview_index]] = preview
        staged_outputs[PRODUCTS[1]] = split_pdf

        scale_pdf = stage / PRODUCTS[2]
        scale_pdf.parent.mkdir(parents=True, exist_ok=True)
        scale_preview = stage / PRODUCTS[6]
        scale_preview.parent.mkdir(parents=True, exist_ok=True)
        plot_global_scale(scale_pdf, scale_preview, data, scale_summary, rm_events, analysis)
        staged_outputs[PRODUCTS[2]] = scale_pdf
        staged_outputs[PRODUCTS[6]] = scale_preview

        csv_outputs = (
            (PRODUCTS[7], proposal_summary),
            (PRODUCTS[8], transition_summary),
            (PRODUCTS[9], scale_summary),
            (PRODUCTS[10], scale_changes),
            (PRODUCTS[11], parameter_summary),
        )
        for relative, rows in csv_outputs:
            staged_csv = stage / relative
            staged_csv.parent.mkdir(parents=True, exist_ok=True)
            analysis.write_csv(staged_csv, rows)
            staged_outputs[relative] = staged_csv

        if set(staged_outputs) != set(PRODUCTS):
            raise ValueError("Internal output manifest does not match expected products")
        for relative, source in staged_outputs.items():
            target = RUN_DIR / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                raise FileExistsError(f"Refusing to overwrite previous output: {target}")
            source.rename(target)

    print(f"Chain entries: {len(data['steps']):,}")
    print(f"Accepted proposals: {data['accepted_total']:,}")
    print(
        "Posterior orderings: "
        f"positive={int(np.count_nonzero(data['posterior_order'] == 1)):,}, "
        f"negative={int(np.count_nonzero(data['posterior_order'] == -1)):,}"
    )
    print(f"Proposal values saved in ROOT tree: {data['proposal_values_saved']}")
    print(
        f"Shared RM scale: {scale_summary[0]['rm_accepted_proposals']:,}/"
        f"{scale_summary[0]['rm_update_proposals']:,} accepted; "
        f"final scale={scale_summary[0]['scale_at_chain_end']:.6g}"
    )
    print(f"Diagnostics reused from: {SOURCE_ANALYSIS}")
    for relative in PRODUCTS:
        print(f"Saved {RUN_DIR / relative}")


if __name__ == "__main__":
    main()
