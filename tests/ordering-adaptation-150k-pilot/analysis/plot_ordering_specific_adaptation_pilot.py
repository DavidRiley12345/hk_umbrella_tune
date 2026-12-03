#!/usr/bin/env python3
"""Plot and summarize the completed ordering-specific adaptation pilot."""

import csv
import importlib.util
import math
import re
import shutil
import tempfile
from pathlib import Path


RUN_DIR = Path(
    "/data/neutrino02/driley/hk_umbrella_window_allocation/"
    "ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127"
)
CHAIN = RUN_DIR / "ordering_specific_adaptation_23pct_150k_throw50k_end100k.root"
LOG = RUN_DIR / "logs/ordering_specific_adaptation_23pct_150k_throw50k_end100k.log"
EXISTING_PLOTTER = Path(
    "/data/neutrino02/driley/hk_umbrella_window_allocation/"
    "adaptive_matrix_handoff/oscillation_all_adapt_3x20k/"
    "analysis/plot_oscillation_diagnostics.py"
)

EXPECTED_STEPS = 150_000
TARGET_ACCEPTANCE = 0.23
START_UPDATE = 3_000
START_THROW = 50_000
END_UPDATE = 100_000
OSCILLATION_PARAMETER_ORDER = (
    "sin2th_12",
    "sin2th_23",
    "sin2th_13",
    "delm2_12",
    "delm2_23",
    "delta_cp",
    "baseline",
    "density",
)

PRODUCTS = (
    "plots/fit_0_center_m174_oscillation_diagnostics.pdf",
    "plots/fit_0_center_m174_ordering_split_diagnostics.pdf",
    "plots/ordering_specific_scale_evolution.pdf",
    "support/previews/fit_0_center_m174_oscillation_diagnostics.png",
    "support/previews/fit_0_center_m174_ordering_split_positive.png",
    "support/previews/fit_0_center_m174_ordering_split_negative_no_samples.png",
    "support/previews/ordering_specific_scale_evolution.png",
    "results/ordering_proposal_acceptance.csv",
    "results/accepted_order_transitions.csv",
    "results/ordering_scale_summary.csv",
    "results/ordering_scale_changes.csv",
    "results/oscillation_parameter_diagnostics.csv",
)


def load_existing_plotter():
    spec = importlib.util.spec_from_file_location(
        "existing_oscillation_diagnostics_plotter", EXISTING_PLOTTER
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load existing plotter: {EXISTING_PLOTTER}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_chain(plotter):
    import numpy as np
    import ROOT
    import yaml

    ROOT.gROOT.SetBatch(True)
    root_file = ROOT.TFile.Open(str(CHAIN), "READ")
    if (
        not root_file
        or root_file.IsZombie()
        or root_file.TestBit(ROOT.TFile.kRecovered)
    ):
        raise ValueError(f"Cannot read complete ROOT file: {CHAIN}")

    macro = root_file.Get("MaCh3_Config")
    tree = root_file.Get("posteriors")
    if not macro or not tree or tree.GetEntries() != EXPECTED_STEPS:
        raise ValueError("Missing embedded config/posteriors or unexpected chain length")

    config = yaml.safe_load(
        "\n".join(str(line.GetString()) for line in macro.GetListOfLines())
    )
    mcmc = config["General"]["MCMC"]
    settings = config["AdaptionOptions"]["Settings"]
    umbrella = mcmc["Multicanonical"]["Umbrella"]
    if (
        int(mcmc["NSteps"]) != EXPECTED_STEPS
        or settings["OrderingParameter"] != "delm2_23"
        or not settings["UseRobbinsMonro"]
        or not math.isclose(float(settings["TargetAcceptance"]), TARGET_ACCEPTANCE)
        or int(settings["StartUpdate"]) != START_UPDATE
        or int(settings["StartThrow"]) != START_THROW
        or int(settings["EndUpdate"]) != END_UPDATE
    ):
        raise ValueError("Embedded run configuration does not match the pilot settings")

    center_deg = math.degrees(float(umbrella["UmbrellaMean"]))
    expected_branches = (
        "step",
        "delm2_23",
        "GlobalStepScale_xsec_cov",
    ) + tuple(name for name, _ in plotter.PARAMS)
    if any(not tree.GetBranch(name) for name in expected_branches):
        raise ValueError("The ROOT tree is missing a required step, scale, or parameter branch")

    state_names = [
        branch.GetName()
        for branch in tree.GetListOfBranches()
        if re.fullmatch(r"param_[0-9]+", branch.GetName())
        or branch.GetName() in OSCILLATION_PARAMETER_ORDER
    ]
    if len(state_names) < len(OSCILLATION_PARAMETER_ORDER):
        raise ValueError("Could not identify all saved parameter-state branches")

    branches = list(dict.fromkeys(
        list(expected_branches)
        + ["GlobalStepScale_xsec_cov", "accProb", "LogL"]
        + state_names
    ))
    arrays = ROOT.RDataFrame("posteriors", str(CHAIN)).AsNumpy(branches)
    steps = np.asarray(arrays["step"], dtype=np.int64)
    if (
        len(steps) != EXPECTED_STEPS
        or steps[0] != 0
        or np.any(np.diff(steps) != 1)
    ):
        raise ValueError("Expected one consecutive saved posterior row per step, starting at 0")

    values = {
        name: np.asarray(arrays[name], dtype=np.float64)
        for name, _ in plotter.PARAMS
    }
    if any(not np.all(np.isfinite(series)) for series in values.values()):
        raise ValueError("Nonfinite oscillation parameter values in the chain")

    states = np.column_stack([
        np.asarray(arrays[name], dtype=np.float64) for name in state_names
    ])
    if not np.all(np.isfinite(states)):
        raise ValueError("Nonfinite values found in saved parameter-state branches")

    ordering_values = np.asarray(arrays["delm2_23"], dtype=np.float64)
    if np.any(~np.isfinite(ordering_values)) or np.any(ordering_values == 0):
        raise ValueError("The ordering parameter contains zero or nonfinite values")
    posterior_order = np.sign(ordering_values).astype(np.int8)

    start_parameters = mcmc["StartParameters"]
    order_index = OSCILLATION_PARAMETER_ORDER.index("delm2_23")
    initial_order = int(np.sign(float(start_parameters[order_index])))
    if initial_order == 0:
        raise ValueError("The configured starting ordering is zero")
    source_order = np.empty(EXPECTED_STEPS, dtype=np.int8)
    source_order[0] = initial_order
    source_order[1:] = posterior_order[:-1]

    # The posterior tree stores accepted states, not an accepted/rejected flag.
    # Infer later accepts from state changes and recover step 0 from the run log's
    # authoritative total, then require an exact match to that total.
    accepted_match = re.findall(r"(\d+) steps were accepted\.", LOG.read_text())
    if not accepted_match:
        raise ValueError(f"Missing final accepted-step count in {LOG}")
    accepted_total = int(accepted_match[-1])
    accepted = np.zeros(EXPECTED_STEPS, dtype=bool)
    accepted[1:] = np.any(states[1:] != states[:-1], axis=1)
    first_accept = accepted_total - int(accepted[1:].sum())
    if first_accept not in (0, 1):
        raise ValueError(
            "Posterior state changes do not reconcile with the logged accepted-step total"
        )
    accepted[0] = bool(first_accept)
    if int(accepted.sum()) != accepted_total:
        raise ValueError("Could not reconcile per-step acceptance with the run log")

    scale = np.asarray(arrays["GlobalStepScale_xsec_cov"], dtype=np.float64)
    if not np.all(np.isfinite(scale)) or np.any(scale <= 0):
        raise ValueError("The saved global step scale contains invalid values")

    proposal_values_saved = bool(tree.GetBranch("delm2_23_Prop"))
    root_file.Close()
    return {
        "config": config,
        "steps": steps,
        "center_deg": center_deg,
        "values": values,
        "posterior_order": posterior_order,
        "source_order": source_order,
        "accepted": accepted,
        "accepted_total": accepted_total,
        "state_branch_count": len(state_names),
        "scale": scale,
        "initial_rm_scale": float(scale[1]),
        "proposal_values_saved": proposal_values_saved,
    }


def write_csv(path, rows):
    if not rows:
        raise ValueError(f"Refusing to write an empty table: {path}")
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def display_values(name, values, center_deg):
    import numpy as np

    values = np.asarray(values, dtype=np.float64)
    if name == "delta_cp":
        center_rad = math.radians(center_deg)
        return np.rad2deg(np.angle(np.exp(1j * (values - center_rad))))
    return values


def conditional_acf(values, mask, circular, max_lag=5_000):
    import numpy as np

    values = np.asarray(values, dtype=np.float64)
    mask = np.asarray(mask, dtype=bool)
    n = len(values)
    selected = int(mask.sum())
    if selected == 0:
        return None

    if circular:
        components = np.column_stack((np.cos(values), np.sin(values)))
    else:
        components = values[:, None]
    means = components[mask].mean(axis=0)
    centered = components - means
    centered[~mask] = 0.0
    variance = float(np.sum(np.sum(centered[mask] ** 2, axis=1)) / selected)
    if not math.isfinite(variance) or variance <= 0:
        return None

    fft_size = 1 << (2 * n - 1).bit_length()
    mask_spectrum = np.fft.rfft(mask.astype(np.float64), n=fft_size)
    pair_counts = np.fft.irfft(
        mask_spectrum * mask_spectrum.conjugate(), n=fft_size
    )[: min(max_lag + 1, n)]
    cross_products = np.zeros_like(pair_counts)
    for column in range(centered.shape[1]):
        spectrum = np.fft.rfft(centered[:, column], n=fft_size)
        cross_products += np.fft.irfft(
            spectrum * spectrum.conjugate(), n=fft_size
        )[: len(pair_counts)]

    acf = np.full(len(pair_counts), np.nan, dtype=np.float64)
    valid = pair_counts > 0
    acf[valid] = cross_products[valid] / pair_counts[valid] / variance
    acf[0] = 1.0
    return acf


def diagnostics_rows(data, plotter):
    import numpy as np

    rows = []
    scopes = (
        ("all_saved_states", None),
        ("positive_sector", 1),
        ("negative_sector", -1),
    )
    for scope, sign in scopes:
        mask = (
            np.ones(EXPECTED_STEPS, dtype=bool)
            if sign is None
            else data["posterior_order"] == sign
        )
        count = int(mask.sum())
        for name, _ in plotter.PARAMS:
            values = data["values"][name]
            displayed = display_values(name, values[mask], data["center_deg"])
            if count == 0:
                rows.append({
                    "scope": scope,
                    "ordering_sign": "" if sign is None else sign,
                    "parameter": name,
                    "samples": 0,
                    "mean_display_units": "",
                    "sd_display_units": "",
                    "q05_display_units": "",
                    "median_display_units": "",
                    "q95_display_units": "",
                    "changed_adjacent_transitions": "",
                    "integrated_autocorrelation_time": "",
                    "ess_estimate_all_chain_only": "",
                    "acf_last_lag": "",
                    "acf_status": "no_samples",
                })
                continue

            circular = name == "delta_cp"
            if sign is None:
                acf = plotter.normalized_acf(values, circular)
            else:
                acf = conditional_acf(values, mask, circular)
            tau, last_lag, acf_status = plotter.integrated_acf(acf)
            adjacent = mask[:-1] & mask[1:]
            changed = adjacent & (np.diff(values) != 0)
            quantiles = np.quantile(displayed, [0.05, 0.5, 0.95])
            rows.append({
                "scope": scope,
                "ordering_sign": "" if sign is None else sign,
                "parameter": name,
                "samples": count,
                "mean_display_units": float(np.mean(displayed)),
                "sd_display_units": float(np.std(displayed, ddof=1)),
                "q05_display_units": float(quantiles[0]),
                "median_display_units": float(quantiles[1]),
                "q95_display_units": float(quantiles[2]),
                "changed_adjacent_transitions": int(np.count_nonzero(changed)),
                "integrated_autocorrelation_time": "" if tau is None else tau,
                "ess_estimate_all_chain_only": (
                    len(values) / tau if sign is None and tau else ""
                ),
                "acf_last_lag": "" if last_lag is None else last_lag,
                "acf_status": acf_status,
            })
    return rows


def proposal_rows(data):
    import numpy as np

    phases = (
        ("all_steps", 0, EXPECTED_STEPS),
        ("before_start_update", 0, START_UPDATE),
        ("start_update_to_start_throw", START_UPDATE, START_THROW),
        ("start_throw_to_end_update", START_THROW, END_UPDATE),
        ("after_end_update", END_UPDATE, EXPECTED_STEPS),
    )
    posterior_counts = {
        sign: int(np.count_nonzero(data["posterior_order"] == sign))
        for sign in (1, -1)
    }
    rows = []
    for phase, low, high in phases:
        phase_mask = (data["steps"] >= low) & (data["steps"] < high)
        for sign in (1, -1):
            mask = phase_mask & (data["source_order"] == sign)
            proposed = int(mask.sum())
            accepted = int(data["accepted"][mask].sum())
            rows.append({
                "phase": phase,
                "ordering_sign_at_proposal_start": sign,
                "proposed_steps": proposed,
                "accepted_steps": accepted,
                "rejected_steps": proposed - accepted,
                "acceptance_fraction": accepted / proposed if proposed else "",
                "posterior_states_in_this_ordering": posterior_counts[sign],
            })
    return rows


def transition_rows(data):
    rows = []
    for source in (1, -1):
        for destination in (1, -1):
            mask = (
                data["accepted"]
                & (data["source_order"] == source)
                & (data["posterior_order"] == destination)
            )
            rows.append({
                "source_ordering_sign": source,
                "accepted_destination_ordering_sign": destination,
                "accepted_transitions": int(mask.sum()),
            })
    return rows


def scale_tables(data):
    import numpy as np

    steps = data["steps"]
    source_order = data["source_order"]
    scale = data["scale"]
    accepted = data["accepted"]
    delta = np.diff(scale)
    update_step = steps[:-1]
    rm_window = (update_step > START_THROW) & (update_step < END_UPDATE)
    rm_events = rm_window & (delta != 0)
    rm_accepted = accepted[:-1][rm_events]
    rm_up = delta[rm_events] > 0

    if not np.array_equal(rm_up, rm_accepted):
        raise ValueError("Scale-change direction does not match accepted/rejected states")

    updates = []
    for sign in (1, -1):
        sign_updates = rm_events & (source_order[:-1] == sign)
        n_updates = int(sign_updates.sum())
        n_up = int(np.count_nonzero(sign_updates & (delta > 0)))
        n_down = int(np.count_nonzero(sign_updates & (delta < 0)))
        source_mask = source_order == sign
        observed_indices = np.flatnonzero(source_mask)
        if len(observed_indices):
            scale_at_first = float(scale[observed_indices[0]])
            scale_at_last = float(scale[observed_indices[-1]])
            scale_at_end_update = float(
                scale[observed_indices[steps[observed_indices] < END_UPDATE][-1]]
            )
            note = "Measured from GlobalStepScale_xsec_cov in the chain"
        else:
            scale_at_first = ""
            scale_at_last = ""
            scale_at_end_update = data["initial_rm_scale"]
            note = (
                "No proposals sourced from this sector; initial scale is inferred "
                "from the shared Robbins-Monro initialization and no updates are observed"
            )
        updates.append({
            "ordering_sign": sign,
            "posterior_samples": int(np.count_nonzero(data["posterior_order"] == sign)),
            "proposal_steps": int(source_mask.sum()),
            "accepted_proposals": int(accepted[source_mask].sum()),
            "overall_acceptance_fraction": (
                float(accepted[source_mask].mean()) if source_mask.any() else ""
            ),
            "rm_scale_update_events": n_updates,
            "rm_scale_up_events": n_up,
            "rm_scale_down_events": n_down,
            "rm_update_acceptance_fraction": n_up / n_updates if n_updates else "",
            "first_proposal_scale": scale_at_first,
            "last_proposal_scale": scale_at_last,
            "scale_at_end_update": scale_at_end_update,
            "inferred_initial_rm_scale": data["initial_rm_scale"],
            "note": note,
        })

    change_rows = []
    for index in np.flatnonzero(delta != 0):
        prev_index = int(index)
        next_index = prev_index + 1
        active_rm = bool(rm_window[prev_index])
        change_rows.append({
            "scale_recorded_at_step": int(steps[next_index]),
            "preceding_proposal_step": int(steps[prev_index]),
            "proposal_source_ordering_sign": int(source_order[prev_index]),
            "scale_before": float(scale[prev_index]),
            "scale_after": float(scale[next_index]),
            "scale_change": float(delta[prev_index]),
            "change_type": "Robbins-Monro update" if active_rm else "initialization or setup",
            "preceding_step_accepted": int(accepted[prev_index]),
        })
    return updates, change_rows, rm_events


def plot_ordering_page(writer, preview, data, plotter, sign):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    mask = data["posterior_order"] == sign
    count = int(mask.sum())
    label = "positive" if sign > 0 else "negative"
    if count == 0:
        fig = plt.figure(figsize=(11, 8))
        fig.suptitle(f"{label.capitalize()} $\\Delta m^2_{{23}}$ sector: no samples")
        fig.text(
            0.5,
            0.5,
            "No saved posterior states are in this ordering. "
            "The chain contains only positive $\\Delta m^2_{23}$ states, "
            "so a negative-ordering trace, histogram, and autocorrelation "
            "cannot be estimated.",
            ha="center",
            va="center",
            wrap=True,
            fontsize=13,
        )
        fig.savefig(preview, dpi=120)
        writer.savefig(fig)
        plt.close(fig)
        return

    steps = data["steps"]
    fig, axes = plt.subplots(
        6,
        3,
        figsize=(18, 15),
        squeeze=False,
        gridspec_kw={"width_ratios": [2.4, 1.0, 1.4]},
    )
    fig.suptitle(
        f"Fit 0 | {label} $\\Delta m^2_{{23}}$ sector | "
        f"centre {data['center_deg']:+g}° | {count:,} saved states",
        fontsize=14,
    )
    for column, title in enumerate(
        ("Trace (original MCMC steps)", "Conditional histogram", "Conditional ACF")
    ):
        axes[0, column].set_title(title, fontsize=10)

    for row, (name, parameter_label) in enumerate(plotter.PARAMS):
        values = data["values"][name]
        circular = name == "delta_cp"
        displayed_all = display_values(name, values, data["center_deg"])
        trace = displayed_all.copy()
        trace[~mask] = np.nan
        if circular:
            jumps = np.abs(np.diff(displayed_all)) > 180
            trace[1:][jumps] = np.nan

        trace_ax, hist_ax, acf_ax = axes[row]
        trace_ax.plot(steps, trace, linewidth=0.45, rasterized=True)
        trace_ax.grid(alpha=0.2)
        trace_ax.set_ylabel(parameter_label, fontsize=8)
        trace_ax.tick_params(labelsize=7)
        if circular:
            trace_ax.axhline(0, color="grey", linewidth=0.5)
            hist_ax.hist(
                displayed_all[mask],
                bins=np.linspace(-180, 180, 81),
                histtype="step",
                density=True,
                linewidth=0.9,
            )
            hist_ax.set_xlabel("Offset from centre (deg)", fontsize=8)
        else:
            hist_ax.hist(
                displayed_all[mask],
                bins=80,
                histtype="step",
                density=True,
                linewidth=0.9,
            )
            hist_ax.set_xlabel(parameter_label, fontsize=8)
        hist_ax.grid(alpha=0.2)
        hist_ax.set_ylabel("Density", fontsize=8)
        hist_ax.tick_params(labelsize=7)

        acf = conditional_acf(values, mask, circular)
        tau, _, status = plotter.integrated_acf(acf)
        if acf is None:
            acf_ax.text(
                0.5,
                0.5,
                "Constant chain / undefined ACF",
                ha="center",
                va="center",
                transform=acf_ax.transAxes,
            )
        else:
            show_lags = min(5_000, len(acf) - 1)
            acf_ax.plot(np.arange(show_lags + 1), acf[: show_lags + 1], linewidth=0.7)
            tau_text = "unavailable" if tau is None else f"{tau:.0f} steps"
            acf_ax.text(
                0.98,
                0.94,
                f"τint {tau_text}\n{status}",
                ha="right",
                va="top",
                fontsize=7,
                transform=acf_ax.transAxes,
                bbox={"facecolor": "white", "alpha": 0.75, "edgecolor": "none"},
            )
        acf_ax.axhline(0, color="grey", linewidth=0.5)
        acf_ax.set_ylim(-0.3, 1.05)
        acf_ax.set_ylabel("Correlation", fontsize=8)
        acf_ax.set_xlabel("Lag (original MCMC steps)", fontsize=8)
        acf_ax.grid(alpha=0.2)
        acf_ax.tick_params(labelsize=7)

    fig.text(
        0.5,
        0.012,
        "Conditional ACF uses pairs whose endpoints are both in this ordering; "
        "lag remains in original MCMC steps.",
        ha="center",
        fontsize=8,
    )
    axes[-1, 0].set_xlabel("MCMC step", fontsize=8)
    fig.tight_layout(rect=(0, 0.025, 1, 0.98), h_pad=0.8, w_pad=0.6)
    fig.savefig(preview, dpi=120)
    writer.savefig(fig, dpi=120)
    plt.close(fig)


def plot_scale_evolution(path, preview, data, scale_summary, rm_events):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    steps = data["steps"]
    source_order = data["source_order"]
    scale = data["scale"]
    initial = data["initial_rm_scale"]
    positive = source_order == 1
    rm_total = int(rm_events.sum())
    rm_up = sum(row["rm_scale_up_events"] for row in scale_summary)
    rm_rate = rm_up / rm_total if rm_total else float("nan")

    fig, ax = plt.subplots(figsize=(12, 6.5))
    ax.plot(
        steps[positive],
        scale[positive],
        color="#276FBF",
        linewidth=0.85,
        label="Positive sector: measured scale used for proposals",
    )
    ax.axhline(
        initial,
        color="#D1495B",
        linestyle="--",
        linewidth=1.1,
        label="Negative sector: shared initial scale only (inferred; never sampled)",
    )
    for step, label, color in (
        (START_UPDATE, "StartUpdate = 3,000", "#777777"),
        (START_THROW, "StartThrow = 50,000", "#E07A1F"),
        (END_UPDATE, "EndUpdate = 100,000", "#111111"),
    ):
        ax.axvline(step, color=color, linestyle=":", linewidth=1.2, label=label)
    ax.set_yscale("log")
    ax.set_xlim(0, EXPECTED_STEPS)
    ax.set_xlabel("MCMC step (step scale recorded for the proposal's source ordering)")
    ax.set_ylabel("GlobalStepScale_xsec_cov")
    ax.set_title(
        "Ordering-specific Robbins–Monro scale evolution\n"
        f"scale-updating proposals: {rm_up:,}/{rm_total:,} accepted "
        f"({rm_rate:.1%}; target {TARGET_ACCEPTANCE:.0%})"
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    fig.savefig(preview, dpi=120)
    plt.close(fig)


def main():
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")

    for relative in PRODUCTS:
        if (RUN_DIR / relative).exists():
            raise FileExistsError(f"Refusing to overwrite existing output: {RUN_DIR / relative}")

    plotter = load_existing_plotter()
    data = read_chain(plotter)
    proposal_summary = proposal_rows(data)
    transition_summary = transition_rows(data)
    scale_summary, scale_changes, rm_events = scale_tables(data)
    parameter_summary = diagnostics_rows(data, plotter)

    start_parameters = data["config"]["General"]["MCMC"]["StartParameters"]
    initial_ordering_value = float(
        start_parameters[OSCILLATION_PARAMETER_ORDER.index("delm2_23")]
    )
    if int(np.sign(initial_ordering_value)) != int(data["source_order"][0]):
        raise ValueError("Initial ordering does not match the first proposal's source sector")

    with tempfile.TemporaryDirectory(
        prefix=".ordering_specific_analysis_", dir=str(RUN_DIR)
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
            / "plots/fit_0_center_m174_oscillation_diagnostics.pdf",
            PRODUCTS[3]: stage_plotter
            / "support/previews/fit_0_center_m174_oscillation_diagnostics.png",
        }

        split_pdf = stage / PRODUCTS[1]
        split_pdf.parent.mkdir(parents=True, exist_ok=True)
        from matplotlib.backends.backend_pdf import PdfPages

        with PdfPages(split_pdf) as writer:
            for sign, preview_name in (
                (1, PRODUCTS[4]),
                (-1, PRODUCTS[5]),
            ):
                preview = stage / preview_name
                preview.parent.mkdir(parents=True, exist_ok=True)
                plot_ordering_page(writer, preview, data, plotter, sign)
                staged_outputs[preview_name] = preview
        staged_outputs[PRODUCTS[1]] = split_pdf

        scale_pdf = stage / PRODUCTS[2]
        scale_pdf.parent.mkdir(parents=True, exist_ok=True)
        scale_preview = stage / PRODUCTS[6]
        scale_preview.parent.mkdir(parents=True, exist_ok=True)
        plot_scale_evolution(scale_pdf, scale_preview, data, scale_summary, rm_events)
        staged_outputs[PRODUCTS[2]] = scale_pdf
        staged_outputs[PRODUCTS[6]] = scale_preview

        results = stage / "results"
        results.mkdir(parents=True, exist_ok=True)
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
            write_csv(staged_csv, rows)
            staged_outputs[relative] = staged_csv

        if set(staged_outputs) != set(PRODUCTS):
            raise ValueError("Internal output manifest does not match the expected products")
        for relative, source in staged_outputs.items():
            target = RUN_DIR / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                raise FileExistsError(f"Refusing to overwrite existing output: {target}")
            source.rename(target)

    print(f"Chain entries: {EXPECTED_STEPS:,}")
    print(f"Accepted proposals (validated against run log): {data['accepted_total']:,}")
    print(
        "Posterior orderings: "
        f"positive={int(np.count_nonzero(data['posterior_order'] == 1)):,}, "
        f"negative={int(np.count_nonzero(data['posterior_order'] == -1)):,}"
    )
    print(f"Proposal values saved in ROOT tree: {data['proposal_values_saved']}")
    for row in scale_summary:
        print(
            f"Ordering {row['ordering_sign']:+d}: proposals={row['proposal_steps']:,}, "
            f"accepted={row['accepted_proposals']:,}, "
            f"scale-update events={row['rm_scale_update_events']:,}, "
            f"scale-up/down={row['rm_scale_up_events']:,}/{row['rm_scale_down_events']:,}, "
            f"RM-update acceptance={row['rm_update_acceptance_fraction']}"
        )
    print(f"Diagnostics reused from: {EXISTING_PLOTTER}")
    for relative in PRODUCTS:
        print(f"Saved {RUN_DIR / relative}")


if __name__ == "__main__":
    main()
