#!/usr/bin/env python3
"""Compare the two completed stat-only umbrella policy tests."""

import csv
import importlib.util
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import ROOT


HERE = Path(__file__).resolve().parent
OUT = HERE / "policy_comparison_analysis"
SOURCE = Path("/project/6008045/driley/umbrella_stat_only_adaptive/tests")
RUNNERS = HERE.parent / "MaCh3-batch-manager/runners"
PLOTTER = HERE.parent / "scripts/core-scripts/plot_oscillation_diagnostics.py"
spec = importlib.util.spec_from_file_location("oscillation_plotter", PLOTTER)
if spec is None or spec.loader is None:
    raise RuntimeError(f"Cannot load {PLOTTER}")
plotter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plotter)
PARAMS = plotter.PARAMS
POLICIES = (
    ("policy_exclude_flips", "Exclude triggered flips", True),
    ("policy_include_same_order_flips", "Include same-order flips", False),
)
CENTERS = (-90, 0, 90)
COLORS = plt.get_cmap("tab10").colors[:5]
DIAGNOSTICS = (
    "proposal_source_ordering", "proposal_target_ordering",
    "proposal_flip_mask", "proposal_accepted",
)
ROOT.gROOT.SetBatch(True)


def read_chain(path, length, adaptive):
    root = ROOT.TFile.Open(str(path), "READ")
    if not root or root.IsZombie() or root.TestBit(ROOT.TFile.kRecovered):
        raise ValueError(f"Invalid ROOT file: {path}")
    tree = root.Get("posteriors")
    names = ["step", *[name for name, _ in PARAMS], *DIAGNOSTICS]
    if adaptive:
        names.append("GlobalStepScale_xsec_cov")
    if not tree or tree.GetEntries() != length or any(not tree.GetBranch(n) for n in names):
        raise ValueError(f"Missing tree, branches, or expected {length} entries: {path}")
    root.Close()
    data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(names)
    data["proposal_accepted"] = np.asarray(data["proposal_accepted"], dtype=bool)
    if any(len(data[n]) != length or not np.all(np.isfinite(data[n])) for n in names):
        raise ValueError(f"Invalid values in {path}")
    if np.any(np.diff(data["step"].astype(np.int64)) != 1):
        raise ValueError(f"Nonconsecutive steps in {path}")
    if (not np.all(np.isin(data["proposal_source_ordering"], [0, 1]))
            or not np.all(np.isin(data["proposal_target_ordering"], [0, 1]))
            or not np.all(np.isin(data["proposal_flip_mask"], [0, 1, 2, 3]))):
        raise ValueError(f"Invalid proposal metadata in {path}")
    return data


def validate_runner(policy):
    runner = RUNNERS / f"high_statistics_{policy}"
    for stage, count in (("burnin", 3), ("parallel", 15)):
        status = json.loads((runner / "status" / f"{stage}_stage_status.json").read_text())
        if not status["passed"] or set(status["completed_task_ids"]) != set(range(count)):
            raise ValueError(f"Incomplete {stage} manifest: {runner}")
    centers = [float(line.split()[1]) for line in (runner / "umbrella_centers.txt").read_text().splitlines()]
    if centers != list(CENTERS):
        raise ValueError(f"Unexpected centers: {centers}")


def rhat(chains):
    data = np.asarray(chains, dtype=float)
    m, n = data.shape
    if m != 5 or n != 20000:
        raise ValueError("Expected five 20,000-entry continuations")
    within = float(np.mean(np.var(data, axis=1, ddof=1)))
    if within == 0:
        return None, "zero_within_variance"
    between = float(n * np.var(np.mean(data, axis=1), ddof=1))
    value = math.sqrt(((n - 1) / n * within + between / n) / within)
    return value, "ok_with_constant_chain" if np.any(np.ptp(data, axis=1) == 0) else "ok"


def display(values, name, center):
    if name != "delta_cp":
        return np.asarray(values, dtype=float)
    return np.rad2deg(np.angle(np.exp(1j * (values - math.radians(center)))))


def trace(values, name, center):
    result = display(values, name, center).copy()
    if name == "delta_cp":
        result[1:][np.abs(np.diff(result)) > 180] = np.nan
    return result


def eligible(data, exclude):
    source = data["proposal_source_ordering"]
    mask = (source == data["proposal_target_ordering"]) & np.isin(source, [0, 1])
    if exclude:
        mask &= data["proposal_flip_mask"] == 0
    return mask


def stats(data, selection, exclude):
    accepted = data["proposal_accepted"].astype(bool)
    selected = np.asarray(selection, dtype=bool)
    candidates = selected & eligible(data, exclude)
    n = int(np.count_nonzero(selected))
    en = int(np.count_nonzero(candidates))
    changed = selected & (data["proposal_source_ordering"] != data["proposal_target_ordering"])
    return {
        "proposals": n, "accepted": int(np.count_nonzero(accepted & selected)),
        "acceptance": float(np.count_nonzero(accepted & selected) / n) if n else None,
        "eligible": en, "eligible_accepted": int(np.count_nonzero(accepted & candidates)),
        "eligible_acceptance": float(np.count_nonzero(accepted & candidates) / en) if en else None,
        "triggered_any": int(np.count_nonzero(selected & (data["proposal_flip_mask"] != 0))),
        "accepted_ordering_changes": int(np.count_nonzero(accepted & changed)),
    }


def frozen_sigmas(path):
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise ValueError(f"Invalid matrix file {path}")
    matrix = f.Get("xsec_cov_frozen_matrix")
    if not matrix or matrix.GetNrows() != 133:
        raise ValueError(f"Missing frozen xsec matrix: {path}")
    # These are the six oscillation indices in the configured 133-parameter covariance.
    indices = {"sin2th_12": 125, "sin2th_23": 126, "sin2th_13": 127,
               "delm2_12": 128, "delm2_23": 129, "delta_cp": 130}
    result = {}
    for name, i in indices.items():
        variance = float(matrix[i][i])
        if not math.isfinite(variance) or variance <= 0:
            raise ValueError(f"Invalid frozen variance for {name}: {path}")
        result[f"frozen_proposal_sigma_{name}"] = math.sqrt(variance)
    f.Close()
    return result


def write_csv(path, rows):
    if not rows:
        raise ValueError(f"No data for {path}")
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_handoff(pdf, label, center, burn, chains):
    fig, axes = plt.subplots(6, 1, figsize=(15, 15), sharex=True)
    fig.suptitle(f"{label} | window {center:+d} deg | burn-in then frozen continuations\n"
                 "Five chains share the final burn-in state; no samples discarded", fontsize=13)
    for ax, (name, title) in zip(axes, PARAMS):
        ax.plot(burn["step"], trace(burn[name], name, center), color="black", lw=0.45, rasterized=True)
        for i, chain in enumerate(chains):
            # Continuations repeat the last stored burn-in step number at their first entry.
            ax.plot(chain["step"].astype(np.int64) + 1, trace(chain[name], name, center),
                    color=COLORS[i], lw=0.5, rasterized=True)
        ax.axvline(199999.5, color="grey", ls="--", lw=0.9)
        ax.set_ylabel(title, fontsize=9)
        ax.grid(alpha=0.2)
    axes[-1].set_xlabel("MCMC step (continuation labels shifted +1 to avoid duplicate handoff step)")
    handles = [Line2D([0], [0], color="black", label="Burn-in")]
    handles += [Line2D([0], [0], color=COLORS[i], label=f"Continuation {i}") for i in range(5)]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.935), ncol=6, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    pdf.savefig(fig, dpi=120)
    plt.close(fig)


def plot_parallel(pdf, label, center, chains, rows, policy):
    fig, axes = plt.subplots(6, 3, figsize=(18, 15),
                             gridspec_kw={"width_ratios": [2.4, 1, 1.4]})
    fig.suptitle(f"{label} | window {center:+d} deg | five frozen continuations, 20,000 steps each\n"
                 "All saved samples; shared burn-in endpoint", fontsize=13)
    for ax, title in zip(axes[0], ("Trace", "Marginal histogram", "Autocorrelation")):
        ax.set_title(title)
    for row, (name, title) in enumerate(PARAMS):
        raw = [np.asarray(c[name], dtype=float) for c in chains]
        shown = [display(values, name, center) for values in raw]
        joined = np.concatenate(shown)
        edges = np.histogram_bin_edges(joined, bins=80)
        for i, (values, values_shown) in enumerate(zip(raw, shown)):
            axes[row, 0].plot(np.arange(1, len(values) + 1), trace(values, name, center),
                              color=COLORS[i], lw=0.5, rasterized=True)
            axes[row, 1].hist(values_shown, bins=edges, histtype="step", density=True,
                              color=COLORS[i], lw=0.8)
            acf = plotter.normalized_acf(values, name == "delta_cp")
            if acf is None:
                axes[row, 2].text(0.02, 0.92 - i * .12, f"Chain {i}: constant",
                                  color=COLORS[i], transform=axes[row, 2].transAxes, fontsize=7)
            else:
                end = min(5000, len(acf) - 1)
                axes[row, 2].plot(np.arange(end + 1), acf[:end + 1], color=COLORS[i], lw=0.7)
        seam = name == "delta_cp" and (np.ptp(joined) > 180 or
                  any(np.any(np.abs(np.diff(values)) > 180) for values in shown))
        value, state = (None, "circular_seam") if seam else rhat(shown)
        rows.append({"policy": policy, "center_degrees": center, "parameter": name,
                     "chains": 5, "entries_per_chain": 20000, "rhat": value, "status": state})
        axes[row, 0].set_ylabel(title, fontsize=8)
        axes[row, 1].set_ylabel("Density", fontsize=8)
        axes[row, 2].set_ylabel("Correlation", fontsize=8)
        axes[row, 2].axhline(0, color="grey", lw=0.5)
        axes[row, 2].set_ylim(-1.05, 1.05)
        axes[row, 2].set_xlabel("Lag (steps; max 5000)", fontsize=8)
        for ax in axes[row]:
            ax.grid(alpha=0.2)
            ax.tick_params(labelsize=7)
    axes[-1, 0].set_xlabel("Continuation step (1-20000)")
    fig.legend(handles=[Line2D([0], [0], color=COLORS[i], label=f"Chain {i}") for i in range(5)],
               loc="upper center", bbox_to_anchor=(0.5, 0.935), ncol=5, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    pdf.savefig(fig, dpi=120)
    plt.close(fig)


def plot_rhat(rows, path):
    fig, axes = plt.subplots(3, 2, figsize=(14, 11), sharex=True)
    for ax, (name, label) in zip(axes.flat, PARAMS):
        for policy, title, _ in POLICIES:
            vals = [r for r in rows if r["parameter"] == name and r["policy"] == policy]
            good = [r for r in vals if r["rhat"] is not None]
            ax.plot([r["center_degrees"] for r in good], [r["rhat"] for r in good],
                    marker="o", label=title)
            missing = len(vals) - len(good)
            if missing:
                ax.text(.02, .94 if policy == POLICIES[0][0] else .86,
                        f"{title}: {missing} undefined", transform=ax.transAxes, fontsize=7)
        ax.axhline(1.01, color="red", ls="--", lw=.8)
        ax.set_title(label)
        ax.set_ylabel("Ordinary unsplit R-hat")
        ax.grid(alpha=.25)
    for ax in axes[-1]:
        ax.set_xlabel("Umbrella centre (deg)")
        ax.set_xticks(CENTERS)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, .925), ncol=2, frameon=False)
    fig.suptitle("Five frozen continuations per window | shared initial state\n"
                 "Ordinary unsplit R-hat; red dashed = 1.01, not proof of convergence")
    fig.tight_layout(rect=(0, 0, 1, .90))
    fig.savefig(path)
    plt.close(fig)


def performance_plots(scale_data, summaries, final_scales, plots):
    fig, axes = plt.subplots(3, 1, figsize=(13, 11), sharex=True)
    for ax, center in zip(axes, CENTERS):
        for policy, label, _ in POLICIES:
            step, scale = scale_data[(policy, center)]
            ax.plot(step, scale, lw=.7, rasterized=True, label=label)
        ax.axvline(100000, color="grey", ls="--", lw=.8)
        ax.set_title(f"Window {center:+d} deg")
        ax.set_ylabel("Recorded xsec global scale")
        ax.grid(alpha=.2)
    axes[-1].set_xlabel("Burn-in step; adaptive throws begin at 100,000")
    axes[0].legend()
    fig.suptitle("Global adaptive scale evolution (not individual skipped-parameter scales)")
    fig.tight_layout(rect=(0, 0, 1, .96))
    fig.savefig(plots / "policy_global_step_scale_evolution.pdf", dpi=120)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)
    for ax, center in zip(axes, CENTERS):
        for idx, (policy, label, _) in enumerate(POLICIES):
            burn = next(r for r in summaries if r["policy"] == policy and
                        r["center_degrees"] == center and r["phase"] == "burnin_all")
            rm = next(r for r in summaries if r["policy"] == policy and
                      r["center_degrees"] == center and r["phase"] == "burnin_rm_active")
            continuations = [r for r in summaries if r["policy"] == policy and
                             r["center_degrees"] == center and r["phase"] == "continuation"]
            x = np.arange(3) + (idx - .5) * .28
            ax.bar(x[0], 100 * burn["acceptance"], width=.28, color=COLORS[idx], label=label)
            ax.bar(x[1], 100 * rm["eligible_acceptance"], width=.28, color=COLORS[idx])
            rates = [100 * r["acceptance"] for r in continuations]
            ax.bar(x[2], np.mean(rates), width=.28, color=COLORS[idx], alpha=.55)
            ax.scatter(np.full(5, x[2]), rates, s=14, color=COLORS[idx], edgecolors="black", linewidths=.3)
        ax.hlines(23, .55, 1.45, color="red", linestyles="--", lw=1)
        ax.set_title(f"Window {center:+d} deg")
        ax.set_xticks(range(3), ["Burn-in\nall steps", "RM-active\neligible only", "Continuations\nmean + chains"])
        ax.grid(axis="y", alpha=.2)
    axes[0].set_ylabel("Accepted / proposals (%)")
    axes[0].legend(fontsize=8)
    fig.suptitle("Acceptance: total and policy-specific eligible have different denominators\n"
                 "23% target applies only to RM-eligible proposals, not total acceptance")
    fig.tight_layout(rect=(0, 0, 1, .90))
    fig.savefig(plots / "policy_acceptance_comparison.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for ax, key, title in (
        (axes[0], "last_used_xsec_global_scale", "Last-used xsec global step scale"),
        (axes[1], "frozen_proposal_sigma_delta_cp", "Frozen delta-CP proposal width (rad)"),
    ):
        for i, (policy, label, _) in enumerate(POLICIES):
            values = [next(r[key] for r in final_scales
                           if r["policy"] == policy and r["center_degrees"] == center)
                      for center in CENTERS]
            x = np.arange(3) + (i - .5) * .32
            bars = ax.bar(x, values, width=.32, label=label, color=COLORS[i])
            ax.bar_label(bars, labels=[f"{v:.2g}" for v in values], padding=3, fontsize=8)
        ax.set_yscale("log")
        ax.set_title(title)
        ax.set_xticks(range(3), [f"{c:+d} deg" for c in CENTERS])
        ax.set_xlabel("Umbrella centre")
        ax.grid(axis="y", alpha=.2)
    axes[0].legend(fontsize=8)
    fig.suptitle("Frozen proposals: global scale is not the same as a parameter's proposal width")
    fig.tight_layout(rect=(0, 0, 1, .93))
    fig.savefig(plots / "policy_final_step_scales.pdf")
    plt.close(fig)


def main():
    plots = OUT / "plots"
    results = OUT / "results"
    plots.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    targets = [plots / x for x in ("burnin_and_parallel_osc_traces.pdf",
               "parallel_trace_histogram_autocorrelation.pdf", "parallel_rhat_by_window.pdf",
               "policy_global_step_scale_evolution.pdf", "policy_acceptance_comparison.pdf",
               "policy_final_step_scales.pdf")]
    targets += [results / x for x in ("parallel_rhat.csv", "policy_acceptance.csv",
                                     "policy_final_scales.csv", "diagnostics_method.json")]
    if any(path.exists() for path in targets):
        raise FileExistsError("Output already exists; refusing to overwrite")
    rhat_rows, summaries, final_scales, scale_data = [], [], [], {}
    with PdfPages(targets[0]) as handoff_pdf, PdfPages(targets[1]) as parallel_pdf:
        for policy, label, exclude in POLICIES:
            validate_runner(policy)
            for window, center in enumerate(CENTERS):
                directory = SOURCE / policy
                burn = read_chain(directory / f"burnin_window_{window}.root", 200000, True)
                chains = [read_chain(directory / f"parallel_window_{window}_job_{i}.root", 20000, False)
                          for i in range(5)]
                if burn["step"][0] != 0 or burn["step"][-1] != 199999:
                    raise ValueError("Unexpected burn-in step range")
                if any(c["step"][0] != 199999 or c["step"][-1] != 219998 for c in chains):
                    raise ValueError("Unexpected continuation step range")
                plot_handoff(handoff_pdf, label, center, burn, chains)
                plot_parallel(parallel_pdf, label, center, chains, rhat_rows, policy)
                scale = burn["GlobalStepScale_xsec_cov"]
                if np.any(scale <= 0):
                    raise ValueError(f"Nonpositive scale in {policy}, window {window}")
                scale_data[(policy, center)] = (burn["step"].copy(), scale.copy())
                row = {"policy": policy, "center_degrees": center, "last_burnin_step": 199999,
                       "last_used_xsec_global_scale": float(scale[-1])}
                row.update(frozen_sigmas(directory / f"burnin_matrix_{window}.root"))
                final_scales.append(row)
                for phase, selection in (("burnin_all", np.ones(200000, dtype=bool)),
                                         ("burnin_pre_rm", burn["step"] <= 100000),
                                         ("burnin_rm_active", (burn["step"] > 100000) & (burn["step"] < 200000))):
                    summaries.append({"policy": policy, "center_degrees": center, "phase": phase,
                                      "chain": "", **stats(burn, selection, exclude)})
                for i, chain in enumerate(chains):
                    summaries.append({"policy": policy, "center_degrees": center, "phase": "continuation",
                                      "chain": i, **stats(chain, np.ones(20000, dtype=bool), exclude)})
                print(f"Completed {label}, window {center:+d} deg", flush=True)
    write_csv(results / "parallel_rhat.csv", rhat_rows)
    write_csv(results / "policy_acceptance.csv", summaries)
    write_csv(results / "policy_final_scales.csv", final_scales)
    plot_rhat(rhat_rows, plots / "parallel_rhat_by_window.pdf")
    performance_plots(scale_data, summaries, final_scales, plots)
    (results / "diagnostics_method.json").write_text(json.dumps({
        "source": str(SOURCE), "plotter": str(PLOTTER),
        "selection": "All 200000 burn-in and 20000 continuation entries; no thinning or exclusion.",
        "handoff_axis": "Continuation stored steps repeat burn-in final step; plot adds one for display.",
        "rhat": "Ordinary unsplit, unranked R-hat over five frozen chains sharing a starting state; sample variances, no folding.",
        "delta_cp": "Window-centered wrapped degrees; undefined R-hat at display seam; circular ACF.",
        "acf": "Existing plotter normalized_acf, circular for delta_cp, lags 0-5000; constant chains undefined.",
        "rm_active": "Stored steps >100000 and <200000; scale is recorded before that step's adaptive update.",
        "eligible": "Same valid source and target ordering; additionally mask==0 for exclude policy.",
        "target": "23% pertains to eligible proposals, not total acceptance.",
        "scale": "Last recorded xsec global scale; frozen diagonal sigma includes individual/global scales.",
        "caution": "Same-window continuations share an initial state; results do not prove convergence. Hastings issue remains unresolved."
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
