#!/usr/bin/env python3
"""First-pass trace plots and accepted-increment summaries for the handoff test."""

import csv
import importlib.util
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np

WORKSPACE = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation")
DATA = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff")
OUT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("traces", WORKSPACE / "plot_burnin_parallel_traces.py")
traces = importlib.util.module_from_spec(spec)
spec.loader.exec_module(traces)

CASES = (
    ("dcp_frozen", "handoff_dcp", 0, False, False),
    ("dcp_adaptive", "handoff_dcp", 5, True, False),
    ("dcp_robbins_monro_EXPLORATORY", "handoff_dcp", 10, True, True),
    ("three_params_frozen", "handoff_three_params", 0, False, False),
)


def nonzero_rms(values, parameter):
    increments = np.diff(values)
    if parameter == "delta_cp":
        increments = np.angle(np.exp(1j * increments))
    increments = increments[increments != 0]
    return (float(np.sqrt(np.mean(increments ** 2))) if len(increments) else None,
            len(increments))


def main():
    paths = [OUT / f"{case[0]}.pdf" for case in CASES]
    paths += [OUT / "increment_summary.csv", OUT / "method.json"]
    if any(path.exists() for path in paths):
        raise FileExistsError("Refusing to overwrite an existing result")
    rows = []
    details = []
    for case, source_name, offset, active, rm in CASES:
        source = DATA / source_name
        with PdfPages(OUT / f"{case}.pdf") as pdf:
            for window in range(3):
                burn, cfg = traces.read(source / f"burnin_window_{window}.root")
                if len(burn["step"]) != 20000:
                    raise ValueError(f"{case} window {window}: unexpected burn-in length")
                center = cfg["General"]["MCMC"]["Multicanonical"]["Umbrella"]["UmbrellaMean"]
                settings = cfg["AdaptionOptions"]["Settings"]
                markers = [settings[k] for k in ("StartUpdate", "StartThrow", "EndUpdate")]
                parallels = []
                for slot in range(offset, offset + 5):
                    chain, pcfg = traces.read(source / f"parallel_window_{window}_job_{slot}.root")
                    opts = pcfg["AdaptionOptions"]
                    if (len(chain["step"]) != 10000
                        or opts["Covariance"]["xsec_cov"]["DoAdaption"] != active
                        or opts["Settings"]["UseRobbinsMonro"] != rm):
                        raise ValueError(f"{case} window {window} slot {slot}: unexpected configuration")
                    if int(chain["step"][0]) not in (int(burn["step"][-1]), int(burn["step"][-1]) + 1):
                        raise ValueError(f"{case} window {window} slot {slot}: unexpected starting step")
                    parallels.append(chain)
                fig, axes = plt.subplots(3, 4, figsize=(18, 12),
                                         gridspec_kw={"width_ratios": [3, 2, 3, 2]})
                fig.suptitle(f"{case} | window {window}, centre {np.rad2deg(center):.0f} deg\n"
                             "Burn-in in blue; five continuations on expanded time axis", fontsize=15)
                for index, (parameter, label) in enumerate(traces.PARAMS):
                    row, side = divmod(index, 2)
                    left, right = axes[row, 2 * side], axes[row, 2 * side + 1]
                    b = traces.display(burn[parameter], parameter, center)
                    ps = [traces.display(chain[parameter], parameter, center) for chain in parallels]
                    lo = min(float(np.min(b)), *(float(np.min(p)) for p in ps))
                    hi = max(float(np.max(b)), *(float(np.max(p)) for p in ps))
                    margin = (hi - lo) * .05 if hi > lo else max(abs(hi) * .01, 1e-12)
                    left.plot(burn["step"], traces.break_seam(b) if parameter == "delta_cp" else b,
                              color="tab:blue", lw=.4, rasterized=True)
                    for j, p in enumerate(ps):
                        line = np.r_[b[-1], p]
                        if parameter == "delta_cp":
                            line = traces.break_seam(line)
                        right.plot(np.arange(int(burn["step"][-1]), int(burn["step"][-1]) + len(line)),
                                   line, color=traces.COLORS[j], lw=.65, alpha=.9, rasterized=True)
                    for step, color in zip(markers, ("purple", "red", "green")):
                        left.axvline(step, color=color, ls=":", lw=.9)
                    right.axvline(int(burn["step"][-1]) + 1, color="black", ls=":", lw=1)
                    for ax in (left, right):
                        ax.set_ylim(lo - margin, hi + margin)
                        ax.grid(alpha=.2)
                        ax.tick_params(labelsize=8)
                    left.set_xlim(int(burn["step"][0]), int(burn["step"][-1]))
                    right.set_xlim(int(burn["step"][-1]), int(burn["step"][-1]) + 10000)
                    right.tick_params(labelleft=False)
                    left.set_ylabel(label)
                    left.set_title("Burn-in", fontsize=9)
                    right.set_title("Parallel jobs (expanded)", fontsize=9)
                    if row == 2:
                        left.set_xlabel("Burn-in stored step")
                        right.set_xlabel("Continuation display step")
                    b_rms, b_count = nonzero_rms(burn[parameter][-5001:], parameter)
                    for j, chain in enumerate(parallels):
                        p_rms, p_count = nonzero_rms(chain[parameter][:5001], parameter)
                        rows.append(dict(case=case, window=window, slot=offset + j, parameter=parameter,
                                         burn_tail_nonzero_rms=b_rms, burn_tail_nonzero_count=b_count,
                                         parallel_first_nonzero_rms=p_rms, parallel_first_nonzero_count=p_count,
                                         ratio=p_rms / b_rms if b_rms and p_rms is not None else None))
                legend = [Line2D([0], [0], color="tab:blue", label="Burn-in")]
                legend += [Line2D([0], [0], color=c, label=f"Slot {offset + j}")
                           for j, c in enumerate(traces.COLORS)]
                legend += [Line2D([0], [0], color=c, ls=":", label=label) for c, label in
                           (("purple", f"{markers[0]}: collect"), ("red", f"{markers[1]}: adaptive throw"),
                            ("green", f"{markers[2]}: last update"), ("black", "handoff"))]
                fig.legend(handles=legend, loc="lower center", ncol=5, fontsize=9)
                fig.tight_layout(rect=(0, .06, 1, .93))
                pdf.savefig(fig, dpi=120)
                plt.close(fig)
                details.append(dict(case=case, window=window, slots=list(range(offset, offset + 5)),
                                    center_rad=center, burn_first=int(burn["step"][0]),
                                    burn_last=int(burn["step"][-1]),
                                    parallel_first=int(parallels[0]["step"][0]),
                                    parallel_last=int(parallels[0]["step"][-1])))
                print(f"{case} window {window} complete", flush=True)
    with (OUT / "increment_summary.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (OUT / "method.json").write_text(json.dumps({
        "inputs": details,
        "increments": "RMS of nonzero consecutive increments: burn-in last 5001 entries and each continuation first 5001 entries; circular differences for delta_cp. Excludes the handoff increment.",
        "plot": "All entries. Burn-in and continuation use separate horizontal scales, with common y range. Last burn-in sample connected to each continuation's first stored entry; display steps shifted to place the first continuation entry one step later.",
        "caveats": "Nonzero increments are acceptance-conditioned, not directly measured proposals. Burn-in tail is still adapting. Fixed parameters have no RMS. RM scenario is exploratory.",
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
