#!/usr/bin/env python3
"""Plot acceptance-conditioned increment RMS ratios for each continuation."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
CASES = (
    ("dcp_frozen", "dcp frozen"),
    ("dcp_adaptive", "dcp adaptive, no RM"),
    ("dcp_robbins_monro_EXPLORATORY", "dcp adaptive + RM (exploratory)"),
    ("three_params_frozen", "three params frozen"),
)
PARAMS = ("sin2th_13", "sin2th_23", "delta_cp", "delm2_23", "delm2_12", "sin2th_12")
out = BASE / "increment_rms_ratios.pdf"
if out.exists():
    raise FileExistsError(out)
with (BASE / "increment_summary.csv").open(newline="") as stream:
    rows = list(csv.DictReader(stream))
fig, axes = plt.subplots(3, 2, figsize=(13, 12))
colors = ("tab:blue", "tab:orange", "tab:red", "tab:green")
for ax, parameter in zip(axes.flat, PARAMS):
    for ci, (case, label) in enumerate(CASES):
        for w in range(3):
            values = [float(r["ratio"]) for r in rows if r["case"] == case
                      and r["parameter"] == parameter and int(r["window"]) == w and r["ratio"]]
            if values:
                ax.scatter(np.full(len(values), w + (ci - 1.5) * .17), values,
                           color=colors[ci], alpha=.65, s=22, label=label if w == 0 else None)
    ax.axhline(1, color="black", ls=":", lw=1)
    ax.set_yscale("log")
    ax.set_title(parameter)
    ax.set_xticks(range(3), ("-pi/2", "0", "+pi/2"))
    ax.set_xlabel("Umbrella centre")
    ax.set_ylabel("continuation / burn-in tail RMS")
    ax.grid(alpha=.2, which="both")
handles, labels = axes.flat[2].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=2)
fig.suptitle("Nonzero increment RMS ratios by chain (not proposal widths)\n"
             "Burn-in last 5,000 vs continuation first 5,000 increments", fontsize=14)
fig.tight_layout(rect=(0, .06, 1, .94))
fig.savefig(out)
plt.close(fig)
