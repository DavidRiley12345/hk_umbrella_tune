import argparse
import csv
import json
import math
import os
from pathlib import Path

os.sched_setaffinity(0, {16, 17})
import ROOT
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BASE = Path(__file__).resolve().parent
ROOT.gROOT.SetBatch(True)
PARAMS = ["sin2th_13", "sin2th_23", "delta_cp", "delm2_23", "delm2_12", "sin2th_12"]


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write_csv(name, rows, replace=False):
    with (BASE / "results" / name).open("w" if replace else "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def acf(file, parameter, n_lags=25000):
    hist = file.Get(f"Auto_corr/{parameter}_{parameter}_Lag")
    if not hist or hist.GetNbinsX() != n_lags or hist.ClassName() != "TH1D":
        raise RuntimeError(f"Unexpected ACF histogram: {parameter}")
    values = np.frombuffer(hist.GetArray(), dtype=np.float64, count=n_lags+2)[:n_lags].copy()
    if not np.all(np.isfinite(values)) or abs(values[0] - 1) > 1e-10:
        raise RuntimeError("Invalid ACF normalization")
    return values


def integrated_time(rho):
    # Geyer initial-positive, initial-monotone adjacent-pair sequence.
    pairs = rho[:len(rho)//2*2].reshape(-1, 2).sum(axis=1)
    nonpositive = np.flatnonzero(pairs <= 0)
    stop = int(nonpositive[0]) if len(nonpositive) else len(pairs)
    if stop == 0:
        raise RuntimeError("Unexpected nonpositive first ACF pair")
    tau = -1 + 2 * np.minimum.accumulate(pairs[:stop]).sum()
    if tau <= 0:
        raise RuntimeError("Nonpositive autocorrelation time")
    return float(tau), stop * 2 - 1, not len(nonpositive)


def ranks(a):
    _, inverse, counts = np.unique(a, return_inverse=True, return_counts=True)
    average = np.cumsum(counts) - (counts - 1) / 2
    return average[inverse]


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def plot_parallel_examples(source_dir, diagnostic_dir, output, windows, rhats,
                           entries, n_lags, block_size=1):
    validations = []
    with PdfPages(output) as pdf:
        for w in windows:
            fig, axes = plt.subplots(3, 1, figsize=(11, 11))
            samples = []
            for j in range(5):
                path = source_dir / f"parallel_window_{w}_job_{j}.root"
                data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(["delta_cp", "accProb"])
                a = np.asarray(data["delta_cp"])
                if len(a) != entries or entries % block_size:
                    raise RuntimeError("Unexpected trace length or block size")
                if not np.all(np.isfinite(a)) or np.var(a) <= 0:
                    raise RuntimeError("Nonfinite or fixed delta_cp trace")
                samples.append((a, np.asarray(data["accProb"])))
            edges = np.linspace(min(a.min() for a, _ in samples),
                                max(a.max() for a, _ in samples), 81)
            for j, (a, acceptance) in enumerate(samples):
                label = f"job {j}, mean={a.mean():.3f}, acc={acceptance.mean():.1%}"
                axes[0].plot(np.arange(block_size/2, entries, block_size),
                             a.reshape(-1, block_size).mean(axis=1), lw=.65, label=label)
                axes[1].hist(a, bins=edges, histtype="step", density=True, label=f"job {j}")
                rootfile = ROOT.TFile.Open(str(diagnostic_dir / f"window_{w:03d}_job_{j}_Mixing.root"))
                if not rootfile or rootfile.IsZombie():
                    raise RuntimeError("Missing MaCh3 ACF diagnostic")
                rho = acf(rootfile, "delta_cp", n_lags)
                rootfile.Close()
                axes[2].plot(np.arange(n_lags), rho, label=f"job {j}")
                centered = a - a.mean()
                spectrum = np.fft.rfft(centered)
                circular = np.fft.irfft(abs(spectrum)**2, n=len(a))
                circular /= circular[0]
                np.testing.assert_allclose(rho, circular[:n_lags], rtol=1e-8, atol=1e-9)
                validations.append(dict(window=w, job=j, entries=len(a),
                                        mean_acceptance=float(acceptance.mean()),
                                        dcp_move_fraction=float(np.mean(a[1:] != a[:-1])),
                                        rms_wrapped_increment=float(np.sqrt(np.mean(
                                            np.angle(np.exp(1j*np.diff(a)))**2))),
                                        max_circular_fft_difference=float(np.max(abs(rho-circular[:n_lags])))))
                if j == 0:
                    nfft = 1 << (2*len(a)-1).bit_length()
                    spectrum = np.fft.rfft(centered, n=nfft)
                    linear = np.fft.irfft(abs(spectrum)**2, n=nfft)[:len(a)]
                    linear /= linear[0]
                    axes[2].plot(np.arange(n_lags), linear[:n_lags], "k--", lw=.8,
                                 label="job 0: zero-padded linear")
            trace_label = "all entries" if block_size == 1 else f"{block_size:,}-entry means"
            axes[0].set(xlabel=f"Production entry ({trace_label})", ylabel="delta_cp (rad)")
            axes[1].set(xlabel="delta_cp (rad)", ylabel="Density (all samples)")
            axes[2].set(xlabel="Lag (steps)", ylabel="Autocorrelation")
            for ax in axes:
                ax.legend(fontsize=8, loc="best")
                ax.grid(alpha=.2)
            fig.suptitle(f"Window {w}: delta_cp Rhat={rhats[w,'delta_cp']:.5f}; "
                         f"{entries:,} entries/job; no adaptation in parallels")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
    return validations


def main(replace=False):
    (BASE / "plots").mkdir(exist_ok=True)
    if not replace and ((BASE / "results/job_autocorrelation.csv").exists() or
                        any((BASE / "plots").glob("*.pdf"))):
        raise RuntimeError("Analysis outputs exist; use --replace to regenerate")
    rows = read_csv(BASE / "results/job_metrics.csv")
    reference = {(int(r["window"]), int(r["job"]), r["parameter"]): r
                 for r in read_csv(BASE.parent / "rhat/results/job_moments.csv")}
    if len(rows) != 1800:
        raise RuntimeError("Missing job summaries")
    lookup = {}
    for row in rows:
        w, j, p = int(row["window"]), int(row["job"]), row["parameter"]
        row.update({k: float(v) for k, v in row.items() if k != "parameter"})
        ref = reference[w, j, p]
        np.testing.assert_allclose(row["mean"], float(ref["mean"]), rtol=1e-10)
        np.testing.assert_allclose(row["sd"]**2, float(ref["population_variance"]), rtol=1e-10)
        lookup[w, j, p] = row
    for w in range(60):
        for j in range(5):
            file = ROOT.TFile.Open(str(BASE / "diagnostics" / f"window_{w:03d}_job_{j}_Mixing.root"))
            if not file or file.IsZombie():
                raise RuntimeError(f"Invalid diagnostics: {w}/{j}")
            for p in PARAMS:
                rho = acf(file, p)
                tau, lag, limited = integrated_time(rho)
                row = lookup[w, j, p]
                row.update(tau_initial_monotone=tau, ess_estimate=row["n"]/tau,
                           tau_last_lag=lag, tau_hits_lag_limit=int(limited))
                row.update({f"rho_{k}": float(rho[k]) for k in [1,100,1000,10000,24999]})
            file.Close()
    write_csv("job_autocorrelation.csv", rows, replace)
    rhats = {(int(r["window"]), r["parameter"]): float(r["rhat"])
             for r in read_csv(BASE.parent / "rhat/results/oscillation_rhat.csv")}
    windows = []
    for w in range(60):
        subset = [lookup[w, j, "delta_cp"] for j in range(5)]
        tau = [r["tau_initial_monotone"] for r in subset]
        windows.append(dict(
            window=w, rhat=rhats[w, "delta_cp"],
            acceptance=np.mean([r["mean_accProb"] for r in subset]),
            move_fraction=np.mean([r["state_change_fraction"] for r in subset]),
            dcp_change_fraction=np.mean([r["dcp_change_fraction"] for r in subset]),
            tau_median=np.median(tau), tau_max=max(tau),
            ess_median=np.median([r["ess_estimate"] for r in subset]),
            relative_jump=np.mean([r["rms_jump_over_sd"] for r in subset]),
            rms_jump_rad=np.mean([r["rms_jump_over_sd"]*r["sd"] for r in subset]),
            within_sd=np.sqrt(np.mean([r["sd"]**2 for r in subset])),
            between_mean_sd=np.std([r["mean"] for r in subset], ddof=1),
            block_variability=np.mean([r["block_mean_sd_over_sd"] for r in subset]),
            half_drift_max=max(abs(r["half_mean_shift_sd"]) for r in subset),
            tau_limited_jobs=sum(r["tau_hits_lag_limit"] for r in subset),
            abs_corr_delm23=np.mean([abs(lookup[w, j, "delm2_23"]["corr_with_dcp"]) for j in range(5)]),
            crosses_angular_seam=int(max(float(reference[w,j,"delta_cp"]["maximum"]) for j in range(5)) -
                                     min(float(reference[w,j,"delta_cp"]["minimum"]) for j in range(5)) > np.pi)
        ))
    write_csv("window_metrics.csv", windows, replace)
    comparisons = []
    target = np.array([r["rhat"] for r in windows])
    for label, selection in [("all_60", windows),
                              ("excluding_seam", [r for r in windows if not r["crosses_angular_seam"]])]:
        for metric in windows[0]:
            if metric in ("window", "rhat", "crosses_angular_seam"):
                continue
            x = np.array([r[metric] for r in selection])
            y = np.array([r["rhat"] for r in selection])
            if x.std() == 0:
                continue
            comparisons.append(dict(selection=label, windows=len(selection), metric=metric,
                                    pearson=corr(x, y), spearman=corr(ranks(x), ranks(y))))
    write_csv("rhat_correlations.csv", comparisons, replace)
    x = np.arange(60)
    fig, axes = plt.subplots(4, 2, figsize=(12, 14), sharex=True)
    panels = [
        ("rhat", "Raw unsplit delta_cp Rhat", 1),
        ("acceptance", "Mean acceptance probability (%)", 100),
        ("move_fraction", "Observed six-parameter changes (%)", 100),
        ("tau_median", "Median estimated dCP correlation time (steps)", 1),
        ("relative_jump", "dCP RMS step / within-job SD", 1),
        ("rms_jump_rad", "dCP RMS step (rad; includes rejected steps)", 1),
        ("block_variability", "20-block mean SD / chain SD", 1),
        ("half_drift_max", "Largest |half-chain mean shift| / chain SD", 1)]
    for ax, (key, title, scale) in zip(axes.flat, panels):
        ax.axvspan(9.5, 20.5, color="orange", alpha=.15)
        ax.axvspan(50.5, 54.5, color="grey", alpha=.15)
        values = np.array([r[key]*scale for r in windows])
        if key in ("relative_jump", "rms_jump_rad"):
            values[[r["crosses_angular_seam"] == 1 for r in windows]] = np.nan
            title += "\n(seam-crossing windows omitted)"
        ax.plot(x, values, ".-")
        if key == "tau_median":
            limited = [r["tau_limited_jobs"] > 0 for r in windows]
            ax.scatter(x[limited], values[limited], marker="^", color="darkorange",
                       label="At least one job reaches 25k lag limit", s=18, zorder=3)
            ax.legend(fontsize=7)
        ax.set_ylabel(title, fontsize=9)
        ax.grid(alpha=.2)
    axes[0,0].axhline(1.01, color="red", ls="--", lw=.8)
    for ax in axes[-1]:
        ax.set_xlabel("Umbrella window")
    fig.suptitle("Five production jobs/window; all 400,000 entries/job\nOrange: windows 10-20; grey: raw dCP angular seam")
    fig.tight_layout()
    fig.savefig(BASE / "plots/mixing_by_window.pdf")
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(12, 8))
    selected = [r for r in windows if not r["crosses_angular_seam"]]
    for ax, key in zip(axes.flat, ["acceptance", "tau_median", "relative_jump",
                                  "block_variability", "rms_jump_rad", "abs_corr_delm23"]):
        values = [r[key] for r in selected]
        scatter = ax.scatter(values, [r["rhat"] for r in selected],
                             c=[r["window"] for r in selected], cmap="viridis")
        ax.annotate("17", (windows[17][key], target[17]))
        ax.set_xlabel(key)
        ax.set_ylabel("delta_cp Rhat")
        ax.grid(alpha=.2)
        s = next(r["spearman"] for r in comparisons if r["metric"] == key and r["selection"] == "excluding_seam")
        ax.set_title(f"Spearman = {s:+.3f}")
    fig.colorbar(scatter, ax=axes.ravel().tolist(), label="Window")
    fig.suptitle("Angular-seam sensitivity check: windows 51-54 excluded (56 windows)")
    fig.subplots_adjust(hspace=.4, wspace=.4, right=.82)
    fig.savefig(BASE / "plots/rhat_mixing_correlations.pdf")
    plt.close(fig)
    # Independent raw-tree scan: traces, wrapped ACF validation, and linear-FFT comparison.
    validations = []
    with PdfPages(BASE / "plots/dcp_trace_acf_examples.pdf") as pdf:
        for w in [7, 12, 17, 30]:
            fig, axes = plt.subplots(3, 1, figsize=(11, 11))
            for j in range(5):
                path = BASE / "diagnostics" / f"window_{w:03d}_job_{j}.root"
                data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(["delta_cp", "accProb"])
                a = np.asarray(data["delta_cp"])
                if len(a) != 400000:
                    raise RuntimeError("Wrong trace length")
                row = lookup[w, j, "delta_cp"]
                np.testing.assert_allclose(np.mean(data["accProb"]), row["mean_accProb"], rtol=1e-12)
                np.testing.assert_allclose(np.mean(a[1:] != a[:-1]), row["dcp_change_fraction"], rtol=1e-12)
                label = f"job {j}, mean={row['mean']:.3f}"
                axes[0].plot(np.arange(500,400000,1000), a.reshape(-1,1000).mean(axis=1), lw=.8, label=label)
                axes[1].hist(a, bins=80, histtype="step", density=True, label=label)
                rootfile = ROOT.TFile.Open(str(BASE / "diagnostics" / f"window_{w:03d}_job_{j}_Mixing.root"))
                rho = acf(rootfile, "delta_cp")
                rootfile.Close()
                axes[2].plot(np.arange(25000), rho, label=f"job {j}")
                if j == 0:
                    centered = a - a.mean()
                    circ_spectrum = np.fft.rfft(centered)
                    circular = np.fft.irfft(abs(circ_spectrum)**2, n=len(a))
                    circular /= circular[0]
                    np.testing.assert_allclose(rho, circular[:25000], rtol=1e-8, atol=1e-9)
                    nfft = 1 << (2*len(a)-1).bit_length()
                    spectrum = np.fft.rfft(centered, n=nfft)
                    linear = np.fft.irfft(abs(spectrum)**2, n=nfft)[:len(a)]
                    linear /= linear[0]
                    tau, lag, limited = integrated_time(linear[:25000])
                    validations.append(dict(window=w, job=j, circular_tau=row["tau_initial_monotone"],
                                            linear_biased_tau=tau, linear_last_lag=lag,
                                            linear_hits_limit=int(limited),
                                            max_circular_fft_difference=float(np.max(abs(rho-circular[:25000])))))
                    axes[2].plot(np.arange(25000), linear[:25000], "k--", lw=.8, label="job 0: zero-padded linear")
            axes[0].set(xlabel="Entry (trace displays 1,000-entry means)", ylabel="delta_cp (rad)")
            axes[1].set(xlabel="delta_cp (rad)", ylabel="Density (all samples)")
            axes[2].set(xlabel="Lag (steps)", ylabel="Autocorrelation")
            for ax in axes:
                ax.legend(fontsize=8, loc="best")
                ax.grid(alpha=.2)
            fig.suptitle(f"Window {w}: delta_cp Rhat={rhats[w,'delta_cp']:.5f}")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
    write_csv("linear_fft_crosscheck.csv", validations, replace)
    report = dict(
        jobs=300, entries_per_job=400000, burnin_entries=0, thinning=1,
        autocorrelation="Existing MaCh3 MCMCProcessor::AutoCorrelation_FFT; circular (no zero padding).",
        lag_zero="ROOT underflow bin 0; read bins 0..24999",
        tau="Geyer initial-positive/initial-monotone paired ACF; -1+2*sum(pair minima), pairs start rho[0]+rho[1].",
        cautions=[
            "ESS is descriptive, not a convergence certificate; long-run ACF estimates from poorly mixed chains are uncertain.",
            "Tau integrates at most 25,000 lags; limit hits flagged. Four job-0 examples cross-checked with linear zero-padded FFT.",
            "Not the unwindowed MaCh3 ESS vector (which includes rho0 in 1+2*sum).",
            "accProb is clamped Metropolis proposal acceptance probability; observed six-parameter changes are a move proxy.",
            "Raw dCP and its jumps/ACF are seam-coordinate dependent near +/-pi.",
            "Cross-window Pearson/Spearman are descriptive associations, not causal tests; targets differ and windows are correlated.",
            "Between/within mean spread is mathematically coupled to Rhat; not independent explanatory evidence.",
            "Traces display block means, but statistics and histograms use every entry."
        ],
        validation="All 1,800 mean/variance summaries checked against independent Welford scans; selective pilot's six ACFs bitwise identical to full MaCh3 diagnostic.",
        seam_windows=[r["window"] for r in windows if r["crosses_angular_seam"]],
        correlations=comparisons, top_windows=sorted(windows, key=lambda r:r["rhat"], reverse=True)[:12]
    )
    (BASE / "results/method.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--replace", action="store_true", help="Regenerate this analysis's CSV/PDF outputs")
    main(parser.parse_args().replace)
