import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from estimators import (aggregate, inverse_hessian, log_bias, quantile,
                        quantile_influence, responsibilities, solve, variance)

HERE = Path(__file__).resolve().parent
NAMES = ("delta_cp", "sin_delta_cp", "jarlskog")
LABELS = ("delta_CP [rad]", "sin(delta_CP)", "Jarlskog J")
BLOCKS = (50000, 100000, 200000, 400000)


def table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def binary(path, dtype, shape):
    expected = math.prod(shape)*np.dtype(dtype).itemsize
    if path.stat().st_size != expected:
        raise RuntimeError(f"Wrong summary shape: {path}")
    return np.memmap(path, dtype=dtype, mode="r", shape=shape)


def batch_bootstrap(influence, seed=619, replicates=1000):
    shaped = influence.reshape(60, -1, influence.shape[-1])
    m = shaped.shape[1]
    generator = np.random.default_rng(seed)
    shifts = np.zeros((replicates, influence.shape[-1]))
    for window in range(60):
        counts = generator.multinomial(m, np.full(m, 1/m), size=replicates)
        shifts += (counts-1) @ shaped[window]
    return shifts


def corrected_influence(hist, weights, scores, inverse, q):
    p = hist.sum(axis=0)/weights.sum()
    direct = (hist-weights[:, None]*p)/weights.sum()
    return direct, direct+scores @ inverse @ q.T


def window_contributions(influence):
    a = influence.reshape(60, -1)
    m = a.shape[1]
    return np.sum((a-a.mean(axis=1, keepdims=True))**2, axis=1)*m/(m-1)


def main(cache, replace=False):
    results = HERE / "results"
    plots = HERE / "plots"
    if (results / "summary.json").exists() and not replace:
        raise RuntimeError("Analysis exists; use --replace to regenerate derived results")
    results.mkdir(exist_ok=True)
    plots.mkdir(exist_ok=True)
    meta = json.loads((cache / "metadata.json").read_text())
    if meta["entries"] != 120000000 or meta["windows"] != 60:
        raise RuntimeError("Inference requires the full balanced 60-window dataset")
    axes = np.load(cache / "axes.npz")
    nd = len(axes["delta_cp"])-1
    nbase = meta["entries"]//meta["base_block_entries"]
    counts = binary(cache / "delta_counts.bin", np.uint32, (nbase, nd))
    weights = binary(cache / "block_weight.bin", np.float64, (nbase,))
    weight2 = binary(cache / "block_weight2.bin", np.float64, (nbase,))
    np.testing.assert_array_equal(counts.sum(axis=1), meta["base_block_entries"])
    wtotal = float(weights.sum())
    center = (axes["delta_cp"][:-1]+axes["delta_cp"][1:])/2
    logpsi = log_bias(center, meta["centers"], meta["width"])
    f = -np.log(meta["z"])
    f -= f[-1]
    pooled = counts.sum(axis=0).astype(float)
    r, inverse, condition = inverse_hessian(logpsi, pooled, f)
    score_residual = pooled @ r / meta["entries"] - 1/60
    fit, fitting = solve(logpsi, pooled, f)
    dlog = logsumexp(logpsi+f, axis=1)-logsumexp(logpsi+fit, axis=1)
    # Gauge offsets cancel from normalized observables.
    dlog -= np.mean(dlog)
    coarse_counts = pooled.reshape(-1, 2).sum(axis=1)
    coarse_grid = center.reshape(-1, 2).mean(axis=1)
    coarse_psi = log_bias(coarse_grid, meta["centers"], meta["width"])
    coarse_fit, coarse_fitting = solve(coarse_psi, coarse_counts, f)
    grid_fit_difference = (fit-coarse_fit)-(fit-coarse_fit).mean()
    print("Normalization checks", fitting, "condition", condition, flush=True)

    # Finite perturbations check the implicit-normalization derivative independently.
    base_score = counts @ r / meta["entries"]
    generator = np.random.default_rng(128)
    perturbation = generator.normal(size=nbase).reshape(60, -1)
    perturbation -= perturbation.mean(axis=1, keepdims=True)
    direction = perturbation.ravel()
    delta_counts = direction @ counts
    r_fit, inv_fit, _ = inverse_hessian(logpsi, pooled, fit)
    predicted = -inv_fit @ (delta_counts @ r_fit / meta["entries"])
    epsilon = 1e-3
    perturbed_fit, _ = solve(logpsi, pooled+epsilon*delta_counts, fit)
    actual = (perturbed_fit-fit)/epsilon
    derivative_relative_error = float(np.linalg.norm(actual-predicted)/np.linalg.norm(predicted))
    if derivative_relative_error > .02:
        raise RuntimeError(f"Normalization derivative check failed: {derivative_relative_error}")

    # Five complete job-set reconstructions, compactly re-solved on the dCP grid.
    by_job_counts = np.asarray(counts).reshape(60, 5, 40, nd).sum(axis=(0, 2))
    job_fits = []
    job_solves = []
    for job in range(5):
        jf, diagnostic = solve(logpsi, by_job_counts[job], fit)
        job_fits.append(jf)
        job_solves.append(dict(job=job, **diagnostic))
    fig, axis = plt.subplots(figsize=(11,6))
    for job,jf in enumerate(job_fits):
        lw = -logsumexp(logpsi+jf, axis=1)
        mass = by_job_counts[job]*np.exp(lw-lw.max())
        mass /= mass.sum()
        axis.stairs(mass.reshape(-1,16).sum(axis=1)/np.diff(axes["delta_cp"][::16]),
                    axes["delta_cp"][::16], label=f"Job set {job}: 24M rows", lw=1.1)
    lw = -logsumexp(logpsi+fit, axis=1)
    mass = pooled*np.exp(lw-lw.max())
    mass /= mass.sum()
    axis.stairs(mass.reshape(-1,16).sum(axis=1)/np.diff(axes["delta_cp"][::16]),
                axes["delta_cp"][::16], label="Pooled full-data grid reconstruction", color="black", lw=2)
    axis.set(xlabel="delta_CP [rad]", ylabel="Normalized density", xlim=(-2.7,-.5),
             title="Five independently re-solved job-set reconstructions (binned estimating equations)")
    axis.legend(fontsize=8, ncol=2)
    axis.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(plots / "job_set_delta_cp.pdf")
    plt.close(fig)
    all_boundaries, all_moments, resolution_rows, job_rows, cdf_rows, contributions = [], [], [], [], [], []
    observable_summary = {}
    with PdfPages(plots / "posterior_precision.pdf") as pdf:
        for obs, (name, label) in enumerate(zip(NAMES, LABELS)):
            edges = axes[name]
            ny = len(edges)-1
            mid = (edges[:-1]+edges[1:])/2
            hbase = binary(cache / f"observable_{obs}_hist.bin", np.float64, (nbase, ny))
            moments = binary(cache / f"observable_{obs}_moments.bin", np.float64, (nbase, 3))
            raw = binary(cache / f"observable_{obs}_raw.bin", np.uint64, (ny,))
            marginal = hbase.sum(axis=0)
            p = marginal/wtotal
            np.testing.assert_allclose(marginal.sum(), wtotal, rtol=2e-13)
            if obs == 0:
                joint_r = marginal[:, None]*r
            else:
                joint = binary(cache / f"observable_{obs}_joint.bin", np.float64, (nd, ny))
                np.testing.assert_allclose(joint.sum(axis=0), marginal, rtol=2e-12, atol=1e-290)
                joint_r = joint.T @ r
            total_wr = joint_r.sum(axis=0)
            q = (joint_r-p[:, None]*total_wr)/wtotal
            exact_mean = float(moments[:, 0].sum()/wtotal)
            exact_second = float(moments[:, 1].sum()/wtotal)
            exact_positive = float(moments[:, 2].sum()/wtotal)
            qmoments = np.stack([
                (mid @ joint_r - exact_mean*total_wr)/wtotal,
                ((mid**2) @ joint_r - exact_second*total_wr)/wtotal,
                ((mid > 0) @ joint_r - exact_positive*total_wr)/wtotal,
            ], axis=1)
            # Compare a delta-bin integration to the exact saved-weight density.
            if obs == 0:
                ratio = np.exp(dlog-np.max(dlog))
                refit_p = p*ratio
                refit_p /= refit_p.sum()
                refit_cdf_shift = float(np.max(abs(np.cumsum(refit_p-p))))
                refit_mean_shift = float(mid @ (refit_p-p))
            else:
                ratio = np.exp(dlog-np.max(dlog))
                refit_p = ratio @ joint
                refit_p /= refit_p.sum()
                refit_cdf_shift = float(np.max(abs(np.cumsum(refit_p-p))))
                refit_mean_shift = float(mid @ (refit_p-p))
            quantiles = []
            for sigma in [1, 3, 5]:
                tail = .5*math.erfc(sigma/math.sqrt(2))
                quantiles.extend([(sigma, "lower", tail), (sigma, "upper", 1-tail)])
            curves = {}
            bootstrap_vectors = {}
            moment_vectors = {}
            for length in BLOCKS:
                grouping = length//meta["base_block_entries"]
                h = aggregate(hbase, grouping)
                wb = aggregate(weights, grouping)
                scores = aggregate(base_score, grouping)
                direct, influence = corrected_influence(h, wb, scores, inverse, q)
                mass_error = np.max(abs(influence.sum(axis=1)))
                if mass_error > 1e-11:
                    raise RuntimeError("Normalization influence does not conserve probability")
                # The last block size is whole jobs; it is an empirical between-job diagnostic.
                cdf_influence = np.cumsum(influence, axis=1)
                se = np.sqrt(variance(cdf_influence))
                curves[length] = se
                for index in range(0, ny, 8):
                    cdf_rows.append(dict(observable=name, block_entries=length,
                                         x=edges[index+1], cdf=float(np.cumsum(p)[index]),
                                         cdf_mcse=float(se[index])))
                bm = aggregate(moments, grouping)
                central = np.array([exact_mean, exact_second, exact_positive])
                m_direct = (bm-wb[:, None]*central)/wtotal
                m_influence = m_direct+scores @ inverse @ qmoments
                m_se = np.sqrt(variance(m_influence))
                m_fixed = np.sqrt(variance(m_direct))
                moment_vectors[length] = m_influence
                for j, kind in enumerate(["mean", "second_moment", "probability_positive"]):
                    all_moments.append(dict(observable=name, statistic=kind, block_entries=length,
                                            estimate=central[j], mcse=m_se[j],
                                            fixed_normalization_mcse=m_fixed[j]))
                if length in (100000, 400000):
                    for j, kind in enumerate(["mean", "probability_positive"]):
                        column = 0 if kind == "mean" else 2
                        v = window_contributions(m_influence[:,column])
                        contributions.extend(dict(observable=name, statistic=kind, block_entries=length,
                                                  window=i, variance=float(value),
                                                  fraction=float(value/v.sum()))
                                             for i,value in enumerate(v))
                scalar_influence = []
                for sigma, side, probability in quantiles:
                    value, index, cif, qif = quantile_influence(influence, edges, p, probability)
                    fraction = quantile(p, edges, probability)[2]
                    tail_blocks = (h[:, :index].sum(axis=1)+fraction*h[:,index] if side=="lower"
                                   else h[:,index+1:].sum(axis=1)+(1-fraction)*h[:,index])
                    supported_blocks = int(np.count_nonzero(tail_blocks))
                    raw_beyond = int(raw[:index].sum() if side == "lower" else raw[index+1:].sum())
                    _, _, _, fixed_qif = quantile_influence(direct, edges, p, probability)
                    qse = float(np.sqrt(variance(qif)))
                    tail_se = float(np.sqrt(variance(cif)))
                    tail_mass = min(probability, 1-probability)
                    ratio_error = tail_se/tail_mass
                    flags = []
                    if sigma == 5:
                        flags.append("5sigma_tail_not_independently_validated")
                    if ratio_error > .2:
                        flags.append("tail_MCSE_exceeds_20percent_of_tail_mass")
                    if qse < (edges[index+1]-edges[index]):
                        flags.append("bin_resolution_limits_boundary_MCSE")
                    if value-1.96*qse < edges[0] or value+1.96*qse > edges[-1]:
                        flags.append("linear_endpoint_error_reaches_support_boundary")
                    if index in (0, ny-1):
                        flags.append("endpoint_in_edge_bin")
                    if raw_beyond == 0:
                        flags.append("tail_not_resolved_beyond_boundary_bin")
                    if supported_blocks < 10:
                        flags.append("tail_supported_by_fewer_than_10_batches")
                    scalar_influence.append(qif)
                    if length in (100000, 400000):
                        v = window_contributions(qif)
                        contributions.extend(dict(observable=name, statistic=f"q{sigma}_{side}",
                                                  block_entries=length, window=i,
                                                  variance=float(value), fraction=float(value/v.sum()))
                                             for i,value in enumerate(v))
                    row = dict(observable=name, sigma=sigma, side=side,
                               credible_mass=math.erf(sigma/math.sqrt(2)),
                               quantile_probability=probability, estimate=value,
                               bin_low=edges[index], bin_high=edges[index+1],
                               block_entries=length, mcse_linearized=qse,
                               fixed_normalization_mcse=float(np.sqrt(variance(fixed_qif))),
                               tail_probability_mcse=tail_se, tail_mcse_over_tail_mass=ratio_error,
                               raw_entries_beyond_boundary_bin=raw_beyond,
                               raw_entries_in_boundary_bin=int(raw[index]),
                               batches_with_tail_weight=supported_blocks,
                               flags=";".join(flags) or "conditional_on_stationary_exploration")
                    all_boundaries.append(row)
                    if length == 100000:
                        coarse_edges = edges[::2]
                        if coarse_edges[-1] != edges[-1]:
                            coarse_edges = np.r_[coarse_edges, edges[-1]]
                        coarse_p = np.add.reduceat(p, np.arange(0, ny, 2))
                        coarse_value = quantile(coarse_p, coarse_edges, probability)[0]
                        resolution_rows.append(dict(observable=name, sigma=sigma, side=side,
                                                    fine=value, coarsened=coarse_value,
                                                    absolute_shift=abs(coarse_value-value),
                                                    bin_width=edges[index+1]-edges[index],
                                                    compressed_refit_quantile=quantile(refit_p,edges,probability)[0]))
                bootstrap_vectors[length] = np.stack(scalar_influence, axis=1)
                del h, direct, influence, cdf_influence
            # Cheap bootstrap of the *linearized* complete estimator, not a nonlinear re-solve bootstrap.
            replicates = batch_bootstrap(np.c_[bootstrap_vectors[100000], moment_vectors[100000]])
            bsd = replicates.std(axis=0, ddof=1)
            for j, (sigma, side, probability) in enumerate(quantiles):
                row = next(rw for rw in all_boundaries if rw["observable"] == name and
                           rw["block_entries"] == 100000 and rw["sigma"] == sigma and rw["side"] == side)
                row["bootstrap_linearized_sd"] = float(bsd[j])
            # Uniform CSV schema: leave bootstrap column empty for non-default block sizes.
            for row in all_boundaries:
                row.setdefault("bootstrap_linearized_sd", "")
            for j, kind in enumerate(["mean", "second_moment", "probability_positive"]):
                row = next(rw for rw in all_moments if rw["observable"] == name and
                           rw["block_entries"] == 100000 and rw["statistic"] == kind)
                row["bootstrap_linearized_sd"] = float(bsd[6+j])
            for row in all_moments:
                row.setdefault("bootstrap_linearized_sd", "")
            # Per-job values use fixed normalization plus its linear response for all observables.
            by_job_hist = np.asarray(hbase).reshape(60, 5, 40, ny).sum(axis=2)
            by_job_w = np.asarray(weights).reshape(60, 5, 40).sum(axis=2)
            by_job_s = base_score.reshape(60, 5, 40, 60).sum(axis=2)
            job_direct = (by_job_hist-by_job_w[:, :, None]*p)/wtotal
            job_influence = job_direct+by_job_s @ inverse @ q.T
            job_influence -= job_influence.mean(axis=1,keepdims=True)
            for j in range(5):
                for sigma, side, prob in quantiles:
                    value, _, _, qif = quantile_influence(job_influence.reshape(300, ny), edges, p, prob)
                    shift = 5*qif.reshape(60, 5).sum(axis=0)[j]
                    record = dict(observable=name, job=j, sigma=sigma, side=side,
                                  boundary_linearized=value+shift, boundary_nonlinear_grid="")
                    if obs == 0:
                        # Reweight the job's actual dCP counts with its independently solved normalizations.
                        logw = -logsumexp(logpsi+job_fits[j], axis=1)
                        mass = by_job_counts[j]*np.exp(logw-logw.max())
                        mass /= mass.sum()
                        record["boundary_nonlinear_grid"] = quantile(mass, edges, prob)[0]
                    job_rows.append(record)
            observable_summary[name] = dict(
                mean=exact_mean, posterior_sd=math.sqrt(max(0,exact_second-exact_mean**2)),
                probability_positive=exact_positive,
                refit_compressed_max_cdf_shift=refit_cdf_shift,
                refit_compressed_mean_shift=refit_mean_shift,
                weight_only_kish_ess=wtotal*wtotal/float(weight2.sum()),
            )
            # Coarse density plot with pointwise (not simultaneous) Monte Carlo error bands.
            groups = np.arange(0, ny, 32)
            plot_edges = np.r_[edges[groups], edges[-1]]
            plot_p = np.add.reduceat(p, groups)
            h100 = aggregate(hbase, 10)
            coarsened_h = np.add.reduceat(h100, groups, axis=1)
            qcoarse = np.add.reduceat(q, groups, axis=0)
            _, coarse_influence = corrected_influence(
                coarsened_h, aggregate(weights,10), aggregate(base_score,10), inverse, qcoarse)
            plot_error = np.sqrt(variance(coarse_influence))
            widths = np.diff(plot_edges)
            fig, ax = plt.subplots(2, 1, figsize=(11, 9))
            display_edges = plot_edges+1 if name == "sin_delta_cp" else plot_edges
            display_cdf = edges[1:]+1 if name == "sin_delta_cp" else edges[1:]
            ax[0].stairs(plot_p/widths, display_edges, label="Full-data posterior", color="navy")
            ax[0].stairs(np.maximum(0,plot_p-1.96*plot_error)/widths, display_edges,
                         color="cornflowerblue", label="Pointwise +/-1.96 MCSE (100k batches)")
            ax[0].stairs((plot_p+1.96*plot_error)/widths, display_edges, color="cornflowerblue")
            for rw in all_boundaries:
                if rw["observable"] == name and rw["block_entries"] == 100000 and rw["sigma"] in (3,5):
                    ax[0].axvline(rw["estimate"]+(1 if name == "sin_delta_cp" else 0),
                                  color="darkorange" if rw["sigma"]==3 else "purple",
                                  ls="--" if rw["sigma"]==3 else ":",
                                  label=f"{rw['sigma']} sigma equal-tail boundaries" if rw["side"]=="lower" else None)
            display_label = "1 + sin(delta_CP) (distance from lower support, log axis)" if name=="sin_delta_cp" else label
            ax[0].set(xlabel=display_label, ylabel="Probability density",
                      title=f"{name}: posterior width is not Monte Carlo error")
            ax[0].legend(fontsize=8)
            cdf = np.cumsum(p)
            ax[1].plot(display_cdf, cdf, color="navy")
            ax[1].fill_between(display_cdf, np.maximum(0,cdf-1.96*curves[100000]),
                               np.minimum(1,cdf+1.96*curves[100000]), alpha=.3, color="cornflowerblue")
            ax[1].set(xlabel=display_label, ylabel="CDF (logit scale)", yscale="logit",
                      ylim=(1e-8,1-1e-8))
            if name == "sin_delta_cp":
                for axis in ax:
                    axis.set_xscale("log")
                    axis.set_xlim(1e-15,.6)
                ax[0].set_yscale("log")
                ax[0].set_ylim(.01, 3*np.max((plot_p+1.96*plot_error)/widths))
                ax[0].set_ylabel("Probability density (log; display floor 0.01)")
            else:
                lo = quantile(p,edges,.5*math.erfc(5/math.sqrt(2)))[0]
                hi = quantile(p,edges,1-.5*math.erfc(5/math.sqrt(2)))[0]
                for axis in ax:
                    axis.set_xlim(lo-.1*(hi-lo), hi+.1*(hi-lo))
            for axis in ax:
                axis.grid(alpha=.2)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
            # Block-size sensitivity of boundary MCSE.
            fig, ax = plt.subplots(figsize=(11, 7))
            for sigma, side, _ in quantiles:
                selected = [rw for rw in all_boundaries if rw["observable"] == name and
                            rw["sigma"]==sigma and rw["side"]==side]
                ax.plot([rw["block_entries"] for rw in selected],
                        [rw["mcse_linearized"] for rw in selected], ".-",
                        label=f"{sigma} sigma {side}")
            ax.set(xlabel="Non-overlapping batch length (entries)",
                   ylabel=f"Linearized boundary MCSE ({label})",
                   title=f"{name}: block-length sensitivity; 400k = whole independent jobs",
                   yscale="log")
            ax.legend()
            ax.grid(alpha=.2)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
            print("Completed", name, observable_summary[name], flush=True)
            del hbase, joint_r, by_job_hist, job_direct, job_influence
    table(results / "credible_boundaries.csv", all_boundaries)
    table(results / "moments.csv", all_moments)
    table(results / "bin_resolution.csv", resolution_rows)
    table(results / "job_set_boundaries.csv", job_rows)
    if max(abs(float(rw["boundary_linearized"])-float(rw["boundary_nonlinear_grid"]))
           for rw in job_rows if rw["observable"]=="delta_cp") > .05:
        raise RuntimeError("Independent job-set linear response disagrees substantially with actual re-solves")
    table(results / "cdf_mcse.csv", cdf_rows)
    table(results / "window_variance_contributions.csv", contributions)
    fig, axes_plot = plt.subplots(3,1,figsize=(12,10),sharex=True)
    for ax,name in zip(axes_plot,NAMES):
        for statistic in ["mean","q3_lower","q3_upper","q5_lower","q5_upper"]:
            selected = [rw for rw in contributions if rw["observable"]==name and
                        rw["statistic"]==statistic and rw["block_entries"]==400000]
            ax.plot([rw["window"] for rw in selected], [rw["fraction"] for rw in selected],
                    ".-", label=statistic, lw=.9, ms=3)
        title = name
        if name != "delta_cp":
            title += " (q5_lower has sparse support: diagnostic, not allocation-ready)"
        ax.set(ylabel="Fraction of estimated variance", title=title)
        ax.legend(fontsize=8, ncol=5)
        ax.grid(alpha=.2)
    axes_plot[-1].set_xlabel("Window (whole-job batches; conditional on adequate exploration)")
    fig.tight_layout()
    fig.savefig(plots / "window_variance_contributions.pdf")
    plt.close(fig)
    summary = dict(
        input=meta["input"], entries=meta["entries"], block_lengths=list(BLOCKS),
        observables=observable_summary, equal_tail_not_HPD=True,
        normalization=dict(condition_number_fixed_gauge=condition,
                           saved_normalization_max_score=float(abs(score_residual).max()),
                           compressed_refit=fitting, coarse_refit=coarse_fitting,
                           grid_free_energy_max_change=float(abs(grid_fit_difference).max()),
                           implicit_derivative_relative_error=derivative_relative_error,
                           independent_job_set_solves=job_solves),
        limitations=[
            "Conditional on stationary adequate exploration; cannot detect modes missing from every job.",
            "Batch-means MCSE includes first-order uncertainty in fitted umbrella normalizations.",
            "Histogram-center quadrature approximates normalization responses; resolution checks are separate outputs.",
            "The 1000 replicates bootstrap linearized block influence, NOT full nonlinear reconstructions.",
            "No Poisson histogram errors or weight-only ESS used as MCMC error estimates.",
            "400k batches are whole jobs; common starts can cause dependence or common equilibration bias.",
            "Equal-tailed marginal credible bounds; delta_cp uses the [-pi,pi] coordinate, not circular shortest arcs.",
            "3sigma mass is 0.9973002039; 5sigma mass is 0.9999994267; these are not discovery significances.",
            "5sigma claims require validation beyond a single ensemble; tiny nominal tail weights are not proof of precision.",
            "J and sine credible intervals depend on their induced marginal distributions, not transformed delta intervals.",
            "Pointwise 1.96-MCSE bands are not simultaneous posterior bands or physical credible regions."
        ])
    summary["window_attribution"] = {
        f"{name}/{statistic}": sorted(
            [dict(window=rw["window"], fraction=rw["fraction"]) for rw in contributions
             if rw["observable"]==name and rw["statistic"]==statistic and rw["block_entries"]==400000],
            key=lambda rw:rw["fraction"], reverse=True)
        for name in NAMES for statistic in ["mean","q3_lower","q3_upper","q5_lower","q5_upper"]
    }
    nonlinear_checks = []
    if (results / "nonlinear_delta_validation.csv").exists():
        with (results / "nonlinear_delta_validation.csv").open() as stream:
            nonlinear_checks = list(csv.DictReader(stream))
    summary["nonlinear_delta_bootstrap"] = nonlinear_checks
    (results / "summary.json").write_text(json.dumps(summary, indent=2))
    write_report(summary, all_boundaries, all_moments, resolution_rows, job_rows)


def write_report(summary, boundaries, moments, resolutions, jobs):
    rare_j = next(r for r in boundaries if r["observable"]=="jarlskog" and r["sigma"]==5
                  and r["side"]=="lower" and r["block_entries"]==100000)
    peak_fraction = sum(rw["fraction"] for rw in summary["window_attribution"]["delta_cp/mean"]
                        if 14<=rw["window"]<=17)
    rare_j_window = summary["window_attribution"]["jarlskog/q5_lower"][0]["window"]
    lines = [
        "# Full-data umbrella posterior precision: first pass", "",
        "120 million weighted rows; no new sampler or production job. "
        "Credible regions below are central equal-tailed marginal intervals, not HPD sets, "
        "likelihood thresholds, or discovery significance.", "",
        "## Central results and conditional Monte Carlo error", "",
        "Default MCSE uses 100,000-entry non-overlapping batches, stratified by window. "
        "It propagates both empirical fluctuations and first-order fitted-normalization uncertainty. "
        "This is conditional on adequate stationary exploration; see the block-length study.", "",
        "| Observable | Mean | MCSE(mean), 100k | Posterior SD | P(observable > 0) |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for name in NAMES:
        s = summary["observables"][name]
        m = next(r for r in moments if r["observable"]==name and r["statistic"]=="mean" and r["block_entries"]==100000)
        lines.append(f"| {name} | {s['mean']:.8g} | {m['mcse']:.3g} | {s['posterior_sd']:.6g} | {s['probability_positive']:.6g} |")
    lines.extend(["", "## Credible-boundary locations", "",
                  "| Observable | Mass label | Lower | MCSE(lower) | Upper | MCSE(upper) |",
                  "| --- | --- | ---: | ---: | ---: | ---: |"])
    for name in NAMES:
        for sigma in [1,3,5]:
            selected = [r for r in boundaries if r["observable"]==name and r["sigma"]==sigma and r["block_entries"]==100000]
            lo,hi = selected
            lower_text = (f"-1 + {lo['estimate']+1:.3g}" if name=="sin_delta_cp" else f"{lo['estimate']:.9g}")
            if name=="sin_delta_cp" and sigma==5:
                lower_text += " (unresolved)"
            lines.append(f"| {name} | {sigma} sigma | {lower_text} | {lo['mcse_linearized']:.3g} | "
                         f"{hi['estimate']:.9g} | {hi['mcse_linearized']:.3g} |")
    lines.extend(["", "**Do not interpret the displayed digits or a small nominal MCSE as established 5-sigma accuracy.** "
                  "Every 5-sigma entry is explicitly marked unvalidated. "
                  "Bin brackets, MCSE/tail-mass ratios and boundary/support warnings are in the CSV.", "",
                  "The lower 5-sigma sine boundary is concentrated in the first occupied endpoint bin: "
                  "its tiny numerical MCSE is not evidence that a 1e-15-scale location is measured. "
                  f"The lower 5-sigma J boundary has {rare_j['raw_entries_beyond_boundary_bin']} raw rows strictly beyond its boundary bin "
                  "(repeated rows are not independent). Both are fragile.", "",
                  "Umbrella sampling deliberately oversamples rare delta-CP regions, so raw tail counts "
                  "must not be interpreted as 120M times the target tail probability. Conversely, "
                  "a delta-only bias does not guarantee efficient exploration of rare Jarlskog tails "
                  "involving the mixing angles.", "",
                  "## Block-length sensitivity", "",
                  "| Observable / statistic | 50k MCSE | 100k MCSE | 200k MCSE | 400k MCSE (whole jobs) |",
                  "| --- | ---: | ---: | ---: | ---: |"])
    for name in NAMES:
        for statistic in ["mean", "probability_positive"]:
            selected = [r for r in moments if r["observable"]==name and r["statistic"]==statistic]
            lines.append(f"| {name} / {statistic} | " + " | ".join(f"{r['mcse']:.3g}" for r in selected) + " |")
    lines.extend(["", "Increasing MCSE with block length means the shorter-block estimate is not a demonstrated plateau. "
                  "Whole-job batches retain between-job disagreement, but there are only five jobs/window, "
                  "and shared starts do not establish independently equilibrated replicas.", "",
                  "## Which windows matter?", "",
                  f"Whole-job variance attribution puts about **{100*peak_fraction:.1f}% of the delta-CP mean variance in "
                  "windows 14-17**. The important windows depend on the observable: delta-CP lower "
                  "3/5-sigma boundaries receive substantial contributions from windows 2-12, not only "
                  "the visibly problematic peak. The fragile lower 5-sigma J estimate is dominated "
                  f"by window {rare_j_window}; this is a support warning, not a robust allocation prescription. "
                  "See the per-observable contribution tables/plot.", "",
                  "## Nonlinear delta-CP bootstrap cross-check", "",
                  "The compact 4096-bin estimating equations were re-solved in every replicate: "
                  "100 replicates each for 100k and 200k batches, around one minute locally. "
                  "This resamples observed batches without generating new MCMC samples. "
                  "It validates the delta-CP calculation only, not the exceptionally close-to-support "
                  "sin(delta_CP) boundary or the full joint Jarlskog estimator.", "",
                  "- [Bootstrap versus linearized errors](plots/nonlinear_delta_bootstrap.pdf)",
                  "- [Numerical comparison](results/nonlinear_delta_validation.csv)",
                  "- [All 200 bootstrap reconstructions](results/nonlinear_delta_bootstrap.csv)",
                  "- [Bootstrap method, seed and timing](results/nonlinear_bootstrap_method.json)", "",
                  "## Checks", "",
                  "- Scan validates every row's window and stored step against the five-job ordering.",
                  "- Stored weights are checked against the exact triple-image quartic bias and saved "
                  "full-precision normalizations at every 10k-entry block start.",
                  "- Jarlskog is calculated from all three sampled mixing angles on each row, not fixed angles.",
                  "- Every marginal histogram reproduces the exact total weighted mass.",
                  "- Exact scalar means use row-level values; quantiles are histogram-interpolated "
                  "with explicit bin brackets and a coarsened-grid check.",
                  f"- Fixed-gauge normalization Hessian condition number: {summary['normalization']['condition_number_fixed_gauge']:.5g}.",
                  f"- Finite-perturbation normalization derivative relative error: {summary['normalization']['implicit_derivative_relative_error']:.3g}.",
                  "- Five job-set delta-CP reconstructions are actually re-solved on a compact grid; "
                  "other observable job-set boundaries are first-order reconstructions, explicitly labeled.",
                  "- Bootstrap replicates resample complete linearized batches, including normalization response; "
                  "they are not full nonlinear bootstrap solves.", "",
                  "## Files", "",
                  "- [Plots: densities/CDFs and block-size sensitivity](plots/posterior_precision.pdf)",
                  "- [Credible boundaries, MCSEs and warnings](results/credible_boundaries.csv)",
                  "- [Means, moments and sign probabilities](results/moments.csv)",
                  "- [Fine versus coarsened quantile bins](results/bin_resolution.csv)",
                  "- [Five job-set boundaries](results/job_set_boundaries.csv)",
                  "- [Independently re-solved job-set delta-CP densities](plots/job_set_delta_cp.pdf)",
                  "- [CDF MCSE curves](results/cdf_mcse.csv)",
                  "- [Observable-specific window variance contributions](results/window_variance_contributions.csv)",
                  "- [Window contribution plots](plots/window_variance_contributions.pdf)",
                  "- [Machine-readable summary and limitations](results/summary.json)",
                  "- [Input provenance and exact saved normalization constants](cache/metadata.json)",
                  "- [Analysis log](log/analyse.log) and [scan log](log/extract.log)", "",
                  "## What would need jobs?", "",
                  "No cluster jobs were launched. Recommended follow-ups, in order:", "",
                  "1. Validate nonlinear resampling for Jarlskog and endpoint-sensitive sin(delta_CP), "
                  "not just delta_CP. The current compact nonlinear bootstrap already re-solves delta_CP "
                  "for 100 replicates each at 100k and 200k block lengths in about one minute; no jobs "
                  "are needed for that check. Extending joint-observable resampling needs a different "
                  "summary or additional scans; benchmark before submitting anything.",
                  "2. Longer independent continuations for windows contributing most to the chosen tail/interval variance. "
                  "Use frozen proposals, independent seeds and enough length to demonstrate stable batch estimates.",
                  "3. Independent overdispersed full-ensemble replication to test common-start and hidden-mode bias, "
                  "especially before relying on 5-sigma tail boundaries.", "",
                  "A width study or restricted LLH scan is a separate robustness check, not a replacement "
                  "for Monte Carlo error propagation.", ""])
    (HERE / "REPORT.md").write_text("\n".join(lines))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, default=HERE / "cache")
    parser.add_argument("--replace", action="store_true")
    args = parser.parse_args()
    main(args.cache, args.replace)
