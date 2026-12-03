import csv
import math
import os
from pathlib import Path

os.sched_setaffinity(0, {16})
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BASE = Path(__file__).resolve().parent
TARGET_SIGMA = 0.20
WIDTH = 0.25
GAUSSIAN_BIAS_SIGMA = WIDTH * math.sqrt(2 * math.gamma(.75) / math.gamma(.25))
X = np.linspace(-3, 3, 60001)


def density(logp, grid=X):
    p = np.exp(logp - np.max(logp))
    p /= np.trapz(p, grid)
    if not np.all(np.isfinite(p)) or max(p[0], p[-1]) > 1e-10:
        raise RuntimeError("Invalid or insufficient integration domain")
    mean = np.trapz(grid*p, grid)
    sd = np.sqrt(np.trapz((grid-mean)**2*p, grid))
    return p, mean, sd


def evaluate(center, grid=X):
    target_log = -.5*(grid/TARGET_SIGMA)**2
    quartic_log = -(grid-center)**4 / (4*WIDTH**4)
    gaussian_log = -.5*((grid-center)/GAUSSIAN_BIAS_SIGMA)**2
    product, mean, sd = density(target_log + quartic_log, grid)
    control, control_mean, control_sd = density(target_log + gaussian_log, grid)
    analytic_sd = (TARGET_SIGMA**-2 + GAUSSIAN_BIAS_SIGMA**-2)**-.5
    analytic_mean = center * TARGET_SIGMA**2 / (TARGET_SIGMA**2 + GAUSSIAN_BIAS_SIGMA**2)
    np.testing.assert_allclose([control_mean, control_sd], [analytic_mean, analytic_sd], atol=1e-12)
    mode = grid[np.argmax(product)]
    local_sd = (TARGET_SIGMA**-2 + 3*(mode-center)**2/WIDTH**4)**-.5
    return product, control, dict(
        center_separation_rad=center, quartic_product_mean=mean,
        quartic_product_mode=mode, quartic_product_sd=sd,
        gaussian_product_sd=control_sd, local_curvature_sd=local_sd)


def main():
    output = BASE / "plots/toy_target_bias_overlap.pdf"
    table = BASE / "results/toy_overlap_widths.csv"
    if output.exists() or table.exists():
        raise RuntimeError("Refusing to overwrite toy outputs")
    centers = np.linspace(0, 1.5, 151)
    rows = [evaluate(c)[2] for c in centers]
    chosen = [0, .5, 1, 1.5]
    for c in chosen:
        full = evaluate(c)[2]
        coarse = evaluate(c, X[::2])[2]
        np.testing.assert_allclose(full["quartic_product_sd"], coarse["quartic_product_sd"], atol=1e-10)
        if full["quartic_product_sd"] > TARGET_SIGMA:
            raise RuntimeError("Unexpected broadening beyond Gaussian target")
    with table.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    target = density(-.5*(X/TARGET_SIGMA)**2)[0]
    with PdfPages(output) as pdf:
        fig, axes = plt.subplots(2, 2, figsize=(12, 9), sharex=True, sharey=True)
        for ax, center in zip(axes.flat, chosen):
            product, control, result = evaluate(center)
            bias = density(-(X-center)**4/(4*WIDTH**4))[0]
            ax.plot(X, target, color="grey", label="Gaussian target")
            ax.plot(X, bias, color="darkorange", label="Quartic bias")
            ax.plot(X, product, color="royalblue", lw=2, label="Normalized target x quartic bias")
            ax.plot(X, control, color="seagreen", ls="--", label="Target x Gaussian bias (control)")
            ax.set_title(f"Bias centre = {center:.1f} rad; product SD = {result['quartic_product_sd']:.3f} rad")
            ax.set(xlim=(-.6, 2.2), xlabel="x = delta_cp - target centre (rad)", ylabel="Normalized density")
            ax.grid(alpha=.2)
        axes[0,0].legend(fontsize=8)
        fig.suptitle("PDF-only toy: wider aligned product, narrower tail overlap\n"
                     "Gaussian target SD = 0.20 rad; actual quartic-bias width parameter = 0.25 rad")
        fig.text(.5, .012,
                 f"Control Gaussian bias has the same SD as the quartic bias ({GAUSSIAN_BIAS_SIGMA:.4f} rad). "
                 "Illustrative real-line model, not a fit; no sampler.", ha="center", fontsize=9)
        fig.tight_layout(rect=(0,.035,1,.94))
        pdf.savefig(fig)
        plt.close(fig)
        fig, ax = plt.subplots(figsize=(11, 7))
        ax.plot(centers, [r["quartic_product_sd"] for r in rows], lw=2, label="Gaussian target x quartic bias: integrated SD")
        ax.plot(centers, [r["local_curvature_sd"] for r in rows], ls=":", label="Quartic product: local-curvature approximation")
        ax.axhline(rows[0]["gaussian_product_sd"], color="seagreen", ls="--", label="Gaussian target x Gaussian bias: constant SD")
        ax.axhline(TARGET_SIGMA, color="grey", ls="-.", label="Unbiased Gaussian target SD")
        for center in chosen:
            result = evaluate(center)[2]
            ax.plot(center, result["quartic_product_sd"], "o", color="royalblue")
        ax.set(xlabel="Separation of target and bias centres (rad)", ylabel="SD of normalized PDF (rad)",
               title="Quartic bias has a flat centre but increasingly steep flanks")
        ax.grid(alpha=.2)
        ax.legend()
        fig.text(.5,.015,
                 "Product proportional to exp[-x^2/(2 sigma^2) - (x-c)^4/(4 w^4)].\n"
                 "Negative-log curvature = 1/sigma^2 + 3(x-c)^2/w^4: always positive, so this toy cannot create multiple peaks.\n"
                 "Alignment does not broaden beyond the original target; it broadens relative to separated windows.",
                 ha="center", fontsize=10)
        fig.tight_layout(rect=(0,.10,1,1))
        pdf.savefig(fig)
        plt.close(fig)
    for c in chosen:
        print(evaluate(c)[2])
    print("Validated Gaussian control against exact mean/variance at all 151 separations; quartic widths stable under grid refinement.")
    print(output)


if __name__ == "__main__":
    main()
