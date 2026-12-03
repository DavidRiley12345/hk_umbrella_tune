"""Compact equal-population umbrella estimating equations and their linear response."""
import numpy as np
from scipy.special import logsumexp


def log_bias(grid, centers, width=.25):
    displacement = grid[:, None, None] - np.asarray(centers)[None, :, None] - 2*np.pi*np.arange(-1, 2)
    return logsumexp(-displacement**4/(4*width**4), axis=2)


def responsibilities(logpsi, f):
    a = logpsi + f
    return np.exp(a-logsumexp(a, axis=1)[:, None])


def solve(logpsi, counts, initial, tolerance=1e-11):
    """Equal sample counts per window; fix the final free energy as gauge."""
    c = np.array(counts, dtype=float, copy=True)
    c = c/c.sum()
    k = logpsi.shape[1]
    f = np.asarray(initial).copy()
    f -= f[-1]

    def objective(x):
        return c @ logsumexp(logpsi+x, axis=1) - x.mean()

    for iteration in range(100):
        r = responsibilities(logpsi, f)
        gradient = c @ r - 1/k
        if np.max(abs(gradient)) < tolerance:
            return f, dict(iterations=iteration, max_score=float(np.max(abs(gradient))))
        hessian = np.diag(c @ r) - r.T @ (c[:, None]*r)
        direction = np.linalg.solve(hessian[:-1, :-1], -gradient[:-1])
        step = np.r_[direction, 0.]
        old = objective(f)
        scale = 1.
        while scale > 2**-30:
            trial = f + scale*step
            if objective(trial) <= old + 1e-4*scale*(gradient @ step) + 1e-14:
                f = trial
                break
            scale /= 2
        else:
            raise RuntimeError("Normalization Newton line search failed")
    raise RuntimeError("Compressed normalization solve failed to converge")


def inverse_hessian(logpsi, counts, f):
    r = responsibilities(logpsi, f)
    c = np.array(counts, dtype=float, copy=True)
    c /= c.sum()
    h = np.diag(c @ r) - r.T @ (c[:, None]*r)
    eigenvalues = np.linalg.eigvalsh(h[:-1, :-1])
    if eigenvalues[0] <= 0:
        raise RuntimeError("Disconnected or numerically singular umbrella overlap")
    inverse = np.zeros_like(h)
    inverse[:-1, :-1] = np.linalg.inv(h[:-1, :-1])
    return r, inverse, float(eigenvalues[-1]/eigenvalues[0])


def quantile(probabilities, edges, q):
    p = np.asarray(probabilities)
    if np.any(p < 0) or not np.isclose(p.sum(), 1):
        raise ValueError("Invalid normalized histogram")
    cdf = np.cumsum(p)
    index = min(int(np.searchsorted(cdf, q)), len(p)-1)
    before = cdf[index-1] if index else 0.
    fraction = np.clip((q-before)/p[index], 0, 1)
    value = edges[index] + fraction*(edges[index+1]-edges[index])
    return float(value), index, float(fraction)


def quantile_influence(hist_influence, edges, probability, q):
    value, index, fraction = quantile(probability, edges, q)
    cdf_influence = hist_influence[:, :index].sum(axis=1) + fraction*hist_influence[:, index]
    density = probability[index]/(edges[index+1]-edges[index])
    return value, index, cdf_influence, -cdf_influence/density


def variance(influence, windows=60):
    """Independent non-overlapping batch-means variance, stratified by window."""
    a = np.asarray(influence)
    shaped = a.reshape((windows, -1) + a.shape[1:])
    m = shaped.shape[1]
    if m < 2:
        raise ValueError("At least two batches per window required")
    centered = shaped-shaped.mean(axis=1, keepdims=True)
    return np.sum(centered**2, axis=(0, 1))*m/(m-1)


def aggregate(array, blocks):
    if len(array) % blocks:
        raise ValueError("Block grouping does not divide the dataset")
    return array.reshape((-1, blocks) + array.shape[1:]).sum(axis=1)
