import math
from pathlib import Path
import unittest

import numpy as np
from scipy.special import ndtr
from scipy.special import logsumexp

from estimators import (aggregate, inverse_hessian, log_bias, quantile,
                        quantile_influence, responsibilities, solve, variance)


class EstimatorTests(unittest.TestCase):
    def test_jarlskog_uses_all_three_squared_angles(self):
        import ROOT
        ROOT.gInterpreter.AddIncludePath(str(Path(__file__).resolve().parent))
        ROOT.gInterpreter.Declare('#include "scan.cpp"')
        value = ROOT.precision.jarlskog(.5, 1/3, .5, math.pi/2)
        self.assertAlmostEqual(value, 1/(6*math.sqrt(3)))
        self.assertAlmostEqual(ROOT.precision.jarlskog(.5, 1/3, .5, -math.pi/2), -value)
        self.assertEqual(ROOT.precision.jarlskog(.5, 0., .5, .8), 0.)
        self.assertEqual(ROOT.precision.jarlskog(.5, .2, .5, 0.), 0.)

    def test_gaussian_credible_boundaries(self):
        edges = np.linspace(-8, 8, 32001)
        p = np.diff(ndtr(edges))
        p /= p.sum()
        for sigma in [1, 3, 5]:
            q = .5*math.erfc(sigma/math.sqrt(2))
            self.assertAlmostEqual(quantile(p, edges, q)[0], -sigma, places=5)
            self.assertAlmostEqual(quantile(p, edges, 1-q)[0], sigma, places=5)

    def test_implicit_normalization_response(self):
        grid = np.linspace(-2, 2, 1024)
        logpsi = log_bias(grid, [-.5, .5], width=.6)
        target = np.exp(-grid**2/(2*.7**2))
        biased = target[:, None]*np.exp(logpsi)
        biased /= biased.sum(axis=0)
        counts = biased.sum(axis=1)*10000
        initial = np.zeros(2)
        fit, diagnostic = solve(logpsi, counts, initial)
        self.assertLess(diagnostic["max_score"], 1e-10)
        saved = counts.copy()
        r, inverse, _ = inverse_hessian(logpsi, counts, fit)
        np.testing.assert_array_equal(saved, counts)
        np.testing.assert_allclose(responsibilities(logpsi, fit+3), r)
        direction = np.sin(grid)
        direction -= counts @ direction/counts.sum()
        delta = counts*direction
        predicted = -inverse @ (delta @ r/counts.sum())
        epsilon = 1e-5
        changed, _ = solve(logpsi, counts+epsilon*delta, fit)
        np.testing.assert_allclose((changed-fit)/epsilon, predicted, rtol=1e-4, atol=1e-6)
        weight = np.exp(-logsumexp(logpsi+fit, axis=1))
        total = counts @ weight
        mean = (counts*weight) @ grid / total
        q = ((counts*weight*(grid-mean))[:,None]*r).sum(axis=0)/total
        direct = (delta*weight) @ (grid-mean)/total
        predicted_mean = direct+(delta @ r/counts.sum()) @ inverse @ q
        new_weight = np.exp(-logsumexp(logpsi+changed, axis=1))
        new_mass = (counts+epsilon*delta)*new_weight
        new_mean = new_mass @ grid/new_mass.sum()
        self.assertAlmostEqual((new_mean-mean)/epsilon, predicted_mean, places=5)

    def test_quantile_response_and_batch_variance(self):
        p = np.array([.25, .75])
        influence = np.array([[.01, -.01], [-.01, .01], [.02, -.02], [-.02, .02]])
        value, _, cif, qif = quantile_influence(influence, np.array([0., 1., 2.]), p, .5)
        epsilon = 1e-5
        changed = quantile(p+epsilon*influence[0], np.array([0., 1., 2.]), .5)[0]
        self.assertAlmostEqual((changed-value)/epsilon, qif[0], places=7)
        self.assertGreater(float(variance(cif, windows=2)), 0)
        np.testing.assert_array_equal(aggregate(np.arange(8), 2), [1, 5, 9, 13])
        self.assertAlmostEqual(float(variance(np.array([1., -1.]), windows=1)), 4.)


if __name__ == "__main__":
    unittest.main()
