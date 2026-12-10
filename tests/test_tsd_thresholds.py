#!/usr/bin/env python
"""Unit tests for the TSD depth-ratio fallback thresholds in scripts/allele_count_ins.py (python -m unittest discover -s tests)."""
import os, sys, unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import allele_count_ins as A  # noqa: E402


class FallbackThresholds(unittest.TestCase):
    def test_outlier_low_sits_below_the_heterozygous_peak(self):
        # one peak at 1.372 and no valley, as in a genome whose two modes the density merged
        threshold, mono, bi, low = A.tsd_fallback_thresholds(1.372, 0.25)
        self.assertAlmostEqual(low, 1.093, places=3)  # was 1.343, above most heterozygous ratios
        self.assertLess(low, mono)
        self.assertLess(mono, threshold)
        self.assertLess(threshold, bi)

    def test_matches_the_fitted_case_formula(self):
        # the fitted case: 1 + (mono_peak - 1) * coeff
        self.assertAlmostEqual(A.tsd_fallback_thresholds(1.35, 0.25)[3], 1 + 0.35 * 0.25)

    def test_other_thresholds_unchanged(self):
        threshold, mono, bi, _ = A.tsd_fallback_thresholds(1.372, 0.25)
        self.assertAlmostEqual(threshold, (1.372 - 1) * 1.5 + 1)
        self.assertAlmostEqual(mono, (1.372 - 1) * 1.333 + 1)
        self.assertAlmostEqual(bi, (1.372 - 1) * 1.666 + 1)


if __name__ == '__main__':
    unittest.main()
