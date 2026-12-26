#!/usr/bin/env python3

"""
Modular statistical comparison framework for RCS system test.

This module provides a comprehensive suite of two-sample statistical tests
for comparing ensemble climate model simulations to determine if they are
statistically equivalent.

Test Categories:
----------------
1. DISTRIBUTION TESTS: Compare entire probability distributions
   - Kolmogorov-Smirnov (ks): General-purpose, moderate sensitivity
   - Anderson-Darling (ad): High sensitivity, emphasizes tails
   - Cramer-von Mises (cvm): Moderate-high sensitivity
   - Epps-Singleton (epps): Detects location and scale differences
   - Energy Distance (energy): Powerful for any type of difference

2. LOCATION TESTS: Compare central tendencies (mean/median)
   - Mann-Whitney U (mw): Non-parametric, compares medians
   - Welch's t-test (ttest): Parametric, compares means
   - Brunner-Munzel (brunner): Robust alternative to t-test

3. SCALE TESTS: Compare variability/spread
   - Levene (levene): Tests equality of variances
   - Ansari-Bradley (ansari): Non-parametric scale test
   - Mood (mood): Non-parametric dispersion test

Usage:
------
From command line:
    python rcs_stats.py /run/dir /base/dir --design monthly --test_type ks

From Python code:
    from rcs_stats import run_stats_comparison
    comments, status = run_stats_comparison(
        run_dir, base_dir,
        analysis_type='allmean',
        test_type='ks'
    )

Choosing a Test:
----------------
- For general comparison: Use 'ks' (Kolmogorov-Smirnov) - balanced sensitivity
- For detecting subtle differences: Use 'ad' (Anderson-Darling) - very sensitive
- For comparing means only: Use 'ttest' or 'mw'
- For comparing variability: Use 'levene' or 'ansari'
- When unsure about distribution: Use 'mw' or 'energy' (non-parametric)

References:
-----------
All tests implemented using scipy.stats:
https://docs.scipy.org/doc/scipy/reference/stats.html
"""

import os
import glob
import json
import re
import sys
import logging
import warnings
from abc import ABC, abstractmethod

sys.path.append(os.path.join(os.path.dirname(__file__), "../../scripts"))

try:
    from utils import _ensure_pylib_impl

    _ensure_pylib_impl("xarray")
    _ensure_pylib_impl("dask")
    _ensure_pylib_impl("scipy")
    _ensure_pylib_impl("statsmodels", min_version="0.14.0")

    import numpy as np
    import xarray as xr
    from scipy import stats
except ImportError as e:
    raise ImportError(f"Could not ensure Python packages: {e}") from e

logger = logging.getLogger(__name__)

# Samples whose combined spread is within this fraction of their largest magnitude are treated as
# identical to within roundoff and not tested. Fields with no member spread (e.g. a constant
# global mean) would otherwise fail K-S on roundoff alone. 1e-6 is about 8x single-precision
# epsilon (1.2e-7), and it is relative, so small fields such as tracers near 1e-10 are still
# tested.
ROUNDOFF_RTOL = 1e-6
ROUNDOFF_REASON = "Samples identical to within roundoff"


# ==========================================================
# Abstract Base Test
# ==========================================================

# pylint: disable=too-few-public-methods
class StatisticalTest(ABC):
    """Base class for statistical comparison tests."""

    def __init__(self, alpha=0.01, magnitude_threshold=None):
        self.alpha = alpha
        self.magnitude_threshold = magnitude_threshold

    @abstractmethod
    def _compute_test_statistic(self, a, b):
        """Return (statistic, pvalue)."""

    def compare(self, a, b):
        """Run the test with preprocessing and standardized output."""
        a_orig, b_orig = a, b
        a, b = self._clean_data(a, b)

        # Compute descriptive statistics
        desc_stats = self._compute_descriptive_stats(a, b, a_orig, b_orig)

        if len(a) < 2 or len(b) < 2:
            return {
                "statistic": np.nan,
                "pvalue": 1.0,
                "hypothesis": "PASS",
                **desc_stats,
                "reason": "Insufficient samples",
            }

        # Exactly equal samples, or samples that differ only by roundoff (see ROUNDOFF_RTOL),
        # skip the test. The tolerance is relative, unlike allclose's absolute 1e-8, so small
        # fields are still tested.
        both = np.concatenate([a, b])
        reason = None
        if np.array_equal(a, b):
            reason = "Samples identical"
        elif np.ptp(both) <= ROUNDOFF_RTOL * np.abs(both).max():
            reason = ROUNDOFF_REASON
        if reason is not None:
            return {
                "statistic": 0.0,
                "pvalue": 1.0,
                "hypothesis": "PASS",
                **desc_stats,
                "reason": reason,
            }

        stat, pval = self._compute_test_statistic(a, b)
        reject = pval < self.alpha

        # Check magnitude threshold
        magnitude_check = None
        if self.magnitude_threshold is not None:
            rel_diff = self._relative_diff(a, b)
            magnitude_check = {
                "relative_difference": float(rel_diff),
                "magnitude_threshold": self.magnitude_threshold,
                "exceeds_threshold": rel_diff > self.magnitude_threshold,
            }
            reject = reject and (rel_diff > self.magnitude_threshold)

        result = {
            "statistic": float(stat),
            "pvalue": float(pval),
            "hypothesis": "FAIL" if reject else "PASS",
            **desc_stats,
        }

        if magnitude_check:
            result["magnitude_check"] = magnitude_check

        # Add interpretive reason
        if reject:
            result["reason"] = self._explain_failure(pval, desc_stats)
        else:
            result["reason"] = self._explain_pass(pval, desc_stats)

        return result

    @staticmethod
    def _clean_data(a, b):
        """Remove NaNs and flatten arrays."""
        a = np.asarray(a).ravel()
        b = np.asarray(b).ravel()
        return a[~np.isnan(a)], b[~np.isnan(b)]

    @staticmethod
    def _relative_diff(a, b):
        """Compute relative mean difference."""
        mean1, mean2 = np.nanmean(a), np.nanmean(b)
        denom = (abs(mean1) + abs(mean2)) / 2.0 + 1e-20
        return abs(mean1 - mean2) / denom

    @staticmethod
    def _compute_descriptive_stats(a, b, a_orig, b_orig):
        """Compute comprehensive descriptive statistics for both samples."""
        return {
            "sample1": {
                "n": len(a),
                "n_original": len(np.asarray(a_orig).ravel()),
                "n_nan": len(np.asarray(a_orig).ravel()) - len(a),
                "mean": float(np.mean(a)) if len(a) > 0 else np.nan,
                "median": float(np.median(a)) if len(a) > 0 else np.nan,
                "std": float(np.std(a, ddof=1)) if len(a) > 1 else np.nan,
                "min": float(np.min(a)) if len(a) > 0 else np.nan,
                "max": float(np.max(a)) if len(a) > 0 else np.nan,
                "q25": float(np.percentile(a, 25)) if len(a) > 0 else np.nan,
                "q75": float(np.percentile(a, 75)) if len(a) > 0 else np.nan,
            },
            "sample2": {
                "n": len(b),
                "n_original": len(np.asarray(b_orig).ravel()),
                "n_nan": len(np.asarray(b_orig).ravel()) - len(b),
                "mean": float(np.mean(b)) if len(b) > 0 else np.nan,
                "median": float(np.median(b)) if len(b) > 0 else np.nan,
                "std": float(np.std(b, ddof=1)) if len(b) > 1 else np.nan,
                "min": float(np.min(b)) if len(b) > 0 else np.nan,
                "max": float(np.max(b)) if len(b) > 0 else np.nan,
                "q25": float(np.percentile(b, 25)) if len(b) > 0 else np.nan,
                "q75": float(np.percentile(b, 75)) if len(b) > 0 else np.nan,
            },
            "difference": {
                "mean_diff": (
                    float(np.mean(a) - np.mean(b))
                    if len(a) > 0 and len(b) > 0
                    else np.nan
                ),
                "mean_diff_pct": (
                    float(100 * (np.mean(a) - np.mean(b)) /
                          (abs(np.mean(b)) + 1e-20))
                    if len(a) > 0 and len(b) > 0
                    else np.nan
                ),
                "median_diff": (
                    float(np.median(a) - np.median(b))
                    if len(a) > 0 and len(b) > 0
                    else np.nan
                ),
                "std_ratio": (
                    float(np.std(a, ddof=1) / (np.std(b, ddof=1) + 1e-20))
                    if len(a) > 1 and len(b) > 1
                    else np.nan
                ),
            },
        }

    def _explain_failure(self, pval, desc_stats):
        """Generate human-readable explanation for test failure."""
        diff = desc_stats["difference"]

        parts = [f"p={pval:.4e} < alpha={self.alpha}"]

        # Add context about differences
        if not np.isnan(diff["mean_diff"]):
            parts.append(
                f"mean difference: {diff['mean_diff']:.4e} "
                f"({diff['mean_diff_pct']:.2f}%)"
            )

        if not np.isnan(diff["std_ratio"]) and abs(diff["std_ratio"] - 1) > 0.1:
            parts.append(f"std ratio: {diff['std_ratio']:.3f}")

        return "; ".join(parts)

    def _explain_pass(self, pval, desc_stats):
        """Generate human-readable explanation for test pass."""
        diff = desc_stats["difference"]

        parts = [f"p={pval:.4e} >= alpha={self.alpha}"]

        if not np.isnan(diff["mean_diff_pct"]):
            parts.append(f"mean diff: {diff['mean_diff_pct']:.2f}%")

        return "; ".join(parts)


# ==========================================================
# Concrete Implementations
# ==========================================================

# Distribution-Based Tests (compare entire distributions)
# --------------------------------------------------------


class KSTest(StatisticalTest):
    """
    Kolmogorov-Smirnov two-sample test.
    Tests if two samples come from the same distribution.
    - Sensitivity: Moderate
    - Best for: Detecting overall distribution differences
    - Assumption: Continuous distributions
    """

    def _compute_test_statistic(self, a, b):
        # Suppress expected warning about switching to asymptotic method
        # This is normal for large samples and doesn't affect validity
        with warnings.catch_warnings():
            warnings.filterwarnings(
                'ignore',
                'ks_2samp: Exact calculation unsuccessful'
            )
            return stats.ks_2samp(a, b)


class AndersonDarlingTest(StatisticalTest):
    """
    Anderson-Darling k-sample test.
    More sensitive than K-S, especially to differences in tails.
    - Sensitivity: High (especially in distribution tails)
    - Best for: Detecting subtle distributional differences
    - Assumption: Continuous distributions
    - Note: Returns approximate p-values in range [0.001, 0.25]
    """

    def _compute_test_statistic(self, a, b):
        if np.unique(a).size < 2 or np.unique(b).size < 2:
            return np.nan, 1.0

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res = stats.anderson_ksamp([a, b])

        # anderson_ksamp returns significance_level as a percentage (0.1 to 25)
        # Convert to p-value (0.001 to 0.25). Values outside this range are
        # capped by scipy, so we respect those bounds.
        pvalue = res.significance_level / 100.0

        # Note: AD test is inherently more sensitive than KS.
        # Consider using a stricter alpha (e.g., 0.0001) for AD tests.
        return float(res.statistic), float(pvalue)


class CramerVonMisesTest(StatisticalTest):
    """
    Cramér-von Mises two-sample test.
    Similar to K-S but gives more weight to tail differences.
    - Sensitivity: Moderate to High
    - Best for: Overall distribution comparison with tail sensitivity
    - Assumption: Continuous distributions
    """

    def _compute_test_statistic(self, a, b):
        res = stats.cramervonmises_2samp(a, b)
        return res.statistic, res.pvalue


class EppsSingletonTest(StatisticalTest):
    """
    Epps-Singleton two-sample test.
    Tests for differences in both location and scale.
    - Sensitivity: Moderate
    - Best for: Detecting differences in mean AND variance
    - Assumption: Works well for non-normal distributions
    """

    def _compute_test_statistic(self, a, b):
        res = stats.epps_singleton_2samp(a, b)
        return res.statistic, res.pvalue


# Location Tests (compare medians/means)
# ----------------------------------------


class MannWhitneyUTest(StatisticalTest):
    """
    Mann-Whitney U test (Wilcoxon rank-sum test).
    Non-parametric test for difference in central tendency.
    - Sensitivity: Moderate
    - Best for: Comparing medians of non-normal distributions
    - Assumption: None (distribution-free)
    """

    def _compute_test_statistic(self, a, b):
        res = stats.mannwhitneyu(a, b, alternative="two-sided")
        return res.statistic, res.pvalue


class TTest(StatisticalTest):
    """
    Welch's t-test (unequal variance t-test).
    Parametric test for difference in means.
    - Sensitivity: Moderate to High (for mean differences)
    - Best for: Comparing means of approximately normal distributions
    - Assumption: Approximately normal distributions (robust to violations)
    """

    def _compute_test_statistic(self, a, b):
        res = stats.ttest_ind(a, b, equal_var=False)
        return res.statistic, res.pvalue


# Scale/Variance Tests
# ----------------------


class LeveneTest(StatisticalTest):
    """
    Levene's test for equality of variances.
    Tests if two samples have equal variances.
    - Sensitivity: Moderate
    - Best for: Detecting differences in variability/spread
    - Assumption: Robust to non-normality
    """

    def _compute_test_statistic(self, a, b):
        stat, pval = stats.levene(a, b)
        return stat, pval


class AnsariBradleyTest(StatisticalTest):
    """
    Ansari-Bradley test for equal scale parameters.
    Non-parametric test for differences in spread.
    - Sensitivity: Moderate
    - Best for: Comparing variability when distributions have similar medians
    - Assumption: Samples differ primarily in scale, not location
    """

    def _compute_test_statistic(self, a, b):
        res = stats.ansari(a, b)
        return res.statistic, res.pvalue


class MoodTest(StatisticalTest):
    """
    Mood's test for equal scale parameters.
    Non-parametric alternative to variance comparison.
    - Sensitivity: Moderate
    - Best for: Comparing spread/dispersion
    - Assumption: None (distribution-free)
    """

    def _compute_test_statistic(self, a, b):
        res = stats.mood(a, b)
        return res.statistic, res.pvalue


# Energy-Based Test
# ------------------


class EnergyDistanceTest(StatisticalTest):
    """
    Energy distance test (statistical energy).
    Powerful test based on energy statistics.
    - Sensitivity: High
    - Best for: Detecting any type of distributional difference
    - Assumption: None (works for any distribution)
    - Note: Computationally intensive for large samples
    """

    def _compute_test_statistic(self, a, b):
        res = stats.energy_distance(a, b)
        # energy_distance returns only the statistic, need permutation
        # for p-value. Use bootstrap approximation.
        n_permutations = 1000
        observed = res

        # Combine samples for permutation test
        combined = np.concatenate([a, b])
        n_a = len(a)

        # Permutation test
        count = 0
        for _ in range(n_permutations):
            perm_combined = np.random.permutation(combined)
            perm_a = perm_combined[:n_a]
            perm_b = perm_combined[n_a:]
            perm_stat = stats.energy_distance(perm_a, perm_b)
            if perm_stat >= observed:
                count += 1

        pvalue = (count + 1) / (n_permutations + 1)
        return observed, pvalue


# Quantile-Based Test
# ---------------------


class BrunnerMunzelTest(StatisticalTest):
    """
    Brunner-Munzel test (generalized Wilcoxon test).
    Non-parametric test for stochastic equality.
    - Sensitivity: Moderate to High
    - Best for: Robust alternative to t-test for ordinal data
    - Assumption: None (distribution-free)
    """

    def _compute_test_statistic(self, a, b):
        res = stats.brunnermunzel(a, b)
        return res.statistic, res.pvalue


# ==========================================================
# Test Factory
# ==========================================================


# pylint: disable=too-many-return-statements
def get_test(test_type: str, alpha=0.01, magnitude_threshold=None):
    """
    Factory function for selecting statistical test type.

    Available tests organized by category:

    DISTRIBUTION TESTS (compare entire distributions):
    - 'ks': Kolmogorov-Smirnov (recommended default, moderate sensitivity)
    - 'ad': Anderson-Darling (high sensitivity, especially in tails)
    - 'cvm': Cramér-von Mises (moderate-high sensitivity)
    - 'epps': Epps-Singleton (detects location and scale differences)
    - 'energy': Energy distance (high sensitivity, any difference type)

    LOCATION TESTS (compare means/medians):
    - 'mw': Mann-Whitney U (non-parametric, compares medians)
    - 'ttest': Welch's t-test (parametric, compares means)
    - 'brunner': Brunner-Munzel (robust alternative to t-test)

    SCALE TESTS (compare variances/spread):
    - 'levene': Levene's test (variance equality)
    - 'ansari': Ansari-Bradley (non-parametric scale test)
    - 'mood': Mood's test (non-parametric dispersion test)

    Recommended alpha values:
    - Most tests: 0.01 (default)
    - Anderson-Darling: 0.001 (auto-adjusted due to high sensitivity)
    - Energy distance: 0.01 (already uses permutation testing)
    """
    test_type = test_type.lower()

    # Distribution tests
    if test_type in ("ks", "kolmogorov-smirnov"):
        return KSTest(alpha, magnitude_threshold)
    if test_type in ("ad", "anderson-darling"):
        ad_alpha = alpha if alpha != 0.01 else 0.001
        return AndersonDarlingTest(ad_alpha, magnitude_threshold)
    if test_type in ("cvm", "cm", "cramer-von-mises", "cramer"):
        return CramerVonMisesTest(alpha, magnitude_threshold)
    if test_type in ("epps", "epps-singleton"):
        return EppsSingletonTest(alpha, magnitude_threshold)
    if test_type in ("energy", "energy-distance"):
        return EnergyDistanceTest(alpha, magnitude_threshold)

    # Location tests
    if test_type in ("mw", "mannwhitney", "mann-whitney"):
        return MannWhitneyUTest(alpha, magnitude_threshold)
    if test_type in ("ttest", "t-test", "welch"):
        return TTest(alpha, magnitude_threshold)
    if test_type in ("brunner", "brunnermunzel", "brunner-munzel"):
        return BrunnerMunzelTest(alpha, magnitude_threshold)

    # Scale tests
    if test_type in ("levene",):
        return LeveneTest(alpha, magnitude_threshold)
    if test_type in ("ansari", "ansari-bradley"):
        return AnsariBradleyTest(alpha, magnitude_threshold)
    if test_type in ("mood",):
        return MoodTest(alpha, magnitude_threshold)

    # Error message with helpful suggestions
    raise ValueError(
        f"Unknown test type: '{test_type}'\n"
        f"Available tests:\n"
        f"  Distribution: ks, ad, cvm, epps, energy\n"
        f"  Location: mw, ttest, brunner\n"
        f"  Scale: levene, ansari, mood\n"
        f"Run with --help for detailed descriptions."
    )


# ==========================================================
# Multiple Testing Correction
# ==========================================================


# pylint: disable=too-many-branches
def apply_multiple_testing_correction(results, alpha, method="bonferroni"):
    """
    Apply multiple testing correction to p-values.

    Args:
        results: Dictionary of {variable: test_result_dict}
        alpha: Significance level
        method: Correction method - 'bonferroni', 'fdr', or 'none'

    Returns:
        Updated results dictionary with corrected hypothesis decisions
    """
    if method == "none":
        return results

    # Extract p-values and variable names
    var_names = []
    pvalues = []
    for var, res in results.items():
        if "pvalue" in res and not np.isnan(res["pvalue"]):
            var_names.append(var)
            pvalues.append(res["pvalue"])

    if len(pvalues) == 0:
        return results

    n_tests = len(pvalues)
    pvalues = np.array(pvalues)

    if method == "bonferroni":
        # Bonferroni correction: divide alpha by number of tests
        corrected_alpha = alpha / n_tests
        reject = pvalues < corrected_alpha

        # Update results with corrected decisions
        for i, var in enumerate(var_names):
            original_result = results[var]["hypothesis"]
            results[var]["corrected_alpha"] = corrected_alpha
            results[var]["correction_method"] = "bonferroni"

            # Re-evaluate hypothesis with corrected alpha
            if reject[i]:
                results[var]["hypothesis"] = "FAIL"
                if original_result == "PASS":
                    results[var]["reason"] += " (failed after Bonferroni correction)"
            else:
                results[var]["hypothesis"] = "PASS"
                if original_result == "FAIL":
                    results[var]["reason"] += " (passed after Bonferroni correction)"

    elif method == "fdr":
        # Benjamini-Hochberg FDR correction
        # Sort p-values in ascending order
        sorted_indices = np.argsort(pvalues)
        sorted_pvalues = pvalues[sorted_indices]

        # Find largest i where p(i) <= (i/m) * alpha
        reject = np.zeros(n_tests, dtype=bool)
        for i in range(n_tests - 1, -1, -1):
            if sorted_pvalues[i] <= ((i + 1) / n_tests) * alpha:
                # Reject this and all smaller p-values
                reject[sorted_indices[: i + 1]] = True
                break

        # Update results with FDR-corrected decisions
        for i, var in enumerate(var_names):
            original_result = results[var]["hypothesis"]
            critical_value = ((np.where(sorted_indices == i)
                              [0][0] + 1) / n_tests) * alpha
            results[var]["fdr_critical_value"] = float(critical_value)
            results[var]["correction_method"] = "fdr"

            # Re-evaluate hypothesis with FDR
            if reject[i]:
                results[var]["hypothesis"] = "FAIL"
                if original_result == "PASS":
                    results[var]["reason"] += " (failed after FDR correction)"
            else:
                results[var]["hypothesis"] = "PASS"
                if original_result == "FAIL":
                    results[var]["reason"] += " (passed after FDR correction)"

    return results


# ==========================================================
# Main entry: run_stats_comparison
# ==========================================================


# pylint: disable=too-many-locals, too-many-statements
# pylint: disable=too-many-arguments, too-many-positional-arguments
def run_stats_comparison(
    run_dir,
    base_dir,
    analysis_type="allmean",
    test_type="ks",
    alpha=None,
    critical_fraction=0.001,
    correction_method="bonferroni",
    max_failed_vars=0,
    magnitude_threshold=None,
    run_file_pattern=None,
    base_file_pattern=None,
    regions=None,
):
    """
    Compare ensembles using configurable statistical tests.

    Args:
        run_dir: Directory containing run ensemble output
        base_dir: Directory containing baseline ensemble output
        analysis_type: 'allmean' (area-weighted, time means),
                      'spatiotemporal' (area-weighted means), or
                      'temporal' (per-column means)
        test_type: Statistical test identifier:
            - 'ks': Kolmogorov-Smirnov (recommended, moderate sensitivity)
            - 'mw': Mann-Whitney U (non-parametric, moderate sensitivity)
            - 'ad': Anderson-Darling (very sensitive, use with caution)
            - 'cvm': Cramér-von Mises (moderate to high sensitivity)
        alpha: Significance level (default: 0.01 for most tests, 0.001 for AD)
        critical_fraction: Fraction of variables that can fail before overall
                          test fails (default: 0.001)
        correction_method: Multiple testing correction method:
            - 'bonferroni': Conservative, controls family-wise error rate
            - 'fdr': False Discovery Rate (Benjamini-Hochberg), less conservative
            - 'none': No correction applied
        max_failed_vars: Maximum number of variables allowed to fail
                        (default: 0)
        magnitude_threshold: Minimum relative difference to consider
                            significant (default: None, all differences count)
        run_file_pattern: File pattern for run ensemble files. Use '????' as
                         placeholder for instance number
                         (default: '*.scream_????.h.AVERAGE.*.nc')
        base_file_pattern: File pattern for baseline ensemble files.
                          Use '????' as placeholder for instance number
                          (default: '*.scream_????.h.AVERAGE.*.nc')
        regions: Sequence of (name, lat_min, lat_max). With analysis_type
                 'allmean' or 'spatiotemporal', each variable is area-averaged
                 over every region and each region is tested separately, keyed
                 'var|region'. None keeps the single global mean per variable.

    Note: Anderson-Darling is significantly more sensitive than K-S and will
          detect smaller distributional differences. It uses a stricter default
          alpha (0.001 vs 0.01) to compensate.
    """
    # Configuration parameters
    ALPHA = alpha if alpha is not None else 0.01
    CRITICAL_FRACTION = critical_fraction
    CORRECTION_METHOD = correction_method.lower()
    MAX_FAILED_VARS = max_failed_vars
    MAGNITUDE_THRESHOLD = magnitude_threshold
    RUN_FILE_PATTERN = run_file_pattern
    BASE_FILE_PATTERN = base_file_pattern

    # Map test type to full name for reporting
    test_names = {
        "ks": "Kolmogorov-Smirnov",
        "ad": "Anderson-Darling",
        "cvm": "Cramer-von Mises",
        "epps": "Epps-Singleton",
        "energy": "Energy Distance",
        "mw": "Mann-Whitney U",
        "ttest": "Welch's t-test",
        "brunner": "Brunner-Munzel",
        "levene": "Levene",
        "ansari": "Ansari-Bradley",
        "mood": "Mood",
    }
    test_full_name = test_names.get(test_type.lower(), test_type.upper())

    # Map analysis type to full description
    analysis_names = {
        "allmean": "All-mean (area-weighted global, time means)",
        "spatiotemporal": "Spatiotemporal (area-weighted global)",
        "temporal": "Temporal (per-column means)",
    }
    analysis_full_name = analysis_names.get(
        analysis_type, analysis_type
    )

    # Map correction method to full description
    correction_names = {
        "bonferroni": "Bonferroni (family-wise error rate control)",
        "fdr": "FDR - Benjamini-Hochberg (false discovery rate control)",
        "none": "None (no multiple testing correction)",
    }
    correction_full_name = correction_names.get(
        CORRECTION_METHOD, CORRECTION_METHOD.upper()
    )

    comments = [
        "",
        "=" * 70,
        "TEST CONFIGURATION",
        "=" * 70,
        f"Statistical Test: {test_full_name}",
        "  (Two-sample test comparing ensemble distributions)",
        "",
        f"Analysis Type: {analysis_full_name}",
        "  (Method for aggregating spatial and temporal data)",
        "",
        f"Significance Level (Alpha): {ALPHA}",
        "  (Probability threshold for rejecting null hypothesis)",
        "",
        f"Multiple Testing Correction: {correction_full_name}",
        "  (Adjusts p-value thresholds when testing many variables)",
        "",
        f"Critical Fraction: {CRITICAL_FRACTION}",
        "  (Maximum fraction of sub-tests allowed to fail per variable)",
        "",
        f"Max Failed Variables: {MAX_FAILED_VARS}",
        "  (Maximum number of variables that can fail before test fails)",
    ]
    if MAGNITUDE_THRESHOLD is not None:
        comments.extend([
            "",
            f"Magnitude Threshold: {MAGNITUDE_THRESHOLD}",
            "  (Minimum relative difference required for practical ",
            "significance)",
        ])

    comments.extend([
        "",
        f"Run File Pattern: {RUN_FILE_PATTERN}",
        "  (Glob pattern for run ensemble files)",
        "",
        f"Baseline File Pattern: {BASE_FILE_PATTERN}",
        "  (Glob pattern for baseline ensemble files)",
    ])

    # Load ensemble datasets using configurable patterns
    run_files = glob.glob(os.path.join(run_dir, RUN_FILE_PATTERN))
    base_files = glob.glob(os.path.join(base_dir, BASE_FILE_PATTERN))

    if not run_files or not base_files:
        raise FileNotFoundError(
            f"Missing scream output in {run_dir} or {base_dir}")

    run_instances = _extract_instance_nums(run_files, RUN_FILE_PATTERN)
    base_instances = _extract_instance_nums(base_files, BASE_FILE_PATTERN)

    comments.extend([
        "",
        "=" * 70,
        "ENSEMBLE INFORMATION",
        "=" * 70,
        f"Run Ensemble Instances: {len(run_instances)}",
        "  (Number of perturbed ensemble members in current run)",
        "",
        f"Baseline Ensemble Instances: {len(base_instances)}",
        "  (Number of perturbed ensemble members in baseline)",
    ])

    ensemble_1 = {
        i: xr.open_mfdataset(
            os.path.join(run_dir, RUN_FILE_PATTERN.replace("????", i)),
            decode_times=False,
            data_vars="all",
        )
        for i in run_instances
    }
    ensemble_2 = {
        i: xr.open_mfdataset(
            os.path.join(base_dir, BASE_FILE_PATTERN.replace("????", i)),
            decode_times=False,
            data_vars="all",
        )
        for i in base_instances
    }

    sample_ds = list(ensemble_1.values())[0]
    test_vars = _get_testable_variables(sample_ds)
    # Fields the first run member lacks but another member has are still tested, so a field
    # missing from that member fails as invalid instead of being skipped
    skip_extra = {"time", "time_bnds", "lat", "lon", "ncol", "lev", "ilev", "area"}
    extra = sorted({
        v for ds in coll_from_dict(ensemble_1) + coll_from_dict(ensemble_2)
        for v in ds.data_vars
        if v not in sample_ds and v not in skip_extra and "time" in ds[v].dims
    })
    test_vars += extra

    comments.extend([
        "",
        f"Variables to Test: {len(test_vars)}",
        "  (Number of suitable variables with time and spatial dimensions)",
        "",
        "=" * 70,
    ])

    area_weights = (
        _get_area_weights(
            sample_ds) if analysis_type in ["spatiotemporal", "allmean"] else None
    )
    test_obj = get_test(test_type, alpha=ALPHA,
                        magnitude_threshold=MAGNITUDE_THRESHOLD)
    results = {}

    use_regions = bool(regions) and analysis_type in ("spatiotemporal", "allmean")
    if use_regions:
        regions = tuple(tuple(r) for r in regions)
        if "area" not in sample_ds or "lat" not in sample_ds:
            raise KeyError("Output files need 'area' and 'lat' for regional means")
        area = _strip_time(sample_ds["area"]).values
        masks = region_masks(_strip_time(sample_ds["lat"]).values, regions)
        # Regional means need a column field; this drops e.g. time_bnds(time, dim2)
        all_ds = coll_from_dict(ensemble_1) + coll_from_dict(ensemble_2)
        test_vars = [
            v for v in test_vars
            if "ncol" in next(ds[v].dims for ds in all_ds if v in ds)
        ]
        skip = region_skip_suffixes(regions)
        if skip:
            test_vars = [v for v in test_vars if not v.endswith(skip)]
        comments.extend([
            "Regions: " + ", ".join(f"{n} [{lo:g},{hi:g}]" for n, lo, hi in regions),
            f"Sub-tests: {len(test_vars)} variables x {len(regions)} regions"
            + (" (fields ending in " + ", ".join(skip) + " are left out)" if skip else ""),
            "",
        ])

    # Sub-tests that cannot be compared (too few finite values on a side, a non-finite p-value,
    # or a field missing or unreadable on one side) go to invalid and fail the test. Sub-tests
    # with no finite values on either side (e.g. a field that is all fill in one band) go to
    # empty and are left out. Neither enters the multiple-testing correction.
    invalid, empty = {}, []

    def _compare(key, a, b):
        n_a = int(np.isfinite(np.asarray(a, dtype=float)).sum())
        n_b = int(np.isfinite(np.asarray(b, dtype=float)).sum())
        if n_a == 0 and n_b == 0:
            empty.append(key)
            return
        res = test_obj.compare(a, b)
        if n_a < 2 or n_b < 2 or not np.isfinite(res["pvalue"]):
            res["hypothesis"] = "INVALID"
            res["reason"] = f"Cannot compare: {n_a} finite run values, {n_b} baseline"
            invalid[key] = res
        else:
            results[key] = res

    # Simplified test loop
    for var in test_vars:
        try:
            if use_regions:
                for reg, (a, b) in _extract_regional_data_for_var(
                    var, ensemble_1, ensemble_2, area, masks,
                    time_mean=analysis_type == "allmean",
                ).items():
                    _compare(f"{var}|{reg}", a, b)
                continue
            a, b = _extract_data_for_var(
                var, ensemble_1, ensemble_2, analysis_type, area_weights
            )
            _compare(var, a, b)
        except (ValueError, KeyError, OSError, IndexError, TypeError) as e:
            # Expected data- or IO-related errors (e.g. a field missing on one side) make the
            # variable invalid; truly unexpected exceptions propagate for visibility.
            logger.warning("Error testing %s: %s", var, e)
            invalid[var] = {"hypothesis": "INVALID", "reason": f"Error: {e}"}

    # Apply multiple testing correction if requested
    if CORRECTION_METHOD != "none":
        results = apply_multiple_testing_correction(
            results, ALPHA, method=CORRECTION_METHOD
        )

    failed = [v for v, r in results.items() if r["hypothesis"] == "FAIL"]
    passed = [v for v, r in results.items() if r["hypothesis"] == "PASS"]

    # Build detailed comments with statistics
    comments.append("\n" + "=" * 70)
    comments.append("TEST RESULTS SUMMARY")
    comments.append("=" * 70)
    n_results = max(len(results), 1)
    comments.append(
        f"Variables Passed: {len(passed)} "
        f"({100.0 * len(passed) / n_results:.1f}%)"
    )
    comments.append(
        "  (Variables where null hypothesis was NOT rejected)"
    )
    comments.append("")
    comments.append(
        f"Variables Failed: {len(failed)} "
        f"({100.0 * len(failed) / n_results:.1f}%)"
    )
    comments.append(
        "  (Variables where distributions are statistically different)"
    )

    # Show details for failed variables
    if failed:
        comments.append("\n" + "=" * 70)
        comments.append("FAILED VARIABLES (detailed)")
        comments.append("=" * 70)
        for var in failed[:10]:  # Limit to first 10
            r = results[var]
            comments.append(f"\n{var}:")
            comments.append(f"  Result: {r.get('reason', 'Failed')}")

            # Show sample statistics
            s1 = r.get("sample1", {})
            s2 = r.get("sample2", {})
            diff = r.get("difference", {})

            if s1 and s2:
                comments.append(
                    f"  Sample 1 (run):      "
                    f"n={s1.get('n', 0):6d}, "
                    f"mean={s1.get('mean', np.nan):12.6e}, "
                    f"std={s1.get('std', np.nan):12.6e}"
                )
                comments.append(
                    f"  Sample 2 (baseline): "
                    f"n={s2.get('n', 0):6d}, "
                    f"mean={s2.get('mean', np.nan):12.6e}, "
                    f"std={s2.get('std', np.nan):12.6e}"
                )

            if diff:
                comments.append(
                    f"  Difference: "
                    f"Δmean={diff.get('mean_diff', np.nan):12.6e} "
                    f"({diff.get('mean_diff_pct', np.nan):+.2f}%), "
                    f"std_ratio={diff.get('std_ratio', np.nan):.3f}"
                )

        if len(failed) > 10:
            comments.append(
                f"\n  ... and {len(failed) - 10} more failed variables")

    # Show sample of passed variables
    if passed and len(passed) <= 10:
        comments.append("\n" + "=" * 70)
        comments.append("PASSED VARIABLES (sample)")
        comments.append("=" * 70)
        for var in passed[:5]:
            r = results[var]
            diff = r.get("difference", {})
            comments.append(
                f"  {var}: {r.get('reason', 'Passed')} | "
                f"Δmean={diff.get('mean_diff_pct', np.nan):+.2f}%"
            )

    if invalid:
        comments.append("\n" + "=" * 70)
        comments.append(f"INVALID SUB-TESTS: {len(invalid)} (cannot compare, test fails)")
        comments.append("=" * 70)
        for key in list(invalid)[:25]:
            comments.append(f"  {key}: {invalid[key]['reason']}")
        if len(invalid) > 25:
            comments.append(f"  ... and {len(invalid) - 25} more")
    roundoff = [k for k, r in results.items() if r.get("reason", "").startswith(ROUNDOFF_REASON)]
    if roundoff:
        comments.append(f"\nNOTE: sub-tests not tested because the samples are identical to "
                        f"within roundoff (relative spread <= {ROUNDOFF_RTOL:g}): "
                        f"{len(roundoff)}")
        comments += [f"  {k}" for k in roundoff]
    if empty:
        comments.append(f"\nSub-tests with no finite values on either side (left out): "
                        f"{len(empty)}")
    if not results and not invalid:
        comments.append("\nERROR: no sub-tests were run")

    test_status = (
        "PASS" if results and not invalid and len(failed) <= MAX_FAILED_VARS else "FAIL"
    )

    output_file = os.path.join(run_dir, f"{test_type}_test_results.json")
    with open(output_file, "w", encoding="utf-8") as f:
        output_data = {
            "test_type": test_type,
            "analysis_type": analysis_type,
            "configuration": {
                "alpha": ALPHA,
                "correction_method": CORRECTION_METHOD,
                "critical_fraction": CRITICAL_FRACTION,
                "max_failed_vars": MAX_FAILED_VARS,
            },
            "summary": {
                "passed": len(passed),
                "failed": len(failed),
                "total": len(results),
                "invalid": len(invalid),
                "empty": len(empty),
                "test_status": test_status,
            },
            "failed_variables": failed,
            "passed_variables": passed,
            "details": results,
            "invalid_details": invalid,
            "empty_subtests": empty,
        }
        if MAGNITUDE_THRESHOLD is not None:
            output_data["configuration"]["magnitude_threshold"] = MAGNITUDE_THRESHOLD
        json.dump(output_data, f, indent=2)
    comments.append(f"\nDetailed results saved to: {output_file}")

    return "\n".join(comments), test_status


# ==========================================================
# Shared helper functions (simplified versions)
# ==========================================================


def _extract_instance_nums(files, pattern):
    """
    Extract instance numbers from filenames based on a pattern.

    Args:
        files: List of file paths
        pattern: File pattern with '????' as placeholder for instance number

    Returns:
        Sorted list of unique instance numbers as 4-digit strings
    """
    instance_nums = []

    # Find the position of '????' in the pattern
    if "????" not in pattern:
        # If no placeholder, try legacy method
        for f in files:
            parts = os.path.basename(f).split(".scream_")
            if len(parts) > 1:
                inst = parts[1].split(".")[0]
                if inst.isdigit() and len(inst) == 4:
                    instance_nums.append(inst)
        return sorted(set(instance_nums))

    # Split pattern to get parts before and after the placeholder
    parts = pattern.split("????")
    if len(parts) != 2:
        raise ValueError(
            f"Pattern must contain exactly one '????' placeholder: {pattern}"
        )

    prefix, suffix = parts

    for f in files:
        basename = os.path.basename(f)

        # Remove the prefix
        if prefix.startswith("*"):
            # Handle wildcard prefix
            prefix_pattern = prefix.lstrip("*")
            if prefix_pattern and prefix_pattern not in basename:
                continue
            # Find where the fixed part of prefix starts
            if prefix_pattern:
                idx = basename.find(prefix_pattern)
                if idx == -1:
                    continue
                start_pos = idx + len(prefix_pattern)
            else:
                start_pos = 0
        else:
            if not basename.startswith(prefix):
                continue
            start_pos = len(prefix)

        # Extract potential instance number
        remaining = basename[start_pos:]

        # Remove the suffix
        if suffix.startswith("."):
            # Find the suffix part
            suffix_parts = suffix.split("*")
            # Get the fixed part after the instance number
            fixed_suffix = suffix_parts[0] if suffix_parts else suffix

            if fixed_suffix and fixed_suffix in remaining:
                end_pos = remaining.find(fixed_suffix)
                inst = remaining[:end_pos]
            else:
                # Try to extract first 4 digits
                inst = remaining[:4] if len(remaining) >= 4 else remaining
        else:
            inst = remaining[:4] if len(remaining) >= 4 else remaining

        # Validate instance number
        if inst.isdigit() and len(inst) == 4:
            instance_nums.append(inst)

    return sorted(set(instance_nums))


def _extract_data_for_var(var, ensemble_1, ensemble_2, analysis_type, area_weights):
    """Extract comparable arrays for given variable and analysis type."""
    data1, data2 = [], []

    for ens, coll in ((ensemble_1, data1), (ensemble_2, data2)):
        for ds in coll_from_dict(ens):
            if var not in ds:
                # A member that stopped writing the field would otherwise shrink the sample
                raise ValueError(f"{var} is missing from a member")
            v = _prepare_variable_data(ds[var])

            if analysis_type in ["spatiotemporal", "allmean"]:
                if area_weights is not None and "ncol" in v.dims:
                    arr = (v * area_weights).sum(dim="ncol", skipna=True)
                else:
                    spatial_dims = [d for d in v.dims if d != "time"]
                    arr = v.mean(dim=spatial_dims, skipna=True)

                if analysis_type == "allmean" and "time" in v.dims:
                    arr = arr.mean(dim="time").values
                else:
                    arr = arr.values

            else:  # temporal
                # Compute temporal mean along time axis (axis=0)
                with warnings.catch_warnings():
                    warnings.filterwarnings('ignore', 'Mean of empty slice')
                    arr = np.nanmean(v.values, axis=0)

                # Remove any remaining dimensions and flatten
                arr = arr.ravel()

                # Filter out NaN values for this instance
                arr = arr[~np.isnan(arr)]

            coll.append(arr)

    # For temporal analysis, we don't concatenate because arrays may have
    # different lengths due to masking. Instead, we need to ensure we're
    # comparing the same spatial locations.
    if analysis_type == "temporal":
        # Check if all arrays have the same length
        lengths1 = [len(a) for a in data1]
        lengths2 = [len(a) for a in data2]

        if len(set(lengths1)) > 1 or len(set(lengths2)) > 1:
            # Variable length arrays - likely due to different masking
            # Use the intersection of valid points
            min1 = min(lengths1)
            min2 = min(lengths2)
            min_len = min(min1, min2)
            logger.debug(
                "Variable %s has inconsistent spatial dimensions. "
                "Ensemble 1 lengths: %s, Ensemble 2 lengths: %s. "
                "Truncating to %d points.",
                var, lengths1, lengths2, min_len
            )
            data1 = [a[:min_len] for a in data1]
            data2 = [a[:min_len] for a in data2]

    # Check if we have any data after processing
    if not data1 or not data2:
        raise ValueError(f"No valid data for variable {var}")

    # If the shape of the arrays contained within data1, data2 is 0, then
    # they're point data, so just reutrn an array, otherwise the arrays have
    # shape and they can be concatenated together
    if not data1[0].shape:
        return np.array(data1), np.array(data2)
    else:
        return np.concatenate(data1), np.concatenate(data2)


def _extract_regional_data_for_var(var, ensemble_1, ensemble_2, area, masks, time_mean=False):
    """
    Return {region: (run_values, base_values)} of area-weighted regional means.

    Each member contributes one value per time snapshot, or with time_mean (the 'allmean'
    analysis) one value that averages its snapshots. Columns where the field is NaN drop out of
    both the numerator and the denominator of the weighted mean.
    """
    out = {name: ([], []) for name in masks}
    for side, ens in enumerate((ensemble_1, ensemble_2)):
        for ds in coll_from_dict(ens):
            if var not in ds:
                # A member that stopped writing the field would otherwise shrink the sample
                raise ValueError(f"{var} is missing from a member")
            vals = np.atleast_2d(np.asarray(_prepare_variable_data(ds[var]).values, dtype=float))
            finite = np.isfinite(vals)
            filled = np.where(finite, vals, 0.0)
            for name, mask in masks.items():
                w = finite * (area * mask)[None, :]
                den = w.sum(axis=1)
                with np.errstate(invalid="ignore", divide="ignore"):
                    mean = np.where(den > 0, (filled * w).sum(axis=1) / den, np.nan)
                if time_mean:
                    with warnings.catch_warnings():
                        warnings.filterwarnings("ignore", "Mean of empty slice")
                        mean = np.atleast_1d(np.nanmean(mean))
                out[name][side].append(mean)
    result = {}
    for name, (run_list, base_list) in out.items():
        if not run_list or not base_list:
            raise ValueError(f"No valid data for variable {var}")
        result[name] = (np.concatenate(run_list), np.concatenate(base_list))
    return result


def coll_from_dict(d):
    """Helper for dataset iteration."""
    return [ds for _, ds in sorted(d.items())]


def _get_testable_variables(dataset):
    skip_vars = {"time", "lat", "lon", "ncol", "lev", "ilev", "area"}
    vars_out = []
    for v in dataset.data_vars:
        if v in skip_vars or "time" not in dataset[v].dims:
            continue
        try:
            arr = dataset[v].values
            if not np.all(np.isnan(arr)) and not np.allclose(arr, arr.flat[0]):
                vars_out.append(v)
        except (ValueError, TypeError):
            continue
    return vars_out


def _get_area_weights(dataset):
    if "area" in dataset:
        area = dataset["area"].values
        return area / np.nansum(area)
    return None


def _prepare_variable_data(var):
    if "lev" in var.dims:
        var = var.mean(dim="lev", skipna=True)
    if "ilev" in var.dims:
        var = var.mean(dim="ilev", skipna=True)
    return var


# --------------------------------------------------------------------------------------------------
# Regions and the seasonal design
#
# Regional means: both designs can average each field over latitude bands and test each band
# separately, so a regional change that cancels in the global mean is still seen. Regions are
# never pooled into one sample.
#
# Seasonal design: the monthly design above either stacks every member-month into one sample
# ('spatiotemporal'), which mixes twelve seasonal distributions, or averages each member over
# a full year ('allmean'), which needs a 12-month run per member. The seasonal design builds
# one value per member per season instead: each member is run for a short window starting in a
# fixed month, the first averaging chunks are discarded as spin-up, and the remaining chunks
# are averaged into a single number per region. Across members those numbers are iid draws
# from one distribution, which is what K-S and the t-test assume. Every (variable, season,
# region, test) combination is one sub-test, and the PASS/FAIL decision is made on the whole
# family with one multiple-testing correction.
# --------------------------------------------------------------------------------------------------

# Default latitude bands. Each entry is (name, lat_min, lat_max). A band includes lat_min and
# excludes lat_max, except that a band ending at 90 includes the pole.
DEFAULT_REGIONS = (
    ("global", -90.0, 90.0),
    ("sh_polar", -90.0, -60.0),
    ("sh_midlat", -60.0, -30.0),
    ("tropics", -30.0, 30.0),
    ("nh_midlat", 30.0, 60.0),
    ("nh_polar", 60.0, 90.0),
)

DEFAULT_FAMILY_TESTS = ("ks", "ttest")

# Fields left out when latitude bands are tested. 1000 hPa is below ground over much of the globe,
# so a member's band mean can be all fill values (e.g. sh_polar). Global means are unaffected.
REGION_SKIP_SUFFIXES = ("_at_1000hPa",)

CORRECTION_DESCRIPTIONS = {
    "bonferroni": "Bonferroni (family-wise error rate, valid under any dependence)",
    "fdr": "Benjamini-Hochberg FDR (equals FWER control when every null is true)",
    "by": "Benjamini-Yekutieli FDR (BH made valid under any dependence)",
    "none": "None (each sub-test at the raw alpha)",
}


# ------------------------------------------------------------------------------
# Multiple-testing correction over a flat family of p-values
# ------------------------------------------------------------------------------
def adjust_pvalues(pvalues, method="fdr"):
    """
    Return adjusted p-values for a family of tests.

    A sub-test is rejected when its adjusted p-value is <= alpha. NaN p-values are left as NaN
    and do not count toward the family size.

    Methods:
        bonferroni : p * m, capped at 1
        fdr        : Benjamini-Hochberg step-up
        by         : Benjamini-Yekutieli step-up, BH scaled by sum(1/i, i=1..m)
        none       : raw p-values
    """
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return out
    pv = p[ok]

    method = method.lower()
    if method == "none":
        adj = pv.copy()
    elif method == "bonferroni":
        adj = np.minimum(pv * m, 1.0)
    elif method in ("fdr", "bh", "by"):
        scale = np.sum(1.0 / np.arange(1, m + 1)) if method == "by" else 1.0
        order = np.argsort(pv)
        ranked = pv[order] * m * scale / np.arange(1, m + 1)
        # Step-up: running minimum from the largest p-value down
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        adj = np.empty(m)
        adj[order] = np.minimum(ranked, 1.0)
    else:
        raise ValueError(f"Unknown correction method: {method}")

    out[ok] = adj
    return out


# ------------------------------------------------------------------------------
# Region masks and area-weighted regional means
# ------------------------------------------------------------------------------
def region_masks(lat, regions=DEFAULT_REGIONS):
    """Return {region_name: bool mask over columns} for the given latitude bands."""
    lat = np.asarray(lat, dtype=float)
    masks = {}
    for name, lo, hi in regions:
        if hi >= 90.0:
            masks[name] = (lat >= lo) & (lat <= hi)
        else:
            masks[name] = (lat >= lo) & (lat < hi)
    return masks


def regional_means(values, area, masks):
    """
    Area-weighted mean of a per-column field over each region.

    Columns where the field is NaN (masked or fill values) drop out of both the numerator and
    the denominator, so a field that only exists over ocean is averaged over ocean area only.
    """
    values = np.asarray(values, dtype=float)
    area = np.asarray(area, dtype=float)
    finite = np.isfinite(values)
    out = {}
    for name, mask in masks.items():
        valid = mask & finite
        wsum = np.sum(area[valid])
        out[name] = float(np.sum(values[valid] * area[valid]) / wsum) if wsum > 0 else np.nan
    return out


# ------------------------------------------------------------------------------
# File discovery and per-member reduction
# ------------------------------------------------------------------------------
def _glob_piece_to_regex(piece):
    """Translate a glob fragment (only * and ? are special) into a regex fragment."""
    out = []
    for ch in piece:
        if ch == "*":
            out.append(".*")
        elif ch == "?":
            out.append(".")
        else:
            out.append(re.escape(ch))
    return "".join(out)


def group_files_by_member(directory, pattern):
    """
    Return {instance_string: [files]} for files in directory matching pattern.

    The pattern must hold exactly one '????' placeholder for the 4-digit instance number.
    """
    parts = pattern.split("????")
    if len(parts) != 2:
        raise ValueError(f"Pattern must contain exactly one '????' placeholder: {pattern}")
    regex = re.compile(
        "^" + _glob_piece_to_regex(parts[0]) + r"(\d{4})" + _glob_piece_to_regex(parts[1]) + "$"
    )
    groups = {}
    for path in sorted(glob.glob(os.path.join(str(directory), pattern))):
        match = regex.match(os.path.basename(path))
        if match:
            groups.setdefault(match.group(1), []).append(path)
    return groups


def _strip_time(da):
    """Drop a time dimension from a static field such as area or lat."""
    return da.isel(time=0) if "time" in da.dims else da


def region_skip_suffixes(regions):
    """REGION_SKIP_SUFFIXES when any region is narrower than the globe, otherwise ()."""
    if all(lo <= -90.0 and hi >= 90.0 for _, lo, hi in regions):
        return ()
    return REGION_SKIP_SUFFIXES


def _candidate_variables(ds, skip_suffixes=REGION_SKIP_SUFFIXES):
    """Data variables with a time dimension and a column dimension."""
    skip = {"time", "time_bnds", "lat", "lon", "ncol", "lev", "ilev", "area", "hyam", "hybm"}
    out = []
    for name in ds.data_vars:
        dims = ds[name].dims
        if name in skip or "time" not in dims or "ncol" not in dims:
            continue
        if skip_suffixes and name.endswith(skip_suffixes):
            continue
        extra = [d for d in dims if d not in ("time", "ncol", "lev", "ilev")]
        if extra:
            logger.warning("Skipping %s: unsupported extra dimensions %s", name, extra)
            continue
        out.append(name)
    return out


def reduce_member(files, n_discard, regions=DEFAULT_REGIONS, var_names=None):
    """
    Reduce one ensemble member to {var: {region: scalar}}.

    The member's snapshots are sorted by time, the first n_discard are dropped as spin-up, the
    remaining snapshots are averaged in time per column, any vertical dimension is averaged
    away, and the result is area-weighted over each region.

    Returns (reduced, n_kept, times) where n_kept is the number of snapshots that went into the
    mean and times is (units, calendar, sorted snapshot times) for the member, spin-up included.
    The units carry the time origin ("days since <case start>"), so windows that start on
    different dates are told apart even when the offsets match.
    """
    datasets = [xr.open_dataset(f, decode_times=False) for f in files]
    try:
        first = datasets[0]
        if "area" not in first or "lat" not in first:
            raise KeyError(
                "Output files need 'area' and 'lat' for regional means; "
                f"missing in {files[0]}"
            )
        area = _strip_time(first["area"]).values
        masks = region_masks(_strip_time(first["lat"]).values, regions)

        if var_names is None:
            var_names = _candidate_variables(first, region_skip_suffixes(regions))

        # Order every snapshot of this member by time and drop the spin-up snapshots
        times = np.concatenate([np.atleast_1d(ds["time"].values) for ds in datasets])
        order = np.argsort(times, kind="stable")
        keep = order[n_discard:]
        if keep.size == 0:
            raise ValueError(
                f"Only {times.size} snapshots found, cannot discard {n_discard} "
                f"(first file: {files[0]})"
            )

        reduced = {}
        for var in var_names:
            if var not in first:
                continue
            stacked = xr.concat([ds[var] for ds in datasets], dim="time").values
            da = xr.DataArray(stacked[keep], dims=first[var].dims)
            da = _prepare_variable_data(da)
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", "Mean of empty slice")
                col_mean = np.nanmean(da.values, axis=0)
            reduced[var] = regional_means(col_mean, area, masks)
        origins = {
            (ds["time"].attrs.get("units", ""), ds["time"].attrs.get("calendar", ""))
            for ds in datasets
        }
        if len(origins) > 1:
            raise ValueError(f"Mixed time units or calendars within one member: {sorted(origins)}")
        units, calendar = origins.pop()
        return reduced, int(keep.size), (units, calendar, times[order])
    finally:
        for ds in datasets:
            ds.close()


def build_samples(directory, pattern, n_discard, regions=DEFAULT_REGIONS, var_names=None):
    """
    Build {var: {region: array over members}} for one ensemble and one season.

    Returns (samples, instances, n_kept_by_member, incomplete, times_by_member), where
    times_by_member holds each member's sorted snapshot times and incomplete maps a variable
    that some members did not write to the list of those members. Present fields keep NaN for
    masked regions; a missing field is reported instead of being treated as masked.
    """
    groups = group_files_by_member(directory, pattern)
    if not groups:
        raise FileNotFoundError(f"No files matching {pattern} in {directory}")

    per_member = {}
    n_kept, times = {}, {}
    for inst, files in sorted(groups.items()):
        per_member[inst], n_kept[inst], times[inst] = reduce_member(
            files, n_discard, regions, var_names
        )

    instances = sorted(per_member)
    all_vars = sorted(set().union(*(set(r) for r in per_member.values())))
    incomplete = {
        var: [i for i in instances if var not in per_member[i]]
        for var in all_vars
        if any(var not in per_member[i] for i in instances)
    }
    samples = {}
    for var in all_vars:
        samples[var] = {}
        for name, _, _ in regions:
            samples[var][name] = np.array(
                [per_member[i].get(var, {}).get(name, np.nan) for i in instances]
            )
    return samples, instances, n_kept, incomplete, times


def check_windows(run_times, base_times, n_chunks=None):
    """
    Check that every member of both ensembles averaged over the same windows.

    run_times and base_times map a member to (units, calendar, sorted snapshot times). Every
    member on both sides must share the time units, which hold the origin, and the calendar.
    Each member must have n_chunks snapshots (when given) at an even spacing, and the same
    times as every other member. That catches a missing chunk, a baseline made with another run
    length or cadence, and a run started on another date. Returns a list of error strings,
    empty when all is well.
    """
    errors = []
    ref_side, ref_inst, ref = None, None, None
    for side, by_member in (("run", run_times), ("baseline", base_times)):
        for inst, (units, calendar, t) in sorted(by_member.items()):
            t = np.asarray(t, dtype=float)
            if n_chunks is not None and t.size != n_chunks:
                errors.append(f"{side} {inst}: {t.size} averaging snapshots, expected {n_chunks}")
                continue
            step = np.diff(t)
            if step.size and not np.allclose(step, step[0], rtol=1e-6, atol=0.0):
                errors.append(f"{side} {inst}: uneven snapshot spacing {step.tolist()}")
                continue
            if ref is None:
                ref_side, ref_inst, ref = side, inst, (units, calendar, t)
                continue
            if (units, calendar) != ref[:2]:
                errors.append(
                    f"{side} {inst}: time units/calendar '{units}'/'{calendar}' differ from "
                    f"{ref_side} {ref_inst} '{ref[0]}'/'{ref[1]}'"
                )
            elif t.shape != ref[2].shape or not np.allclose(t, ref[2], rtol=1e-9, atol=1e-6):
                errors.append(
                    f"{side} {inst}: snapshot times {t.tolist()} differ from "
                    f"{ref_side} {ref_inst} {ref[2].tolist()}"
                )
    return errors


def check_members(found, expected):
    """Return the expected member ids that are absent from found, as a sorted list."""
    if expected is None:
        return []
    return sorted(set(expected) - set(found))


# ------------------------------------------------------------------------------
# Family of sub-tests and the overall decision
# ------------------------------------------------------------------------------
def run_family_tests(run_samples, base_samples, tests=DEFAULT_FAMILY_TESTS,
                     alpha=0.01, correction="fdr"):
    """
    Run every test on every matching key and apply one correction over the whole family.

    run_samples and base_samples map a key (any hashable, normally (season, var, region)) to a
    1-D array with one value per member. Keys present on only one side are reported as missing
    and are not tested (family_decision fails on them). A key with no finite values on either
    side (e.g. a field that is all fill values in one band for every member) is left out as
    empty on both sides.

    A record is valid when both sides have at least 2 finite values and the test returned a
    finite p-value. Only valid records enter the correction and can be rejected; the family
    decision treats any invalid record as a failure to compare.

    Returns (records, missing, empty). Each record is a dict with the key, the test name, the
    raw and adjusted p-values, descriptive statistics, and booleans 'valid' and 'reject'.
    """
    records, empty = [], []
    keys = [k for k in run_samples if k in base_samples]
    missing = sorted(
        [("run_only", k) for k in run_samples if k not in base_samples]
        + [("baseline_only", k) for k in base_samples if k not in run_samples],
        key=str,
    )
    for key in keys:
        n_run = int(np.isfinite(np.asarray(run_samples[key], dtype=float)).sum())
        n_base = int(np.isfinite(np.asarray(base_samples[key], dtype=float)).sum())
        if n_run == 0 and n_base == 0:
            empty.append(key)
            continue
        for test_name in tests:
            # alpha here only sets the per-test label, which is overwritten below
            res = get_test(test_name, alpha=alpha).compare(run_samples[key], base_samples[key])
            res["key"] = key
            res["test"] = test_name
            res["n_run"], res["n_base"] = n_run, n_base
            res["valid"] = bool(n_run >= 2 and n_base >= 2 and np.isfinite(res["pvalue"]))
            records.append(res)

    # The correction runs over valid records only, invalid ones are counted by family_decision
    pvals = np.array([r["pvalue"] if r["valid"] else np.nan for r in records], dtype=float)
    padj = adjust_pvalues(pvals, correction)
    for rec, pa in zip(records, padj):
        rec["pvalue_adjusted"] = float(pa) if np.isfinite(pa) else np.nan
        rec["reject"] = bool(rec["valid"] and np.isfinite(pa) and pa <= alpha)
        if not rec["valid"]:
            rec["hypothesis"] = "INVALID"
        else:
            rec["hypothesis"] = "FAIL" if rec["reject"] else "PASS"
    return records, missing, empty


def family_decision(records, max_failed=0, n_one_sided=0):
    """
    PASS when every sub-test is valid and the number of rejected ones is <= max_failed.

    A family with no sub-tests, or with any invalid sub-test (too few finite members on a side,
    or a non-finite p-value), is a FAIL, so the test cannot pass without actually comparing.
    n_one_sided counts samples present in only one of run and baseline, plus fields missing from
    some members and mismatched averaging windows. Any is a FAIL, so missing or incompatible
    output cannot shrink or skew the family.
    """
    if not records or n_one_sided or not all(r.get("valid", True) for r in records):
        return "FAIL", sum(1 for r in records if r["reject"])
    n_fail = sum(1 for r in records if r["reject"])
    return ("PASS" if n_fail <= max_failed else "FAIL"), n_fail


# ------------------------------------------------------------------------------
# Main entry for the seasonal, regional design
# ------------------------------------------------------------------------------
# pylint: disable=too-many-locals, too-many-arguments, too-many-positional-arguments
def run_seasonal_comparison(
    run_dir,
    base_dir,
    season_tags,
    file_pattern="*.scream_{tag}_????.h.AVERAGE.*.nc",
    n_discard=1,
    regions=DEFAULT_REGIONS,
    tests=DEFAULT_FAMILY_TESTS,
    alpha=0.01,
    correction="fdr",
    max_failed=0,
    n_chunks=None,
    expected_members=None,
):
    """
    Compare two ensembles using one iid sample per season and region.

    Args:
        run_dir, base_dir: directories holding the run and baseline output
        season_tags: tags that identify each seasonal ensemble, e.g. ["m01", "m07"]
        file_pattern: glob with '{tag}' for the season and '????' for the instance number
        n_discard: number of averaging snapshots dropped at the start of each run
        regions: sequence of (name, lat_min, lat_max)
        tests: two-sample tests run on every (season, var, region)
        alpha: family-wide significance level
        correction: 'fdr' (default), 'bonferroni', 'by' or 'none'
        max_failed: number of rejected sub-tests tolerated before the test fails
        n_chunks: averaging snapshots each member must have, spin-up included (None skips the
            count check; times must still match across members and sides)
        expected_members: {"run": ids, "baseline": {tag: ids}} with 4-digit instance strings;
            any listed member without output fails the test. Either side, or a tag on the
            baseline side, may be left out to skip that check.

    Returns (comments, status).
    """
    correction = correction.lower()
    regions = tuple(tuple(r) for r in regions)
    run_samples, base_samples, ens_info = {}, {}, {}
    incomplete, window_errors, missing_members = [], [], []

    for tag in season_tags:
        pattern = file_pattern.replace("{tag}", tag)
        r_s, r_inst, r_kept, r_inc, r_t = build_samples(run_dir, pattern, n_discard, regions)
        b_s, b_inst, b_kept, b_inc, b_t = build_samples(base_dir, pattern, n_discard, regions)
        window_errors += [f"{tag} {e}" for e in check_windows(r_t, b_t, n_chunks)]
        exp = expected_members or {}
        for side, found, ids in (
            ("run", r_inst, exp.get("run")),
            ("baseline", b_inst, (exp.get("baseline") or {}).get(tag)),
        ):
            absent = check_members(found, ids)
            if absent:
                missing_members.append(f"{side} {tag}: members {', '.join(absent)}")
        incomplete += [("run", tag, v, m) for v, m in r_inc.items()]
        incomplete += [("baseline", tag, v, m) for v, m in b_inc.items()]
        ens_info[tag] = {
            "run_members": len(r_inst),
            "base_members": len(b_inst),
            "run_snapshots_kept": sorted(set(r_kept.values())),
            "base_snapshots_kept": sorted(set(b_kept.values())),
        }
        for var, by_region in r_s.items():
            for reg, arr in by_region.items():
                run_samples[(tag, var, reg)] = arr
        for var, by_region in b_s.items():
            for reg, arr in by_region.items():
                base_samples[(tag, var, reg)] = arr

    records, missing, empty = run_family_tests(
        run_samples, base_samples, tests=tests, alpha=alpha, correction=correction
    )
    status, n_fail = family_decision(
        records, max_failed,
        len(missing) + len(incomplete) + len(window_errors) + len(missing_members),
    )
    n_vars = len({k[1] for k in run_samples if k in base_samples})

    # --------------------------------------------------------------------------
    # Report
    # --------------------------------------------------------------------------
    bar = "=" * 70
    comments = [
        "",
        bar,
        "TEST CONFIGURATION (seasonal, regional, iid design)",
        bar,
        f"Seasons (start-month tags): {', '.join(season_tags)}",
        f"Spin-up snapshots discarded per run: {n_discard}",
        "Regions: " + ", ".join(f"{n} [{lo:g},{hi:g}]" for n, lo, hi in regions),
        f"Tests per sample: {', '.join(tests)}",
        f"Family-wide alpha: {alpha}",
        f"Correction: {CORRECTION_DESCRIPTIONS.get(correction, correction)}",
        f"Max rejected sub-tests: {max_failed}",
        "",
        bar,
        "ENSEMBLES",
        bar,
    ]
    for tag, info in ens_info.items():
        comments.append(
            f"{tag}: run {info['run_members']} members, baseline {info['base_members']} "
            f"members, snapshots kept run {info['run_snapshots_kept']} "
            f"baseline {info['base_snapshots_kept']}"
        )
        if info["run_members"] < 2 or info["base_members"] < 2:
            comments.append(f"  WARNING: {tag} has fewer than 2 members on one side")

    comments += [
        "",
        f"Variables tested: {n_vars}",
        f"Sub-tests in family: {len(records)} "
        f"({n_vars} vars x {len(season_tags)} seasons x {len(regions)} regions "
        f"x {len(tests)} tests)",
    ]
    if missing:
        comments.append(f"ERROR: samples present on one side only (test fails): {len(missing)}")
        for side, key in missing[:10]:
            comments.append(f"  {side}: {key}")
        if len(missing) > 10:
            comments.append(f"  ... and {len(missing) - 10} more")
    if missing_members:
        comments.append(f"ERROR: ensemble members with no output (test fails): "
                        f"{len(missing_members)}")
        comments += [f"  {m}" for m in missing_members]
    if window_errors:
        comments.append(f"ERROR: averaging windows do not match (test fails): {len(window_errors)}")
        comments += [f"  {e}" for e in window_errors[:10]]
        if len(window_errors) > 10:
            comments.append(f"  ... and {len(window_errors) - 10} more")
    if incomplete:
        comments.append(f"ERROR: fields missing from some members (test fails): {len(incomplete)}")
        for side, tag, var, members in incomplete[:10]:
            comments.append(f"  {side} {tag} {var}: members {', '.join(members)}")
    roundoff = sorted(
        {r["key"] for r in records if r.get("reason", "").startswith(ROUNDOFF_REASON)}
    )
    if roundoff:
        comments.append(f"NOTE: samples not tested because they are identical to within "
                        f"roundoff (relative spread <= {ROUNDOFF_RTOL:g}): {len(roundoff)}")
        comments += [f"  {tag} {var} {reg}" for tag, var, reg in roundoff]
    if empty:
        comments.append(f"Samples with no finite values on either side (not tested): {len(empty)}")
        for key in empty[:10]:
            comments.append(f"  {key}")

    failed = sorted((r for r in records if r["reject"]), key=lambda r: r["pvalue"])
    if failed:
        comments += ["", bar, "REJECTED SUB-TESTS (smallest p first)", bar]
        for rec in failed[:25]:
            tag, var, reg = rec["key"]
            diff = rec.get("difference", {})
            comments.append(
                f"{var:45s} {tag:4s} {reg:10s} {rec['test']:6s} "
                f"p={rec['pvalue']:.2e} p_adj={rec['pvalue_adjusted']:.2e} "
                f"dmean={diff.get('mean_diff_pct', np.nan):+.3f}% "
                f"std_ratio={diff.get('std_ratio', np.nan):.2f}"
            )
        if len(failed) > 25:
            comments.append(f"  ... and {len(failed) - 25} more")

    invalid = [r for r in records if not r.get("valid", True)]
    if not records:
        comments += ["", "ERROR: no sub-tests were run (no variables common to both ensembles)"]
    if invalid:
        comments += ["", bar, f"INVALID SUB-TESTS: {len(invalid)} (cannot compare, test fails)",
                     bar]
        for rec in invalid[:25]:
            tag, var, reg = rec["key"]
            comments.append(
                f"{var:45s} {tag:4s} {reg:10s} {rec['test']:6s} "
                f"finite members run {rec['n_run']} baseline {rec['n_base']}"
            )
        if len(invalid) > 25:
            comments.append(f"  ... and {len(invalid) - 25} more")
    comments += ["", f"Rejected sub-tests: {n_fail} of {len(records)} -> {status}"]

    output_file = os.path.join(run_dir, "rcs_seasonal_results.json")
    with open(output_file, "w", encoding="utf-8") as f:
        json.dump(
            {
                "design": "seasonal",
                "configuration": {
                    "season_tags": list(season_tags),
                    "n_discard": n_discard,
                    "regions": [list(r) for r in regions],
                    "tests": list(tests),
                    "alpha": alpha,
                    "correction": correction,
                    "max_failed": max_failed,
                    "n_chunks": n_chunks,
                },
                "ensembles": ens_info,
                "summary": {
                    "n_subtests": len(records),
                    "n_rejected": n_fail,
                    "n_invalid": len(invalid),
                    "test_status": status,
                },
                "details": [
                    {**{k: v for k, v in r.items() if k != "key"},
                     "season": r["key"][0], "variable": r["key"][1], "region": r["key"][2]}
                    for r in records
                ],
                "missing": [[side, list(key)] for side, key in missing],
                "empty": [list(key) for key in empty],
                "incomplete": [list(x) for x in incomplete],
                "window_errors": window_errors,
                "missing_members": missing_members,
            },
            f,
            indent=1,
            default=float,
        )
    comments.append(f"Detailed results saved to: {output_file}")

    return "\n".join(comments), status


###############################################################################
def parse_command_line(args, description):
###############################################################################
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(
        usage="""\n{0} run_dir base_dir [options]
OR
{0} --help

\033[1mEXAMPLES:\033[0m
    \033[1;32m# Default: seasonal design, KS and Welch t with FDR correction\033[0m
    > {0} /path/to/run /path/to/baseline

    \033[1;32m# Monthly design: KS test with Bonferroni correction\033[0m
    > {0} /path/to/run /path/to/baseline --design monthly

    \033[1;32m# Anderson-Darling with temporal analysis\033[0m
    > {0} /path/to/run /path/to/baseline --design monthly --test_type ad \\
          --analysis_type temporal

    \033[1;32m# Custom significance level with FDR correction\033[0m
    > {0} /path/to/run /path/to/baseline --design monthly --test_type ks \\
          --alpha 0.001 --correction_method fdr

    \033[1;32m# No multiple testing correction\033[0m
    > {0} /path/to/run /path/to/baseline --design monthly \\
          --correction_method none --magnitude_threshold 0.01

    \033[1;32m# Custom file patterns\033[0m
    > {0} /path/to/run /path/to/baseline --design monthly \\
          --run_file_pattern "*.eam_????.h0.*.nc" \\
          --base_file_pattern "*.scream_????.h.AVERAGE.*.nc"
""".format(Path(args[0]).name),
        description=description,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
\033[1mAVAILABLE STATISTICAL TESTS:\033[0m

  \033[1mDISTRIBUTION TESTS\033[0m (compare entire distributions):
    ks          Kolmogorov-Smirnov (recommended default)
    ad          Anderson-Darling (high sensitivity, especially tails)
    cvm         Cramér-von Mises (moderate-high sensitivity)
    epps        Epps-Singleton (location + scale)
    energy      Energy distance (powerful, any difference)

  \033[1mLOCATION TESTS\033[0m (compare means/medians):
    mw          Mann-Whitney U (non-parametric median test)
    ttest       Welch's t-test (parametric mean test)
    brunner     Brunner-Munzel (robust alternative to t-test)

  \033[1mSCALE TESTS\033[0m (compare variances/spread):
    levene      Levene's test (variance equality)
    ansari      Ansari-Bradley (non-parametric scale)
    mood        Mood's test (non-parametric dispersion)
""",
    )

    parser.add_argument("run_dir", type=str,
                        help="Directory of the new run ensemble")
    parser.add_argument("base_dir", type=str,
                        help="Directory of the baseline ensemble")
    parser.add_argument(
        "--analysis_type",
        type=str,
        default="allmean",
        choices=["allmean", "spatiotemporal", "temporal"],
        help="Analysis type: allmean (area-weighted global, time means), "
        "spatiotemporal (area-weighted global means) or temporal (per-column means)",
    )
    parser.add_argument(
        "--test_type",
        type=str,
        default="ks",
        choices=[
            "ks",
            "ad",
            "cvm",
            "epps",
            "energy",
            "mw",
            "ttest",
            "brunner",
            "levene",
            "ansari",
            "mood",
        ],
        help="Statistical test identifier (default: ks)",
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=None,
        help="Significance level (default: 0.01 for most, " "0.001 for AD)",
    )
    parser.add_argument(
        "--critical_fraction",
        type=float,
        default=0.001,
        help="Fraction of variables allowed to fail (default: 0.001)",
    )
    parser.add_argument(
        "--correction_method",
        type=str,
        default=None,
        choices=["bonferroni", "fdr", "by", "none"],
        help="Multiple testing correction: bonferroni (conservative), "
        "fdr (Benjamini-Hochberg), by (Benjamini-Yekutieli, seasonal design "
        "only), or none (default: bonferroni for monthly, fdr for seasonal)",
    )
    parser.add_argument(
        "--max_failed_vars",
        type=int,
        default=0,
        help="Maximum number of variables allowed to fail (default: 0)",
    )
    parser.add_argument(
        "--magnitude_threshold",
        type=float,
        default=None,
        help="Minimum relative difference to consider significant "
        "(default: None, all differences count)",
    )
    parser.add_argument(
        "--run_file_pattern",
        type=str,
        default="*.scream_????.h.AVERAGE.*.nc",
        help="File pattern for run ensemble (use ???? for instance number, "
        "default: *.scream_????.h.AVERAGE.*.nc)",
    )
    parser.add_argument(
        "--base_file_pattern",
        type=str,
        default="*.scream_????.h.AVERAGE.*.nc",
        help="File pattern for baseline ensemble (use ???? for instance "
        "number, default: *.scream_????.h.AVERAGE.*.nc)",
    )

    parser.add_argument(
        "--design",
        type=str,
        default="seasonal",
        choices=["monthly", "seasonal"],
        help="seasonal: one iid sample per member and season from 40-day runs, as in the "
        "RCS system test. monthly: 12-month runs, see --analysis_type (default: seasonal)",
    )
    parser.add_argument(
        "--regions",
        type=str,
        default="bands",
        choices=["bands", "global"],
        help="bands: global plus five latitude bands, each tested separately. "
        "global: global means only (default: bands)",
    )
    parser.add_argument(
        "--season_tags",
        type=str,
        default="m01,m07",
        help="Comma-separated season tags for the seasonal design (default: m01,m07)",
    )
    parser.add_argument(
        "--n_discard",
        type=int,
        default=1,
        help="Averaging snapshots discarded as spin-up per run, seasonal design (default: 1)",
    )
    parser.add_argument(
        "--n_chunks",
        type=int,
        default=None,
        help="Averaging snapshots each member must have, seasonal design (default: not checked)",
    )
    parser.add_argument(
        "--tests",
        type=str,
        default="ks,ttest",
        help="Comma-separated tests for the seasonal design (default: ks,ttest)",
    )
    parser.add_argument(
        "--seasonal_file_pattern",
        type=str,
        default="*.scream_{tag}_????.h.AVERAGE.*.nc",
        help="File pattern for the seasonal design, with {tag} and ???? placeholders",
    )

    return parser.parse_args(args[1:])


###############################################################################
def _main_func(description):
###############################################################################
    args = vars(parse_command_line(sys.argv, description))
    design = args.pop("design")
    season_tags = args.pop("season_tags").split(",")
    n_discard = args.pop("n_discard")
    n_chunks = args.pop("n_chunks")
    tests = args.pop("tests").split(",")
    seasonal_pattern = args.pop("seasonal_file_pattern")
    regions = DEFAULT_REGIONS if args.pop("regions") == "bands" else (("global", -90.0, 90.0),)
    if design == "seasonal":
        cli_comments, cli_status = run_seasonal_comparison(
            args["run_dir"],
            args["base_dir"],
            season_tags,
            file_pattern=seasonal_pattern,
            n_discard=n_discard,
            regions=regions,
            tests=tests,
            alpha=args["alpha"] if args["alpha"] is not None else 0.01,
            correction=args["correction_method"] or "fdr",
            max_failed=args["max_failed_vars"],
            n_chunks=n_chunks,
        )
    else:
        args["correction_method"] = args["correction_method"] or "bonferroni"
        if args["correction_method"] == "by":
            raise ValueError("--correction_method by is only available with --design seasonal")
        cli_comments, cli_status = run_stats_comparison(**args, regions=regions)

    print("\n")
    print("=" * 70)
    print(f"OVERALL TEST STATUS: {cli_status}")
    print("=" * 70)

    print("\n")
    print("=" * 70)
    print("DETAILS BELOW ...")
    print("=" * 70)
    print("\n")
    print(cli_comments)


###############################################################################

if (__name__ == "__main__"):
    _main_func(__doc__)
