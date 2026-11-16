#!/usr/bin/env python3
"""
tests/test_sample_qc_penalties.py

Unit and integration tests for:
  - bin/compute_sample_qc_penalties.py (5-factor multi-attribute penalty and Quality Tier assignment)
  - bin/normalise_cnv_caller_quality_scores.py (VCF header filter and sample penalty ingestion)
"""

import os
import sys
import tempfile
import unittest
import pandas as pd

# Add repo root to sys.path
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
BIN_DIR = os.path.join(REPO_ROOT, 'bin')
if BIN_DIR not in sys.path:
    sys.path.insert(0, BIN_DIR)

from compute_sample_qc_penalties import compute_omega, assign_tier


class TestSampleQCPenalties(unittest.TestCase):
    """Test suite for 5-factor Cohort QC penalty calculation."""

    def test_ideal_sample_receives_unity_omega_tier1(self):
        """A library satisfying all 5 QC gates receives Omega = 1.00 and Tier 1."""
        omega = compute_omega(
            mean_depth=48.0,
            dup_rate=0.12,
            mean_corr=0.92,
            breadth_10x=0.88,
            map_rate=0.99
        )
        self.assertEqual(omega, 1.0)
        tier, k_req, min_probes, desc = assign_tier(
            omega, 48.0, 0.12, 0.92, breadth_10x=0.88, map_rate=0.99
        )
        self.assertEqual(tier, 1)
        self.assertEqual(k_req, 2)
        self.assertEqual(min_probes, 2)
        self.assertEqual(desc, "Certified_Reference_Quality")

    def test_low_breadth_penalises_omega(self):
        """A sample with breadth < 75% receives fractional penalty and Tier degradation."""
        omega = compute_omega(
            mean_depth=40.0,
            dup_rate=0.12,
            mean_corr=0.92,
            breadth_10x=0.50, # 50% vs 75% threshold -> factor 0.50 / 0.75 = 0.6667
            map_rate=0.99
        )
        self.assertAlmostEqual(omega, 0.6667, places=4)
        tier, k_req, min_probes, desc = assign_tier(
            omega, 40.0, 0.12, 0.92, breadth_10x=0.50, map_rate=0.99
        )
        self.assertGreaterEqual(tier, 2)

    def test_low_mapping_rate_penalises_omega(self):
        """A sample with mapping rate < 95% receives fractional penalty and Tier degradation."""
        omega = compute_omega(
            mean_depth=40.0,
            dup_rate=0.12,
            mean_corr=0.92,
            breadth_10x=0.85,
            map_rate=0.80 # 80% vs 95% threshold -> factor 0.80 / 0.95 = 0.8421
        )
        self.assertAlmostEqual(omega, 0.8421, places=4)

    def test_percentage_formatting_tolerance(self):
        """The calculation handles percentage inputs (e.g. 15.0 instead of 0.15) gracefully."""
        omega = compute_omega(
            mean_depth=40.0,
            dup_rate=15.0, # 15%
            mean_corr=0.90,
            breadth_10x=85.0, # 85%
            map_rate=99.0 # 99%
        )
        self.assertEqual(omega, 1.0)

    def test_backward_compatibility_with_three_args(self):
        """Legacy invocations supplying only depth, dup, and corr default breadth and map to 1.0."""
        omega = compute_omega(mean_depth=35.0, dup_rate=0.15, mean_corr=0.90)
        self.assertEqual(omega, 1.0)
        tier, _, _, _ = assign_tier(omega, 35.0, 0.15, 0.90)
        self.assertEqual(tier, 1)

    def test_floor_clipping_at_point_one(self):
        """Severely degraded libraries are clipped strictly to 0.10 to prevent zero division."""
        omega = compute_omega(
            mean_depth=2.0,
            dup_rate=0.80,
            mean_corr=0.20,
            breadth_10x=0.10,
            map_rate=0.30
        )
        self.assertEqual(omega, 0.10)
        tier, k_req, min_probes, desc = assign_tier(
            omega, 2.0, 0.80, 0.20, breadth_10x=0.10, map_rate=0.30
        )
        self.assertEqual(tier, 3)
        self.assertEqual(k_req, 4)
        self.assertEqual(min_probes, 5)


if __name__ == '__main__':
    unittest.main()
