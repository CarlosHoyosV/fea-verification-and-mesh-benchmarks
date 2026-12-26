"""Unit tests for Exercise 02: 90-Degree Singularity vs. Explicit Fillets & Audit."""

from __future__ import annotations

import json
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from fea_benchmarks import COLORMAPS, COLORS
from fea_benchmarks.ex02_singularity_fillet import (
    PLATE_SPEC,
    peterson_kt_stepped_flat_bar,
    principal_stresses_3x3,
)


class TestEx02SingularityFillet(unittest.TestCase):
    """Verify Peterson Chart 3.1 math, principal stress solver, CalculiX audit, and SVG."""

    def test_peterson_kt_monotonic_and_reference_values(self) -> None:
        kt_025 = peterson_kt_stepped_flat_bar(100.0, 50.0, 2.5)
        kt_050 = peterson_kt_stepped_flat_bar(100.0, 50.0, 5.0)
        kt_100 = peterson_kt_stepped_flat_bar(100.0, 50.0, 10.0)
        kt_150 = peterson_kt_stepped_flat_bar(100.0, 50.0, 15.0)

        self.assertGreater(kt_025, kt_050)
        self.assertGreater(kt_050, kt_100)
        self.assertGreater(kt_100, kt_150)
        self.assertAlmostEqual(kt_025, 3.1892, places=3)
        self.assertAlmostEqual(kt_050, 2.5164, places=3)
        self.assertAlmostEqual(kt_100, 1.9922, places=3)
        self.assertAlmostEqual(kt_150, 1.7650, places=3)

    def test_principal_stresses_3x3_eigenvalues(self) -> None:
        # Pure shear tau = 50 MPa -> principals (50, 0, -50)
        s1, s2, s3 = principal_stresses_3x3(0.0, 0.0, 0.0, 50.0, 0.0, 0.0)
        self.assertAlmostEqual(s1, 50.0, places=6)
        self.assertAlmostEqual(s2, 0.0, places=6)
        self.assertAlmostEqual(s3, -50.0, places=6)

        # Uniaxial + hydrostatic
        s1b, s2b, s3b = principal_stresses_3x3(120.0, 40.0, 0.0, 30.0, 0.0, 0.0)
        self.assertAlmostEqual(s1b, 130.0, places=6)
        self.assertAlmostEqual(s2b, 30.0, places=6)
        self.assertAlmostEqual(s3b, 0.0, places=6)

    def test_calculix_singularity_and_peterson_fillets(self) -> None:
        metrics_path = (
            REPO_ROOT
            / "cases"
            / "02_singularity_fillet_audit"
            / "outputs"
            / "ex02_metrics.json"
        )
        self.assertTrue(metrics_path.is_file(), "Missing precomputed ex02_metrics.json")
        metrics = json.loads(metrics_path.read_text(encoding="utf-8"))

        sharp = metrics["sharp_corner_r0"]
        runs = sorted(sharp["runs"], key=lambda r: -r["lc_corner_mm"])
        self.assertEqual(len(runs), 4)

        # Strict monotonic divergence of nodal peak stress as mesh refines
        for prev, nxt in zip(runs, runs[1:]):
            self.assertGreater(nxt["nodal_max_vm_MPa"], prev["nodal_max_vm_MPa"])
            self.assertGreater(nxt["nodal_max_s1_MPa"], prev["nodal_max_s1_MPa"])

        # Significant divergence ratio fine/coarse and bounded volume-weighted P99
        self.assertGreater(runs[-1]["nodal_max_vm_MPa"] / runs[0]["nodal_max_vm_MPa"], 1.5)
        self.assertLess(runs[-1]["p99_vol_vm_MPa"], 1.5 * PLATE_SPEC.sigma_0_MPa)
        self.assertGreater(sharp["fitted_alpha_vm"], 0.20)

        # Explicit fillets r/t >= 0.25 must match Peterson Chart 3.1 Kt within < 5.0%
        fillets = metrics["explicit_fillets"]
        self.assertEqual(len(fillets), 4)
        for item in fillets:
            self.assertAlmostEqual(
                item["far_field_sxx_MPa"],
                PLATE_SPEC.sigma_0_MPa,
                delta=0.02 * PLATE_SPEC.sigma_0_MPa,
                msg=f"Far-field equilibrium check failed for r/t={item['r_over_t']}",
            )
            self.assertLess(
                abs(item["err_vm_vs_peterson_pct"]),
                5.0,
                msg=f"Peterson Kt (vM) error >= 5% at r/t={item['r_over_t']}",
            )
            self.assertLess(
                abs(item["err_s1_avg_vs_peterson_pct"]),
                5.0,
                msg=f"Peterson Kt (avg s1) error >= 5% at r/t={item['r_over_t']}",
            )

    def test_svg_valid_xml_and_cielab_palette(self) -> None:
        svg_path = (
            REPO_ROOT
            / "cases"
            / "02_singularity_fillet_audit"
            / "outputs"
            / "ex02_singularity_fillet_audit.svg"
        )
        self.assertTrue(svg_path.is_file(), "Missing ex02_singularity_fillet_audit.svg")
        svg_text = svg_path.read_text(encoding="utf-8")
        root = ET.fromstring(svg_text)
        self.assertTrue(root.tag.endswith("svg"))
        self.assertIn(COLORS["steel_blue"], svg_text)
        self.assertIn(COLORS["accent_load"], svg_text)
        self.assertIn('rx="0"', svg_text)
        for bad in COLORMAPS["prohibited"]:
            self.assertNotIn(bad, svg_text.lower())


if __name__ == "__main__":
    unittest.main()
