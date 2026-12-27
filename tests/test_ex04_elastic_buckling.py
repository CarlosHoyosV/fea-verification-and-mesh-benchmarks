"""Unit tests for Exercise 04: Linear Elastic Buckling (*BUCKLE)."""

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

from fea_benchmarks import AISI_A36, COLORMAPS, COLORS
from fea_benchmarks.ex04_elastic_buckling import (
    CHAN_4B,
    COL_4A,
    analytical_channel_4b,
    analytical_euler_4a,
)


class TestEx04ElasticBuckling(unittest.TestCase):
    """Verify Euler/Vlasov analytical buckling, CalculiX *BUCKLE results, and SVG."""

    def test_analytical_euler_and_channel_properties(self) -> None:
        a4a = analytical_euler_4a(COL_4A, AISI_A36)
        self.assertAlmostEqual(a4a["fixed_free"]["Pcr_kN"], 6.5797, places=3)  # type: ignore[index]
        self.assertAlmostEqual(a4a["pinned_pinned"]["Pcr_kN"], 26.3189, places=3)  # type: ignore[index]

        a4b = analytical_channel_4b(CHAN_4B, AISI_A36)
        self.assertAlmostEqual(a4b["area_mm2"], 222.0, places=2)
        self.assertAlmostEqual(a4b["Iy_mm4"], 8060.01, places=1)
        self.assertAlmostEqual(a4b["Pcr_weak_y_kN"], 24.8591, places=3)
        self.assertLess(a4b["Pcr_vlasov_ft_free_warp_kN"], a4b["Pcr_strong_x_kN"])

    def test_calculix_buckle_meets_acceptance_criteria(self) -> None:
        metrics_path = (
            REPO_ROOT
            / "cases"
            / "04_elastic_buckling"
            / "outputs"
            / "ex04_metrics.json"
        )
        self.assertTrue(metrics_path.is_file(), "Missing precomputed ex04_metrics.json")
        metrics = json.loads(metrics_path.read_text(encoding="utf-8"))

        r4a = metrics["case_4a_euler_column"]
        self.assertLess(abs(r4a["fixed_free"]["err_mode1_pct"]), 1.5)
        self.assertLess(abs(r4a["pinned_pinned"]["err_mode1_pct"]), 1.5)

        r4b = metrics["case_4b_open_c_channel"]
        self.assertLess(abs(r4b["err_mode1_vs_euler_y_pct"]), 2.0)
        ft_modes = [m for m in r4b["modes"] if m["classification"] == "flexural_torsional"]
        self.assertGreaterEqual(len(ft_modes), 1)
        self.assertLess(
            r4b["first_flexural_torsional_kN"],
            0.85 * r4b["analytical"]["Pcr_strong_x_kN"],
        )

    def test_svg_valid_xml_and_cielab_palette(self) -> None:
        svg_path = (
            REPO_ROOT
            / "cases"
            / "04_elastic_buckling"
            / "outputs"
            / "ex04_elastic_buckling.svg"
        )
        self.assertTrue(svg_path.is_file(), "Missing ex04_elastic_buckling.svg")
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
