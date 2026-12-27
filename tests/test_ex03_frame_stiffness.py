"""Unit tests for Exercise 03: Hyperstatic Portal Frame [K]{d}={F} vs. CalculiX 3D."""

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
from fea_benchmarks.ex03_frame_stiffness import (
    FRAME_SPEC,
    solve_frame_direct_stiffness,
)


class TestEx03FrameStiffness(unittest.TestCase):
    """Verify 1D matrix stiffness equilibrium, CalculiX 3D <2% agreement, and SVG."""

    def test_direct_stiffness_equilibrium_and_timoshenko(self) -> None:
        eb = solve_frame_direct_stiffness(FRAME_SPEC, AISI_A36, include_shear=False)
        tim = solve_frame_direct_stiffness(FRAME_SPEC, AISI_A36, include_shear=True)

        res = eb["equilibrium_residual"]
        self.assertLess(abs(res["sum_Fx_N"]), 1e-6)
        self.assertLess(abs(res["sum_Fy_N"]), 1e-6)
        self.assertLess(abs(res["sum_Mz_Nmm"]), 1e-4)

        # Timoshenko shear flexibility increases deflection slightly
        self.assertGreater(tim["displacements"]["N2_ux_mm"], eb["displacements"]["N2_ux_mm"])
        self.assertGreater(abs(tim["displacements"]["N3_uy_mm"]), abs(eb["displacements"]["N3_uy_mm"]))

    def test_calculix_3d_matches_direct_stiffness_within_2_pct(self) -> None:
        metrics_path = (
            REPO_ROOT
            / "cases"
            / "03_frame_stiffness_vs_fea"
            / "outputs"
            / "ex03_metrics.json"
        )
        self.assertTrue(metrics_path.is_file(), "Missing precomputed ex03_metrics.json")
        metrics = json.loads(metrics_path.read_text(encoding="utf-8"))

        fea_eq = metrics["calculix_3d_c3d10"]["equilibrium_residual"]
        self.assertLess(abs(fea_eq["sum_Fx_N"]), 1.0)
        self.assertLess(abs(fea_eq["sum_Fy_N"]), 1.0)

        cmp_m = metrics["comparison_fea_vs_eb"]
        for key in (
            "N2_ux_diff_pct",
            "N3_ux_diff_pct",
            "N3_uy_diff_pct",
            "N4_ux_diff_pct",
            "Ry1_diff_pct",
            "Ry5_diff_pct",
            "Rx5_diff_pct",
            "Rx1_norm_Fx_diff_pct",
        ):
            self.assertLess(abs(cmp_m[key]), 2.0, msg=f"{key} exceeded 2.0%: {cmp_m[key]}")

    def test_svg_valid_xml_and_cielab_palette(self) -> None:
        svg_path = (
            REPO_ROOT
            / "cases"
            / "03_frame_stiffness_vs_fea"
            / "outputs"
            / "ex03_frame_stiffness_vs_fea.svg"
        )
        self.assertTrue(svg_path.is_file(), "Missing ex03_frame_stiffness_vs_fea.svg")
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
