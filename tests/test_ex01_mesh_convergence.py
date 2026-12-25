"""Unit tests for Exercise 01: 3D Cantilever Mesh Convergence, Shear Locking & Roache GCI."""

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
from fea_benchmarks.ex01_mesh_convergence import (
    BEAM_1A,
    BEAM_1B,
    analytical_cantilever,
    compute_roache_gci,
)


class TestEx01MeshConvergence(unittest.TestCase):
    """Verify analytical solutions, Roache GCI math, CalculiX convergence, and SVG."""

    def test_analytical_cantilever_reference_values(self) -> None:
        ana_1a = analytical_cantilever(BEAM_1A, AISI_A36)
        self.assertAlmostEqual(ana_1a["w_eb_mm"], 4.0000, places=4)
        self.assertAlmostEqual(ana_1a["w_tim_mm"], 4.0078, places=4)
        self.assertAlmostEqual(ana_1a["sigma_max_MPa"], 150.00, places=2)

        ana_1b = analytical_cantilever(BEAM_1B, AISI_A36)
        self.assertAlmostEqual(ana_1b["w_eb_mm"], 0.1350, places=4)
        self.assertAlmostEqual(ana_1b["w_tim_mm"], 0.1467, places=4)
        self.assertAlmostEqual(ana_1b["sigma_max_MPa"], 112.50, places=2)
        self.assertGreater(ana_1b["shear_pct_of_eb"], 8.0)

    def test_roache_gci_synthetic_second_order(self) -> None:
        # Exact O(h^2) convergence in the asymptotic regime: phi(h) = 10.0 - 0.001 * h^2
        h_vals = [1.0, 2.0, 4.0]
        phi_vals = [10.0 - 0.001 * (h ** 2) for h in h_vals]
        gci = compute_roache_gci(h_vals, phi_vals, fs=1.25)
        self.assertAlmostEqual(gci["p_apparent"], 2.0, places=3)
        self.assertAlmostEqual(gci["phi_ext_21"], 10.0, places=4)
        self.assertEqual(gci["regime"], "monotonic")
        self.assertAlmostEqual(gci["asymptotic_ratio"], 1.0, places=2)

    def test_calculix_benchmarks_meet_acceptance_criteria(self) -> None:
        metrics_path = (
            REPO_ROOT
            / "cases"
            / "01_mesh_convergence_gci"
            / "outputs"
            / "ex01_metrics.json"
        )
        self.assertTrue(metrics_path.is_file(), "Missing precomputed ex01_metrics.json")
        metrics = json.loads(metrics_path.read_text(encoding="utf-8"))

        for bkey in ("beam_1a", "beam_1b"):
            beam = metrics["beams"][bkey]
            ana = beam["analytical"]
            series = beam["element_series"]

            for etype in ("C3D4", "C3D10", "C3D20R"):
                self.assertEqual(len(series[etype]["meshes"]), 4)

            c3d10_fine = min(series["C3D10"]["meshes"], key=lambda m: m["h_eff_mm"])
            c3d20r_fine = min(series["C3D20R"]["meshes"], key=lambda m: m["h_eff_mm"])
            self.assertLess(abs(c3d10_fine["err_vs_tim_pct"]), 1.5, f"{bkey} C3D10 error >= 1.5%")
            self.assertLess(abs(c3d20r_fine["err_vs_tim_pct"]), 1.5, f"{bkey} C3D20R error >= 1.5%")

            # C3D4 must underperform C3D10 on all 4 refinement levels
            for m4, m10 in zip(series["C3D4"]["meshes"], series["C3D10"]["meshes"]):
                self.assertGreater(abs(m4["err_vs_tim_pct"]), abs(m10["err_vs_tim_pct"]))

            # Roache GCI for C3D10 should be small (< 2%)
            self.assertLess(series["C3D10"]["roache_gci"]["gci_fine_21_pct"], 2.0)

        # Beam 1A C3D4 coarse mesh exhibits severe shear locking (> 25% error)
        c3d4_1a_coarse = max(
            metrics["beams"]["beam_1a"]["element_series"]["C3D4"]["meshes"],
            key=lambda m: m["h_eff_mm"],
        )
        self.assertLess(c3d4_1a_coarse["err_vs_tim_pct"], -25.0)

        # Beam 1B C3D10 fine deflection is much closer to Timoshenko than Euler-Bernoulli
        b1b = metrics["beams"]["beam_1b"]
        c3d10_1b_fine = min(
            b1b["element_series"]["C3D10"]["meshes"],
            key=lambda m: m["h_eff_mm"],
        )
        self.assertLess(
            abs(c3d10_1b_fine["w_tip_mm"] - b1b["analytical"]["w_tim_mm"]),
            abs(c3d10_1b_fine["w_tip_mm"] - b1b["analytical"]["w_eb_mm"]),
        )

    def test_svg_valid_xml_and_cielab_palette(self) -> None:
        svg_path = (
            REPO_ROOT
            / "cases"
            / "01_mesh_convergence_gci"
            / "outputs"
            / "ex01_mesh_convergence_gci.svg"
        )
        self.assertTrue(svg_path.is_file(), "Missing ex01_mesh_convergence_gci.svg")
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
