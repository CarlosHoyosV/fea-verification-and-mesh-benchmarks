"""Unit tests for Exercise 05: Base vs. BESO 2D vs. 3D ue CNC Topology Optimization."""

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

from fea_benchmarks import AL_6061_T6, COLORMAPS, COLORS
from fea_benchmarks.ex05_topology_ue_vs_beso import (
    apply_sensitivity_filter,
    audit_cnc_constraints,
    beso_bisection_update,
    q4_plane_stress_ke,
    rounded_polygon_arcs,
    strain_energy_density_isotropic,
    verify_tet10_jacobians,
    von_mises_stress,
)

_IMPI_FORBIDDEN = ("vesa", "televisor", "tv_mount", "tv mount", "soporte de tv", "gcode", "g-code")


class TestEx05TopologyUeVsBeso(unittest.TestCase):
    """Verify pure-Python mechanics/BESO primitives, precomputed 3D FEA metrics, and SVG."""

    def test_pure_python_ue_q4_and_beso_primitives(self) -> None:
        # 1. Exact isotropic strain energy density: uniaxial & pure shear
        sigma = 100.0
        ue_uniaxial = strain_energy_density_isotropic(
            sigma, 0.0, 0.0, 0.0, 0.0, 0.0, AL_6061_T6.E_MPa, AL_6061_T6.nu
        )
        self.assertAlmostEqual(ue_uniaxial, (sigma ** 2) / (2.0 * AL_6061_T6.E_MPa), places=8)

        tau = 60.0
        ue_shear = strain_energy_density_isotropic(
            0.0, 0.0, 0.0, tau, 0.0, 0.0, AL_6061_T6.E_MPa, AL_6061_T6.nu
        )
        self.assertAlmostEqual(ue_shear, (tau ** 2) / (2.0 * AL_6061_T6.G_MPa), places=8)
        self.assertAlmostEqual(von_mises_stress(0.0, 0.0, 0.0, tau, 0.0, 0.0), math_sqrt3_tau := (3.0 ** 0.5) * tau, places=6)
        self.assertGreater(math_sqrt3_tau, 0.0)

        # 2. Q4 plane-stress stiffness matrix: symmetry & rigid-body zero energy
        ke = q4_plane_stress_ke(AL_6061_T6.E_MPa, AL_6061_T6.nu, 10.0, 4.0, 4.0)
        self.assertEqual(len(ke), 8)
        for r in range(8):
            for c in range(8):
                self.assertAlmostEqual(ke[r][c], ke[c][r], places=6)
        u_rig_x = [1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0]
        f_rig = [sum(ke[r][c] * u_rig_x[c] for c in range(8)) for r in range(8)]
        self.assertLess(max(abs(v) for v in f_rig), 1e-6)

        # 3. Sensitivity filter smooths spike while preserving uniform field
        uniform = [[2.5] * 4 for _ in range(4)]
        filt_u = apply_sensitivity_filter(uniform, 1.5)
        self.assertAlmostEqual(filt_u[1][1], 2.5, places=8)
        spike = [[0.0] * 5 for _ in range(5)]
        spike[2][2] = 10.0
        filt_s = apply_sensitivity_filter(spike, 1.5)
        self.assertLess(filt_s[2][2], 10.0)
        self.assertGreater(filt_s[2][1], 0.0)

        # 4. BESO bisection respects frozen collars and hits exact solid count
        alpha = [[float(i + 1) for i in range(4)] for _ in range(3)]
        frozen = [[True if (j == 0 and i == 0) else False for i in range(4)] for j in range(3)]
        void = [[True if (j == 2 and i == 3) else False for i in range(4)] for j in range(3)]
        x_new = beso_bisection_update(alpha, frozen, void, target_solid_count=8)
        self.assertEqual(x_new[0][0], 1)
        self.assertEqual(x_new[2][3], 0)
        self.assertEqual(sum(sum(row) for row in x_new), 8)

        # 5. Rounded polygon arc geometry & C3D10 Jacobian check (valid vs inverted tet)
        arcs = rounded_polygon_arcs([(0.0, 0.0), (40.0, 0.0), (40.0, 30.0), (0.0, 30.0)], 5.0)
        self.assertEqual(len(arcs), 4)
        nodes_unit = {
            1: (0.0, 0.0, 0.0),
            2: (1.0, 0.0, 0.0),
            3: (0.0, 1.0, 0.0),
            4: (0.0, 0.0, 1.0),
            5: (0.5, 0.0, 0.0),
            6: (0.5, 0.5, 0.0),
            7: (0.0, 0.5, 0.0),
            8: (0.0, 0.0, 0.5),
            9: (0.5, 0.0, 0.5),
            10: (0.0, 0.5, 0.5),
        }
        valid_jac = verify_tet10_jacobians(nodes_unit, [(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)])
        self.assertEqual(valid_jac["negative_jacobians"], 0)
        self.assertAlmostEqual(valid_jac["total_volume_mm3"], 1.0 / 6.0, places=2)

        inv_jac = verify_tet10_jacobians(nodes_unit, [(2, 1, 3, 4, 5, 7, 6, 9, 8, 10)])
        self.assertEqual(inv_jac["negative_jacobians"], 1)

    def test_precomputed_ex05_metrics_meet_acceptance_criteria(self) -> None:
        metrics_path = (
            REPO_ROOT
            / "cases"
            / "05_topo_ue_vs_beso"
            / "outputs"
            / "ex05_metrics.json"
        )
        self.assertTrue(metrics_path.is_file(), "Missing precomputed ex05_metrics.json")
        metrics = json.loads(metrics_path.read_text(encoding="utf-8"))

        for case_key in ("case_5a_mbb_beam", "case_5b_industrial_bracket"):
            case = metrics[case_key]
            base = case["base_solid"]
            beso = case["beso_2d"]
            cnc = case["ue_cnc_3d"]

            self.assertGreaterEqual(beso["mass_reduction_pct"], 15.0)
            self.assertLessEqual(beso["mass_reduction_pct"], 30.0)
            self.assertGreaterEqual(cnc["mass_reduction_pct"], 15.0)
            self.assertLessEqual(cnc["mass_reduction_pct"], 30.0)

            self.assertGreater(base["buckle_lambda1"], 2.0)
            self.assertGreater(cnc["buckle_lambda1"], 2.0)

            self.assertEqual(base["jacobian_audit"]["negative_jacobians"], 0)
            self.assertEqual(cnc["jacobian_audit"]["negative_jacobians"], 0)

            self.assertGreaterEqual(cnc["min_fillet_radius_mm"], 4.0)
            self.assertGreaterEqual(cnc["collar_ratio_D"], 2.5)
            self.assertTrue(cnc["collar_clearance_ok"])
            self.assertLess(cnc["ue_removed_to_retained_ratio"], 0.50)
            self.assertGreater(cnc["fos_yield"], 1.5)
            self.assertLess(cnc["max_vm_MPa"], AL_6061_T6.Sy_MPa)

            # Re-verify CNC constraint audit directly from saved pockets
            if case_key == "case_5a_mbb_beam":
                re_audit = audit_cnc_constraints(
                    cnc["pockets"],
                    r_min_mm=4.0,
                    rect_collars=[(0.0, 60.0, 20.0, 80.0), (220.0, 0.0, 240.0, 20.0)],
                )
            else:
                re_audit = audit_cnc_constraints(
                    cnc["pockets"],
                    r_min_mm=4.0,
                    circle_collars=[(bx, by, 12.5) for bx, by in case["spec"]["bores_xy"]],
                )
            self.assertTrue(re_audit["fillet_ok"])
            self.assertTrue(re_audit["collar_clearance_ok"])

    def test_svg_valid_xml_cielab_and_impi_clean(self) -> None:
        svg_path = (
            REPO_ROOT
            / "cases"
            / "05_topo_ue_vs_beso"
            / "outputs"
            / "ex05_topo_ue_vs_beso.svg"
        )
        self.assertTrue(svg_path.is_file(), "Missing ex05_topo_ue_vs_beso.svg")
        svg_text = svg_path.read_text(encoding="utf-8")
        root = ET.fromstring(svg_text)
        self.assertTrue(root.tag.endswith("svg"))
        self.assertIn(COLORS["steel_blue"], svg_text)
        self.assertIn(COLORS["accent_load"], svg_text)
        self.assertIn('rx="0"', svg_text)
        for bad in COLORMAPS["prohibited"]:
            self.assertNotIn(bad, svg_text.lower())

        for fname in (
            REPO_ROOT / "cases" / "05_topo_ue_vs_beso" / "README.md",
            REPO_ROOT / "src" / "fea_benchmarks" / "ex05_topology_ue_vs_beso.py",
            svg_path,
        ):
            lower_txt = fname.read_text(encoding="utf-8").lower()
            for term in _IMPI_FORBIDDEN:
                self.assertNotIn(term, lower_txt)


if __name__ == "__main__":
    unittest.main()
