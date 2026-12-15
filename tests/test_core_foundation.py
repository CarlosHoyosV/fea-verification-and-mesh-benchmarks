"""Foundation tests for palette CIELAB contrast, material constants, and governance."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from fea_benchmarks import (
    AISI_A36,
    AL_6061_T6,
    COLORMAPS,
    DRAFTING,
    get_material,
    hex_to_cielab_L,
    load_palette,
)


class TestCoreFoundation(unittest.TestCase):
    """Verify CIELAB palette compliance, material definitions, and legal files."""

    def test_palette_cielab_contrast_and_sync(self) -> None:
        pal = load_palette()
        c = pal["colors"]
        l_canvas = hex_to_cielab_L(c["surface_canvas"])
        for tok in ("primary_slate", "steel_blue", "steel_blue_dark", "accent_load", "secondary_ok", "warning_amber"):
            l_val = hex_to_cielab_L(c[tok])
            self.assertLessEqual(l_val, 80.0, f"Low-contrast foreground token {tok}: L*={l_val:.1f}")
            self.assertGreaterEqual(abs(l_canvas - l_val), 45.0, f"Insufficient canvas contrast for {tok}")

        self.assertGreaterEqual(abs(hex_to_cielab_L(c["steel_blue"]) - hex_to_cielab_L(c["accent_load"])), 12.0)
        self.assertGreaterEqual(abs(hex_to_cielab_L(c["primary_slate"]) - hex_to_cielab_L(c["steel_blue"])), 12.0)
        self.assertTrue(DRAFTING["no_rounded_cards"])
        self.assertEqual(DRAFTING["panel_radius"], 0)
        for bad in ("jet", "rainbow", "turbo"):
            self.assertIn(bad, COLORMAPS["prohibited"])

        canonical = REPO_ROOT.parent.parent / "brand" / "github_palette.json"
        if canonical.is_file():
            self.assertEqual(pal, json.loads(canonical.read_text(encoding="utf-8")))

    def test_materials_isotropic_constants(self) -> None:
        a36 = get_material("AISI_A36")
        self.assertEqual(a36, AISI_A36)
        self.assertAlmostEqual(a36.G_MPa, 76923.0769, places=2)
        self.assertAlmostEqual(a36.kappa, 5.0 / 6.0, places=6)

        al = get_material("AL_6061_T6")
        self.assertEqual(al, AL_6061_T6)
        self.assertAlmostEqual(al.G_MPa, 25939.8496, places=2)

    def test_governance_files_present(self) -> None:
        license_txt = (REPO_ROOT / "LICENSE").read_text(encoding="utf-8")
        readme_txt = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("MIT License", license_txt)
        self.assertIn("Engineering Scope & Liability Disclaimer", readme_txt)


if __name__ == "__main__":
    unittest.main()
