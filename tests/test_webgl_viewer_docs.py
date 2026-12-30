"""Unit tests for the self-contained WebGL2 3D benchmark viewer in docs/index.html."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from fea_benchmarks import COLORMAPS, COLORS

_IMPI_FORBIDDEN = ("vesa", "televisor", "tv_mount", "tv mount", "soporte de tv", "gcode", "g-code")
_CDN_FORBIDDEN = ("<script src=\"http", "<link href=\"http", "unpkg.com", "cdnjs", "jsdelivr", "fonts.googleapis")


class TestWebGLViewerDocs(unittest.TestCase):
    """Verify WebGL2 viewer is self-contained, CIELAB-compliant, and IMPI-clean."""

    def test_webgl2_viewer_self_contained_and_compliant(self) -> None:
        html_path = REPO_ROOT / "docs" / "index.html"
        self.assertTrue(html_path.is_file(), "Missing docs/index.html")
        raw = html_path.read_text(encoding="utf-8")
        low = raw.lower()

        self.assertLess(len(raw.encode("utf-8")), 512 * 1024)

        for cdn in _CDN_FORBIDDEN:
            self.assertNotIn(cdn, low)

        self.assertIn('getcontext("webgl2"', low)
        self.assertIn("#version 300 es", raw)

        for tok in ("primary_slate", "steel_blue", "accent_load", "secondary_ok"):
            self.assertIn(COLORS[tok], raw)
        self.assertIn("border-radius: 0 !important", raw)

        for cmap in ("viridis", "cividis", "inferno"):
            self.assertIn(cmap, low)
        for bad in COLORMAPS["prohibited"]:
            self.assertNotIn(bad, low)

        for ex_label in ("Ex. 01", "Ex. 02", "Ex. 03", "Ex. 04", "Ex. 05"):
            self.assertIn(ex_label, raw)
        self.assertIn("Engineering Scope &amp; Liability Disclaimer", raw)

        for term in _IMPI_FORBIDDEN:
            self.assertNotIn(term, low)


if __name__ == "__main__":
    unittest.main()
