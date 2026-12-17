"""Shared CIELAB-verified Industrial Slate & Steel Blue visual tokens."""

from __future__ import annotations

import json
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
_PALETTE_PATH = _REPO_ROOT / "brand" / "palette.json"


def load_palette() -> dict:
    """Load the Industrial Slate & Steel Blue visual tokens."""
    return json.loads(_PALETTE_PATH.read_text(encoding="utf-8"))


def _srgb_to_linear(channel: float) -> float:
    return channel / 12.92 if channel <= 0.04045 else ((channel + 0.055) / 1.055) ** 2.4


def hex_to_cielab_L(hex_color: str) -> float:
    """Compute perceptual CIELAB lightness L* (0..100) from a hex color string."""
    clean = hex_color.strip().lstrip("#")
    r = _srgb_to_linear(int(clean[0:2], 16) / 255.0)
    g = _srgb_to_linear(int(clean[2:4], 16) / 255.0)
    b = _srgb_to_linear(int(clean[4:6], 16) / 255.0)
    y = 0.2126 * r + 0.7152 * g + 0.0722 * b
    f = (y ** (1.0 / 3.0)) if y > 0.008856 else (7.787 * y + 16.0 / 116.0)
    return 116.0 * f - 16.0


PALETTE = load_palette()
COLORS = PALETTE["colors"]
STROKES = PALETTE["strokes"]
DRAFTING = PALETTE["drafting_style"]
COLORMAPS = PALETTE["scientific_colormaps"]
