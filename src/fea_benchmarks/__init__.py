"""Core foundation for FEA verification and mesh benchmarks."""

from __future__ import annotations

from .materials import AL_6061_T6, AISI_A36, MATERIALS, Material, get_material
from .palette import (
    COLORMAPS,
    COLORS,
    DRAFTING,
    PALETTE,
    STROKES,
    hex_to_cielab_L,
    load_palette,
)

__all__ = [
    "AISI_A36",
    "AL_6061_T6",
    "COLORMAPS",
    "COLORS",
    "DRAFTING",
    "MATERIALS",
    "Material",
    "PALETTE",
    "STROKES",
    "get_material",
    "hex_to_cielab_L",
    "load_palette",
]
