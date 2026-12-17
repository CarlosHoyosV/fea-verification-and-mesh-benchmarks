"""Nominal isotropic linear-elastic material definitions for FEA benchmarks."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Material:
    """Isotropic linear-elastic material properties in SI (MPa, kg/m^3)."""

    key: str
    name: str
    E_MPa: float
    nu: float
    Sy_MPa: float
    rho_kg_m3: float
    kappa: float = 5.0 / 6.0

    @property
    def G_MPa(self) -> float:
        """Shear modulus G = E / (2 * (1 + nu)) in MPa."""
        return self.E_MPa / (2.0 * (1.0 + self.nu))


AISI_A36 = Material(
    key="AISI_A36",
    name="AISI A36 Structural Steel",
    E_MPa=200_000.0,
    nu=0.30,
    Sy_MPa=250.0,
    rho_kg_m3=7850.0,
    kappa=5.0 / 6.0,
)

AL_6061_T6 = Material(
    key="AL_6061_T6",
    name="Aluminum 6061-T6",
    E_MPa=69_000.0,
    nu=0.33,
    Sy_MPa=276.0,
    rho_kg_m3=2700.0,
    kappa=5.0 / 6.0,
)

MATERIALS: dict[str, Material] = {
    AISI_A36.key: AISI_A36,
    AL_6061_T6.key: AL_6061_T6,
}


def get_material(key: str) -> Material:
    """Retrieve a registered Material by key."""
    if key not in MATERIALS:
        raise KeyError(f"Unknown material key: {key!r}")
    return MATERIALS[key]
