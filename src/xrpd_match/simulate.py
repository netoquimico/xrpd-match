"""Calculate a powder pattern from a CIF (crystal structure).

Uses pymatgen's kinematic XRD calculator for peak positions and intensities,
then broadens the stick pattern with pseudo-Voigt profiles so it can be
compared point by point with a measured scan.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .io import Pattern


def pseudo_voigt(x: np.ndarray, center: float, fwhm: float, eta: float = 0.5) -> np.ndarray:
    """Area-free pseudo-Voigt profile with peak height 1."""
    hw = fwhm / 2.0
    lor = 1.0 / (1.0 + ((x - center) / hw) ** 2)
    gau = np.exp(-np.log(2.0) * ((x - center) / hw) ** 2)
    return eta * lor + (1.0 - eta) * gau


def broaden(
    positions: np.ndarray,
    heights: np.ndarray,
    grid: np.ndarray,
    fwhm: float = 0.12,
    eta: float = 0.5,
) -> np.ndarray:
    y = np.zeros_like(grid)
    for c, h in zip(positions, heights):
        window = np.abs(grid - c) < 20 * fwhm
        y[window] += h * pseudo_voigt(grid[window], c, fwhm, eta)
    return y


def pattern_from_cif(
    path: str | Path,
    wavelength: str | float = "CuKa",
    two_theta_range: tuple[float, float] = (5.0, 70.0),
    step: float = 0.02,
    fwhm: float = 0.12,
    eta: float = 0.5,
) -> Pattern:
    """Simulate a broadened pattern from a CIF file.

    ``wavelength`` accepts pymatgen names ("CuKa", "CuKa1", "MoKa", ...) or a
    value in angstrom. ``CuKa`` is the weighted Ka1/Ka2 average, which is what
    most laboratory diffractometers report unless Ka2 is stripped.
    """
    try:
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
        from pymatgen.core import Structure
    except ImportError as exc:  # pragma: no cover
        raise ImportError("Reading .cif files needs pymatgen: pip install pymatgen") from exc

    path = Path(path)
    structure = Structure.from_file(str(path))
    calc = XRDCalculator(wavelength=wavelength)
    sticks = calc.get_pattern(structure, two_theta_range=two_theta_range)
    grid = np.arange(two_theta_range[0], two_theta_range[1] + step / 2, step)
    y = broaden(np.asarray(sticks.x), np.asarray(sticks.y), grid, fwhm, eta)
    hkls = [h[0]["hkl"] for h in sticks.hkls]
    return Pattern(
        grid,
        y,
        name=path.stem,
        source="calculated",
        meta={
            "formula": structure.composition.reduced_formula,
            "sticks": list(zip(np.round(sticks.x, 3), np.round(sticks.y, 1), hkls)),
            "wavelength": wavelength,
        },
    )
