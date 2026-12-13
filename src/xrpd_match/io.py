"""Readers for powder X-ray diffraction (XRPD) patterns.

Supported inputs
----------------
* Two-column text: ``.xy``, ``.xye``, ``.dat``, ``.txt``, ``.csv``
  (2theta and intensity; header lines and a third error column are ignored).
* PANalytical ``.xrdml`` (XML).
* ``.cif`` crystal structures: the pattern is *calculated* (needs pymatgen).

Proprietary binary formats (Bruker ``.raw``/``.brml``, Rigaku ``.raw``/``.rasx``)
are not read directly: export them to ``.xy`` or ``.xrdml`` from the instrument
software first.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

TEXT_SUFFIXES = {".xy", ".xye", ".dat", ".txt", ".csv"}


@dataclass
class Pattern:
    """A diffraction pattern on a 2theta axis (degrees)."""

    two_theta: np.ndarray
    intensity: np.ndarray
    name: str = "pattern"
    source: str = "measured"  # "measured" or "calculated"
    meta: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        x = np.asarray(self.two_theta, dtype=float)
        y = np.asarray(self.intensity, dtype=float)
        if x.shape != y.shape or x.ndim != 1:
            raise ValueError("two_theta and intensity must be 1-D arrays of equal length")
        order = np.argsort(x)
        self.two_theta, self.intensity = x[order], y[order]


def read_text(path: str | Path) -> Pattern:
    """Read a two-column text pattern, skipping non-numeric lines."""
    path = Path(path)
    rows = []
    for line in path.read_text(errors="ignore").splitlines():
        parts = [p for p in re.split(r"[\s,;]+", line.strip()) if p]
        if len(parts) < 2:
            continue
        try:
            rows.append((float(parts[0]), float(parts[1])))
        except ValueError:
            continue  # header or comment
    if len(rows) < 10:
        raise ValueError(f"{path.name}: could not find a 2theta/intensity table")
    data = np.array(rows)
    return Pattern(data[:, 0], data[:, 1], name=path.stem)


def read_xrdml(path: str | Path) -> Pattern:
    """Read a PANalytical .xrdml file (first scan)."""
    path = Path(path)
    root = ET.parse(path).getroot()
    ns = {"x": root.tag.split("}")[0].strip("{")} if root.tag.startswith("{") else {}
    p = "x:" if ns else ""
    dp = root.find(f".//{p}scan/{p}dataPoints", ns)
    if dp is None:
        raise ValueError(f"{path.name}: no <dataPoints> found")
    node = dp.find(f"{p}intensities", ns)
    if node is None:
        node = dp.find(f"{p}counts", ns)
    y = np.array(node.text.split(), dtype=float)
    pos = None
    for cand in dp.findall(f"{p}positions", ns):
        if cand.get("axis") == "2Theta":
            pos = cand
    if pos is None:
        raise ValueError(f"{path.name}: no 2Theta axis")
    listed = pos.find(f"{p}listPositions", ns)
    if listed is not None:
        x = np.array(listed.text.split(), dtype=float)
    else:
        start = float(pos.find(f"{p}startPosition", ns).text)
        end = float(pos.find(f"{p}endPosition", ns).text)
        x = np.linspace(start, end, y.size)
    ct = dp.find(f"{p}commonCountingTime", ns)
    meta = {"counting_time": float(ct.text)} if ct is not None else {}
    return Pattern(x, y, name=path.stem, meta=meta)


def read_pattern(path: str | Path, **cif_kwargs) -> Pattern:
    """Read any supported file; ``.cif`` files are simulated."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in TEXT_SUFFIXES:
        return read_text(path)
    if suffix == ".xrdml":
        return read_xrdml(path)
    if suffix == ".cif":
        from .simulate import pattern_from_cif

        return pattern_from_cif(path, **cif_kwargs)
    raise ValueError(
        f"{path.name}: unsupported format '{suffix}'. "
        "Export the scan as .xy or .xrdml from the instrument software."
    )


def write_xy(pattern: Pattern, path: str | Path, header: str = "") -> None:
    lines = [f"# {h}" for h in header.splitlines() if h]
    lines.append("# 2theta(deg) intensity")
    lines += [f"{x:.4f} {y:.3f}" for x, y in zip(pattern.two_theta, pattern.intensity)]
    Path(path).write_text("\n".join(lines) + "\n")
