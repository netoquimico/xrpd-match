"""Compare a measured XRPD pattern with one or more references.

The score is the weighted cross-correlation (WCC) of de Gelder, Wehrens &
Hageman (J. Comput. Chem. 2001, 22, 273-289), expressed from 0 to 100.
Unlike a plain point-by-point (Pearson) correlation, WCC tolerates small
peak shifts, which always exist between a calculated pattern and a real scan
(sample displacement, zero offset, temperature).

On top of the score, peaks are matched one by one so the report can say
*which* peaks are unexplained (a sign of another phase) and which strong
reference peaks are missing.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.signal import find_peaks

from .io import Pattern


# --------------------------------------------------------------------------
# preprocessing
# --------------------------------------------------------------------------
def snip_background(y: np.ndarray, iterations: int = 40) -> np.ndarray:
    """Estimate a smooth background with the SNIP clipping algorithm.

    ``iterations`` is the half-width (in points) of the widest feature that is
    still treated as background; it should be clearly wider than a peak.
    """
    y = np.clip(np.asarray(y, float), 0, None)
    v = np.log(np.log(np.sqrt(y + 1.0) + 1.0) + 1.0)  # LLS transform
    n = v.size
    for m in range(1, iterations + 1):
        if 2 * m >= n:
            break
        mean_nb = 0.5 * (v[: n - 2 * m] + v[2 * m :])
        v[m : n - m] = np.minimum(v[m : n - m], mean_nb)
    return (np.exp(np.exp(v) - 1.0) - 1.0) ** 2 - 1.0


def prepare(
    pattern: Pattern,
    grid: np.ndarray,
    shift: float = 0.0,
    remove_background: bool | None = None,
    background_width: float = 1.5,
) -> np.ndarray:
    """Interpolate to ``grid`` (after a 2theta shift), remove background, scale to max 1."""
    y = np.interp(grid, pattern.two_theta + shift, pattern.intensity, left=0.0, right=0.0)
    if remove_background is None:
        remove_background = pattern.source != "calculated"
    if remove_background:
        step = float(np.median(np.diff(grid)))
        y = y - snip_background(y, max(5, int(round(background_width / step))))
    y = np.clip(y, 0, None)
    peak = y.max()
    return y / peak if peak > 0 else y


# --------------------------------------------------------------------------
# similarity
# --------------------------------------------------------------------------
def wcc(f: np.ndarray, g: np.ndarray, width_points: int) -> float:
    """Weighted cross-correlation with a triangular weight of half-width ``width_points``."""
    if width_points < 1:
        width_points = 1
    lags = np.arange(-width_points, width_points + 1)
    w = 1.0 - np.abs(lags) / (width_points + 1)
    n = f.size

    def corr(a, b):
        full = np.correlate(a, b, mode="full")  # lag 0 at index n-1
        return full[n - 1 + lags]

    num = np.sum(w * corr(f, g))
    den = np.sqrt(np.sum(w * corr(f, f)) * np.sum(w * corr(g, g)))
    return float(num / den) if den > 0 else 0.0


def pearson(f: np.ndarray, g: np.ndarray) -> float:
    if f.std() == 0 or g.std() == 0:
        return 0.0
    return float(np.corrcoef(f, g)[0, 1])


def _peaks(x: np.ndarray, y: np.ndarray, min_height: float) -> tuple[np.ndarray, np.ndarray]:
    step = float(np.median(np.diff(x)))
    idx, props = find_peaks(y, height=min_height, prominence=min_height, distance=max(1, int(0.1 / step)))
    return x[idx], props["peak_heights"]


# --------------------------------------------------------------------------
# result objects
# --------------------------------------------------------------------------
@dataclass
class MatchResult:
    sample: str
    reference: str
    score: float  # 0-100, weighted cross-correlation
    pearson: float  # plain correlation, for comparison only
    shift: float  # 2theta shift applied to the reference (deg)
    unexplained_peaks: list = field(default_factory=list)  # (2theta, rel. height)
    missing_peaks: list = field(default_factory=list)  # (2theta, rel. height)
    verdict: str = ""
    message: str = ""
    grid: np.ndarray | None = None
    y_sample: np.ndarray | None = None
    y_reference: np.ndarray | None = None

    def as_dict(self) -> dict:
        return {
            "sample": self.sample,
            "reference": self.reference,
            "score": round(self.score, 1),
            "pearson": round(self.pearson, 3),
            "shift_deg": round(self.shift, 3),
            "unexplained_peaks": [(round(a, 2), round(b, 3)) for a, b in self.unexplained_peaks],
            "missing_peaks": [(round(a, 2), round(b, 3)) for a, b in self.missing_peaks],
            "verdict": self.verdict,
            "message": self.message,
        }


# --------------------------------------------------------------------------
# main API
# --------------------------------------------------------------------------
def compare(
    sample: Pattern,
    reference: Pattern,
    step: float = 0.02,
    window: float = 0.3,
    max_shift: float = 0.3,
    peak_tolerance: float = 0.15,
    min_peak: float = 0.05,
    threshold: float = 90.0,
    two_theta_range: tuple[float, float] | None = None,
) -> MatchResult:
    """Compare ``sample`` with ``reference`` and return a :class:`MatchResult`.

    Parameters
    ----------
    window : half-width (deg) of the WCC triangle: shifts smaller than this are tolerated.
    max_shift : largest 2theta offset (deg) searched to align the reference.
    peak_tolerance : two peaks closer than this (deg) are considered the same peak.
    min_peak : peaks below this fraction of the strongest peak are ignored.
    threshold : score (0-100) above which the patterns are called compatible.
        The default is a starting point only: calibrate it with batches known
        to be conforming on *your* instrument.
    """
    lo = max(sample.two_theta.min(), reference.two_theta.min())
    hi = min(sample.two_theta.max(), reference.two_theta.max())
    if two_theta_range:
        lo, hi = max(lo, two_theta_range[0]), min(hi, two_theta_range[1])
    if hi - lo < 5:
        raise ValueError("The two patterns overlap by less than 5 degrees 2theta")
    grid = np.arange(lo, hi, step)
    width_pts = int(round(window / step))

    ys = prepare(sample, grid)
    best = (-1.0, 0.0, None)
    for s in np.arange(-max_shift, max_shift + step / 2, step):
        yr = prepare(reference, grid, shift=s)
        score = wcc(ys, yr, width_pts)
        if score > best[0]:
            best = (score, float(s), yr)
    score, shift, yr = best

    # peak bookkeeping
    px_s, ph_s = _peaks(grid, ys, min_peak)
    px_r, ph_r = _peaks(grid, yr, 0.01)
    unexplained = [
        (float(x), float(h))
        for x, h in zip(px_s, ph_s)
        if px_r.size == 0 or np.min(np.abs(px_r - x)) > peak_tolerance
    ]
    edge = peak_tolerance + max_shift  # peaks this close to the range ends are unreliable
    inside = (px_r > lo + edge) & (px_r < hi - edge)
    strong_r = (ph_r >= max(0.10, min_peak)) & inside
    missing = [
        (float(x), float(h))
        for x, h in zip(px_r[strong_r], ph_r[strong_r])
        if px_s.size == 0 or np.min(np.abs(px_s - x)) > peak_tolerance
    ]

    pct = 100.0 * score
    if pct >= threshold and not unexplained and not missing:
        verdict = "compatible"
        message = "Pattern is compatible with the reference."
    elif pct >= threshold:
        verdict = "compatible_with_warnings"
        parts = []
        if unexplained:
            parts.append(f"{len(unexplained)} peak(s) not explained by the reference (possible extra phase)")
        if missing:
            parts.append(f"{len(missing)} strong reference peak(s) missing (check orientation/range)")
        message = "High similarity, but " + "; ".join(parts) + "."
    else:
        verdict = "not_compatible"
        message = "Pattern differs from the reference: review the batch."

    return MatchResult(
        sample=sample.name,
        reference=reference.name,
        score=pct,
        pearson=pearson(ys, prepare(reference, grid)),
        shift=shift,
        unexplained_peaks=unexplained,
        missing_peaks=missing,
        verdict=verdict,
        message=message,
        grid=grid,
        y_sample=ys,
        y_reference=yr,
    )


def rank(sample: Pattern, references: list[Pattern], **kwargs) -> list[MatchResult]:
    """Compare ``sample`` with every reference, best match first."""
    results = [compare(sample, ref, **kwargs) for ref in references]
    return sorted(results, key=lambda r: r.score, reverse=True)
