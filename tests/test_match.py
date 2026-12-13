from pathlib import Path

import numpy as np
import pytest

from xrpd_match.compare import compare, rank, snip_background, wcc
from xrpd_match.io import Pattern, read_pattern, write_xy
from xrpd_match.simulate import broaden

REFS = Path(__file__).parents[1] / "examples" / "references"
GRID = np.arange(5, 70, 0.02)


def synthetic(peaks, shift=0.0, noise=0.0, bg=0.0, seed=0, name="s"):
    rng = np.random.default_rng(seed)
    pos = np.array([p for p, _ in peaks]) + shift
    h = np.array([h for _, h in peaks], float)
    y = 1000 * broaden(pos, h, GRID, fwhm=0.15) + bg * np.exp(-GRID / 20)
    if noise:
        y = y + rng.normal(0, noise, y.size)
    return Pattern(GRID, y, name=name)


A = [(20.0, 100), (25.0, 40), (31.0, 70), (44.0, 30)]
B = [(21.5, 100), (27.0, 60), (35.0, 50), (50.0, 30)]


def test_identical_patterns_score_100():
    r = compare(synthetic(A), synthetic(A, name="ref"))
    assert r.score == pytest.approx(100, abs=0.1)
    assert r.verdict == "compatible"


def test_shift_is_found_and_tolerated():
    r = compare(synthetic(A, shift=0.12, noise=5, bg=300), synthetic(A, name="ref"))
    assert r.shift == pytest.approx(0.12, abs=0.021)
    assert r.score > 95


def test_different_phase_scores_low():
    r = compare(synthetic(B), synthetic(A, name="ref"))
    assert r.score < 30
    assert r.verdict == "not_compatible"


def test_extra_phase_is_flagged_as_unexplained_peak():
    mix = synthetic(A + [(27.0, 12)])
    r = compare(mix, synthetic(A, name="ref"))
    assert r.verdict == "compatible_with_warnings"
    assert any(abs(x - 27.0) < 0.1 for x, _ in r.unexplained_peaks)


def test_rank_puts_right_reference_first():
    res = rank(synthetic(A, shift=0.05), [synthetic(B, name="B"), synthetic(A, name="A")])
    assert res[0].reference == "A"


def test_wcc_tolerates_shift_better_than_pointwise():
    f = 1000 * broaden(np.array([30.0]), np.array([1.0]), GRID, fwhm=0.1)
    g = 1000 * broaden(np.array([30.1]), np.array([1.0]), GRID, fwhm=0.1)
    assert wcc(f, g, 15) > np.corrcoef(f, g)[0, 1]


def test_snip_removes_smooth_background():
    y = 1000 * broaden(np.array([30.0]), np.array([1.0]), GRID) + 200 + 2 * GRID
    bg = snip_background(y, 75)
    assert np.median(np.abs((y - bg)[np.abs(GRID - 30) > 3])) < 10


def test_text_and_xrdml_readers(tmp_path):
    p = synthetic(A)
    write_xy(p, tmp_path / "a.xy", header="test")
    q = read_pattern(tmp_path / "a.xy")
    assert np.allclose(q.two_theta, p.two_theta, atol=1e-4)
    ints = " ".join(str(int(v)) for v in p.intensity)
    (tmp_path / "a.xrdml").write_text(
        '<xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/1.5"><xrdMeasurement><scan>'
        '<dataPoints><positions axis="2Theta"><startPosition>5</startPosition>'
        f"<endPosition>{GRID[-1]}</endPosition></positions><intensities>{ints}</intensities>"
        "</dataPoints></scan></xrdMeasurement></xrdMeasurements>"
    )
    r = read_pattern(tmp_path / "a.xrdml")
    assert r.two_theta.size == GRID.size and r.intensity.max() > 0


def test_unsupported_format_message(tmp_path):
    (tmp_path / "scan.brml").write_bytes(b"x")
    with pytest.raises(ValueError, match="Export the scan"):
        read_pattern(tmp_path / "scan.brml")


def test_cif_simulation_matches_known_anatase_peak():
    pytest.importorskip("pymatgen")
    p = read_pattern(REFS / "anatase.cif")
    strongest = max(p.meta["sticks"], key=lambda s: s[1])
    assert strongest[0] == pytest.approx(25.3, abs=0.1)  # anatase (101), Cu Ka
    assert tuple(strongest[2]) == (1, 0, 1)
