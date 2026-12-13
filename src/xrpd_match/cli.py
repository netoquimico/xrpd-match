"""Command line: xrpd-match SAMPLE REF [REF ...] [--report out.html]"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .compare import rank
from .io import read_pattern


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="xrpd-match",
        description="Compare a measured XRPD scan with reference patterns (.xy/.xrdml/.cif).",
    )
    ap.add_argument("sample", help="measured scan (.xy, .xye, .csv, .txt, .xrdml)")
    ap.add_argument("references", nargs="+", help="reference patterns or CIF files")
    ap.add_argument("--threshold", type=float, default=90.0, help="score for 'compatible' (default 90)")
    ap.add_argument("--wavelength", default="CuKa", help="for CIF simulation (default CuKa)")
    ap.add_argument("--range", nargs=2, type=float, metavar=("MIN", "MAX"), help="2theta range to compare")
    ap.add_argument("--report", help="write an HTML report to this path")
    ap.add_argument("--json", action="store_true", help="print results as JSON")
    a = ap.parse_args(argv)

    sample = read_pattern(a.sample)
    refs = [read_pattern(r, wavelength=a.wavelength) if r.lower().endswith(".cif") else read_pattern(r)
            for r in a.references]
    results = rank(sample, refs, threshold=a.threshold, two_theta_range=tuple(a.range) if a.range else None)

    if a.json:
        print(json.dumps([r.as_dict() for r in results], indent=2))
    else:
        print(f"Sample: {sample.name}")
        for r in results:
            print(f"  {r.reference:<28} score {r.score:5.1f}   shift {r.shift:+.2f}°   {r.verdict}")
        best = results[0]
        print(f"\nBest match: {best.reference} -> {best.message}")
        if best.unexplained_peaks:
            print("  unexplained peaks (2θ): " + ", ".join(f"{x:.2f}" for x, _ in best.unexplained_peaks))
    if a.report:
        from .report import html_report

        Path(a.report).write_text(html_report(results, a.threshold), encoding="utf-8")
        print(f"Report: {a.report}", file=sys.stderr)
    return 0 if results[0].verdict == "compatible" else 1


if __name__ == "__main__":
    raise SystemExit(main())
