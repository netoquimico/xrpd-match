"""Self-contained HTML report (plot embedded as PNG)."""

from __future__ import annotations

import base64
import html
import io
from datetime import datetime

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from .compare import MatchResult  # noqa: E402

COLORS = {
    "compatible": "#15803d",
    "compatible_with_warnings": "#b45309",
    "not_compatible": "#b91c1c",
}
LABELS = {
    "compatible": "COMPATIBLE",
    "compatible_with_warnings": "COMPATIBLE WITH WARNINGS",
    "not_compatible": "NOT COMPATIBLE",
}


def plot_png(result: MatchResult) -> bytes:
    fig, ax = plt.subplots(figsize=(10, 4.2), dpi=110)
    ax.plot(result.grid, result.y_sample, color="#111827", lw=1.0, label=f"sample: {result.sample}")
    ax.plot(result.grid, -result.y_reference, color="#2563eb", lw=1.0,
            label=f"reference: {result.reference} (mirrored, shift {result.shift:+.2f}°)")
    for x, h in result.unexplained_peaks:
        ax.annotate("?", (x, h), xytext=(0, 4), textcoords="offset points", ha="center",
                    color="#b91c1c", fontsize=12, fontweight="bold")
    for x, _ in result.missing_peaks:
        ax.axvline(x, color="#b45309", lw=0.8, ls="--")
    ax.axhline(0, color="#9ca3af", lw=0.6)
    ax.set_xlabel("2θ (degrees)")
    ax.set_ylabel("normalized intensity")
    ax.set_yticks([])
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def _peak_rows(peaks):
    if not peaks:
        return "<em>none</em>"
    return ", ".join(f"{x:.2f}° ({100 * h:.0f}%)" for x, h in peaks)


def html_report(results: list[MatchResult], threshold: float, title: str = "XRPD match report") -> str:
    best = results[0]
    rows = "".join(
        f"<tr><td>{html.escape(r.reference)}</td><td><b>{r.score:.1f}</b></td>"
        f"<td>{r.pearson:.3f}</td><td>{r.shift:+.2f}°</td>"
        f"<td style='color:{COLORS[r.verdict]}'>{LABELS[r.verdict]}</td></tr>"
        for r in results
    )
    img = base64.b64encode(plot_png(best)).decode()
    return f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>{html.escape(title)}</title>
<style>body{{font-family:system-ui,sans-serif;max-width:980px;margin:32px auto;padding:0 16px;color:#111827}}
table{{border-collapse:collapse;width:100%}}td,th{{border-bottom:1px solid #e5e7eb;padding:6px 8px;text-align:left}}
.badge{{display:inline-block;padding:6px 12px;border-radius:6px;color:#fff;font-weight:700}}
.note{{background:#f3f4f6;padding:10px 14px;border-radius:6px;font-size:14px}}</style></head><body>
<h1>{html.escape(title)}</h1>
<p>Sample: <b>{html.escape(best.sample)}</b> · generated {datetime.now():%Y-%m-%d %H:%M}</p>
<p><span class="badge" style="background:{COLORS[best.verdict]}">{LABELS[best.verdict]}</span>
&nbsp; best reference: <b>{html.escape(best.reference)}</b> · score <b>{best.score:.1f}</b>/100
(threshold {threshold:.0f})</p>
<p>{html.escape(best.message)}</p>
<img src="data:image/png;base64,{img}" style="width:100%" alt="overlay of sample and reference">
<p><b>Peaks in the sample not explained by the reference</b> (marked “?”): {_peak_rows(best.unexplained_peaks)}<br>
<b>Strong reference peaks not found in the sample</b> (dashed lines): {_peak_rows(best.missing_peaks)}</p>
<h2>All references</h2>
<table><tr><th>Reference</th><th>Score (WCC×100)</th><th>Pearson</th><th>2θ shift</th><th>Verdict</th></tr>{rows}</table>
<p class="note">The score is a similarity index (weighted cross-correlation), not a probability.
A high score does not prove phase purity: small amounts of another phase are detected through
unexplained peaks, and quantification requires Rietveld refinement. Use as a screening aid;
in GMP environments the method must be validated before it supports any release decision.</p>
</body></html>"""
