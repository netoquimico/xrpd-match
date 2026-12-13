# xrpd-match

**Did this batch arrive in the same crystal form as always?**
`xrpd-match` compares a powder X-ray diffraction (XRPD) scan from your instrument with reference patterns or crystal structures (CIF files), and answers with a similarity score, a list of suspicious peaks and an HTML report. Python tool + AI skill, MIT license.

---

## In plain words (no jargon)

**1. Why does this matter?** Many substances, including drugs, can crystallize in more than one way. It is the same molecule with its pieces stacked differently, like the same bricks building different walls. These forms are called **polymorphs**, and they can dissolve at different speeds. That is why a drug manufacturer must confirm that every batch of raw material arrived in the right form.

**2. How do you find out the form?** With **powder X-ray diffraction (XRPD)**. The instrument measures a chart with several peaks, and each crystal form puts its peaks in its own positions. It works like a **fingerprint**: different form, different fingerprint.

**3. The problem.** Many labs still compare these charts by eye, laying one over the other. It works, but it is tiring, it depends on who is looking, and it leaves no record of the criterion.

**4. What xrpd-match does.** It takes the chart from the instrument and compares it with a reference. The reference can be a pattern measured before or a crystal structure file (CIF), from which the tool **calculates** the expected chart. You get three things:

- a **similarity score from 0 to 100**;
- the list of **peaks that should not be there**, the classic sign of another form mixed in;
- an **HTML report** with both charts mirrored, so anyone can see the difference.

**5. The detail that makes the difference.** A measured chart never lands exactly where the reference is: the instrument and the sample add small shifts. A plain (Pearson) correlation collapses with a 0.1° shift. In the example below it gives 0.56 for the **right** form. The xrpd-match score uses the weighted cross-correlation (de Gelder, 2001), which tolerates small shifts, and it also estimates and corrects the shift.

**6. What it does NOT do.** The score is a similarity index, **not a probability**. A high score does not prove that no other form is mixed in: in the example with a little rutile mixed in (peaks at about 10% of the main peak intensity), the score stays at 96, and what gives the mixture away is the list of unexplained peaks. Quantifying a mixture requires Rietveld refinement. In pharmaceutical manufacturing (GMP), any use to release a batch requires a validated method. Think of it as **screening and standardization**, not the final stamp.

---

## Quick start

```bash
pip install "xrpd-match[cif] @ git+https://github.com/netoquimico/xrpd-match"
git clone https://github.com/netoquimico/xrpd-match && cd xrpd-match
python examples/make_demo_data.py          # creates SYNTHETIC demo scans
xrpd-match examples/data/batch_B_mixture.xy examples/references/*.cif --report report.html
```

```
Sample: batch_B_mixture
  anatase                      score  96.1   shift -0.04°   compatible_with_warnings
  rutile                       score  16.8   shift -0.08°   not_compatible
  calcite                      score   7.6   shift -0.30°   not_compatible

Best match: anatase -> High similarity, but 2 peak(s) not explained by the reference (possible extra phase).
  unexplained peaks (2θ): 27.40, 36.08
```

The exit code is `0` only when the verdict is `compatible`, so it can be used in scripts.

### Python API

```python
from xrpd_match import read_pattern, rank

sample = read_pattern("batch.xrdml")
refs = [read_pattern("form_I.cif"), read_pattern("form_II.cif"), read_pattern("form_I_lab_standard.xy")]
for r in rank(sample, refs, threshold=90):
    print(r.reference, round(r.score, 1), r.verdict, r.unexplained_peaks)
```

## Demo results (synthetic data)

The demo scans are **synthetic**: they are calculated from the CIFs in `examples/references/` and then degraded like real scans (2θ offset, broader peaks, curved background, counting noise, ±25% intensity changes from preferred orientation). TiO₂ is used because its two common polymorphs, anatase and rutile, are easy to tell apart and TiO₂ is a common pharmaceutical excipient. Calcite (CaCO₃) is a third, unrelated reference.

| Scan | Best reference | Score | Pearson | Verdict |
|---|---|---|---|---|
| batch A (anatase, +0.06° offset) | anatase | 96.6 | 0.79 | compatible |
| batch B (anatase + rutile, ~10% by peak intensity) | anatase | 96.1 | 0.89 | compatible **with warnings**: peaks at 27.4° and 36.1° |
| batch C (rutile, +0.10° offset, `.xrdml`) | rutile | 97.5 | 0.56 | compatible |

Wrong references score between 7 and 17. Note how the plain Pearson correlation drops to 0.56 for the *right* phase just because of a 0.1° offset.

## How it works

1. **Read** the scan: `.xy`, `.xye`, `.dat`, `.txt`, `.csv` (two columns) or PANalytical `.xrdml`. Proprietary binaries (Bruker `.raw`/`.brml`, Rigaku `.raw`/`.rasx`) are not read directly: export them as `.xy` or `.xrdml` from the instrument software.
2. **Simulate** references from `.cif` with pymatgen (Cu Kα by default; `--wavelength` to change) and broaden the peaks with pseudo-Voigt profiles.
3. **Clean** measured scans: SNIP background removal, interpolation to a common 2θ grid, scaling to the strongest peak.
4. **Align**: search the 2θ offset (±0.3° by default) that best matches the reference.
5. **Score** with the weighted cross-correlation (WCC) of de Gelder, Wehrens & Hageman, *J. Comput. Chem.* 22 (2001) 273–289, reported ×100.
6. **Check peaks**: sample peaks with no reference peak within ±0.15° are reported as *unexplained*; strong reference peaks (≥10%) absent from the sample are reported as *missing*.

Verdicts: `compatible` (score ≥ threshold, no peak warnings), `compatible_with_warnings` (score ≥ threshold but unexplained or missing peaks), `not_compatible`.

## Limitations (please read)

- The default threshold (90) is a **starting point**. Calibrate it with scans of batches known to be conforming, on your instrument and sample preparation.
- Calculated patterns ignore preferred orientation, sample transparency and instrument profile, and a CIF solved at 100 K has slightly smaller cell parameters than a room-temperature sample. A **measured standard of the reference form** is usually the best reference.
- Detection of a minor phase depends on its strongest peak rising above the noise, typically a few percent by weight, and on its peaks not overlapping the main phase.
- No quantification: use Rietveld refinement for that.
- Not a validated GMP system. Validate before using it to support release decisions.
- Reference structures: CIFs from the open Crystallography Open Database (COD) or your own work are fine. ICDD PDF cards are licensed and are **not** supported or redistributed here.

## AI skill

`skill/xrpd-match/SKILL.md` teaches an AI assistant (Claude or similar) how to run the tool, read the report and explain the result in plain language, without overstating what a similarity score means.

## Tests

```bash
pip install -e ".[dev]" && pytest
```

## License

MIT, © 2026 José Antônio do Nascimento Neto. The demo CIFs were built from standard literature cell parameters for demonstration purposes.
