---
name: xrpd-match
description: Compare a measured powder X-ray diffraction (XRPD) scan with reference patterns or CIF files to check whether a batch is the expected crystal form (polymorph screening, incoming raw material, QC triage). Use when the user shares an XRPD file (.xy, .xye, .csv, .txt, .xrdml) or a CIF and asks "is this the same form/compound?", "which polymorph is this?", or wants a comparison report.
---

# xrpd-match

Use the `xrpd-match` Python package (`pip install "xrpd-match[cif] @ git+https://github.com/netoquimico/xrpd-match"`).

## Steps

1. Identify the sample scan and the references. References can be measured standards (preferred when available) or `.cif` structures (simulated with Cu Ka unless the user states another wavelength or the scan metadata shows one).
2. If the scan is a proprietary binary (`.raw`, `.brml`, `.rasx`), ask the user to export it as `.xy` or `.xrdml`. Do not guess its format.
3. Run:
   ```bash
   xrpd-match SAMPLE REF1 REF2 ... --report report.html --json
   ```
   Use `--range MIN MAX` if the scans cover different 2θ ranges, or to skip an amorphous or sample-holder region.
4. Read the JSON: `score` (0-100), `shift_deg`, `unexplained_peaks`, `missing_peaks`, `verdict`.
5. Give the report to the user and explain the result in plain language.

## How to explain the result

- Say which reference matched best, its score, and the verdict.
- The score is a **similarity index**, not a probability. Never say "96% chance of being form I".
- If there are unexplained peaks, list their 2θ positions and say they may come from another phase (another polymorph, impurity, excipient or sample holder), and that the scan should be reviewed.
- If strong reference peaks are missing, mention preferred orientation, a different 2θ range or another form.
- A high score does not prove phase purity. Quantifying a mixture needs Rietveld refinement.
- The default threshold (90) must be calibrated with known conforming batches.
- In GMP contexts, the tool is a screening aid; release decisions need a validated method.

## Do not

- Invent reference patterns or peak lists. Use only files the user provides or open CIFs the user identifies.
- Use or reproduce ICDD PDF card data.
- Change the threshold silently. If you change it, say so and why.
