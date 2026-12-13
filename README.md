# xrpd-match

**Did this batch arrive in the same crystal form as always?**
`xrpd-match` compares a powder X-ray diffraction (XRPD) scan from your instrument with reference patterns or crystal structures (CIF files), and answers with a similarity score, a list of suspicious peaks and an HTML report. Python tool + AI skill, MIT license.

---

## Explicação simples (em português, sem jargão)

**1. Por que isso importa?** Muitas substâncias, inclusive remédios, podem cristalizar de formas diferentes. É a mesma molécula, com as peças empilhadas de outro jeito, como tijolos montados em paredes diferentes. Essas formas se chamam **polimorfos**, e podem dissolver em velocidades diferentes. Por isso, quem fabrica medicamento precisa confirmar que cada lote de matéria-prima chegou na forma certa.

**2. Como se descobre a forma?** Com **difração de raios X de pó (XRPD)**. O aparelho mede um gráfico com vários picos, e cada forma cristalina tem os picos em posições próprias. É uma **impressão digital**: forma diferente, digital diferente.

**3. O problema.** Hoje, muita gente compara esses gráficos "no olho", colocando um por cima do outro. Funciona, mas cansa, depende de quem olha e não deixa registro do critério.

**4. O que o xrpd-match faz.** Ele pega o gráfico do aparelho e compara com a referência. A referência pode ser um padrão medido antes ou um arquivo de estrutura cristalina (CIF), do qual ele **calcula** o gráfico esperado. O resultado vem em três partes:

- uma **nota de 0 a 100** de semelhança;
- a lista de **picos que não deveriam estar ali**, que é o sinal clássico de outra forma misturada;
- um **relatório em HTML** com os dois gráficos espelhados, para qualquer pessoa ver a diferença.

**5. O detalhe que faz diferença.** Um gráfico medido nunca cai exatamente no mesmo lugar que o de referência: há pequenos deslocamentos do aparelho e da amostra. Uma correlação comum (Pearson) despenca com 0,1° de deslocamento. No exemplo abaixo, ela dá 0,56 para a forma **certa**. A nota do xrpd-match usa a correlação cruzada ponderada (de Gelder, 2001), que tolera esses pequenos deslocamentos, e ainda estima e corrige o deslocamento.

**6. O que ele NÃO faz.** A nota é um índice de semelhança, **não uma probabilidade**. Uma nota alta não prova que não há outra forma misturada: no exemplo com um pouco de rutilo misturado (picos com cerca de 10% da intensidade do principal), a nota continua em 96, e quem denuncia a mistura é a lista de picos não explicados. Quantificar a mistura exige refinamento de Rietveld. Em indústria farmacêutica (GMP), qualquer uso para liberar lote exige validação do método. Pense nele como **triagem e padronização**, não como o carimbo final.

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
