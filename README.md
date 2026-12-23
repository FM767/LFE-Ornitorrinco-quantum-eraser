# Classical analogue of the quantum eraser — data and analysis code

LFE (Laboratório de Física Experimental), Instituto Superior Técnico, December 2026.
Group Ornitorrinco: Afonso Duarte, Filipe Marcelino, Inês Ferreira, José Santos.

A He–Ne laser illuminates a hand-made double slit. Two crossed pieces of polarizing sheet, one in front of each slit, mark the path and remove the interference fringes; a rotating analyzer after the slits erases the mark and the fringes come back. The far-field pattern is recorded with a DMK 33UP1300 camera in the focal plane of an f = 100 mm lens.

This repository contains every camera frame used in the analysis and the code that produces all the numbers and figures of the report (`report/report_quantum_eraser.pdf`).

## Structure

```
data/                    camera frames used in the analysis (8-bit PNG/BMP, 1280×1024)
  LEIA-ME.md             lab log (in Portuguese): set-up, camera settings and every frame, session by session
  1_calibracao/          dark frames and focus
  2_malus_laser/         Malus law of the laser with polarizer A
  3_fenda_dupla/         double slit without polarizers (sessions 3–6)
  4_folha_extincao/      extinction of the polarizing sheet and of polarizer A + slits + analyzer
  5_marcacao/            crossed pieces on the slits (path marking), mountings v1–v10
  6_borracha/            erasure: analyzer from −90° to 90° (v8–v10) and fringes + anti-fringes
analysis/                analysis code (Python)
  figuras/               figures produced by the code
  resultados/            results: res_p*.json (all values and uncertainties) and saida_p*.txt (printed output)
report/                  final report (PDF)
```

Each folder in `data/` has a `LEIA-ME.md` with the set-up, what it measures and the conclusions.

## Running the analysis

Requires Python 3 with `numpy`, `scipy`, `matplotlib` and `pillow`:

```bash
pip install numpy scipy matplotlib pillow
bash analysis/correr_tudo.sh
```

The scripts run in order (later ones use the noise model from `p1` and the extinction from `p2`):

| Script | What it does | Output used in the report |
|---|---|---|
| `comum.py` | shared functions: reading frames, background, 7-row profile, Fourier-transform fringe analysis, visibility, Monte Carlo uncertainties, weighted fits | — |
| `p1_camera_foco.py` | dark frames, camera linearity, focus, pixel noise model | Fig. A (noise), App. B |
| `p2_malus_folha.py` | Malus law of the laser, extinction of the sheet | Fig. A (Malus), Table 1 |
| `p3_fendas.py` | double slit: slit separation, visibility, coherence test | Table 1, `fig_coerencia`, `fig_fendas_C_ajuste` |
| `p4_marcacao_borracha.py` | path marking (all mountings) | `fig_marcacao`, marking table |
| `p5_sessao5.py` | erasure v8–v10 (joint fits of visibility and flux), fringes + anti-fringes | Fig. 3, Table 2, `fig_soma_s5`, appendix tables |
| `p6_fendas_s6.py` | session 6: one slit at a time, with and without polarizer A | `fig_fendas_s6` |
| `p7_fig_fotos.py` | crops of the fringe band (fringes, marked path, fringes back, anti-fringes) | Fig. 2 |
| `p8_verificacoes.py` | independent checks: four period estimators and a simulation with known period, bias and systematics of the coherence test, detection limit of the visibility, flux scatter between repeated frames, full two-slit fit on a synthetic pattern, r and α in the window of V, variance caused by fringe motion, phase when the analyzer is re-set | App. A and B |

`p10_numeros_relatorio.py` computes the remaining numbers of the report: *d* at each height of the slits, *r*, V_bal and α of each mounting, flux ratios, vertical motion of the fringe band, repeated analyzer angles, focus with different fit windows, background choices in the coherence test, and the full two-slit fit on synthetic patterns.

Names: the files and the code use the lab names; the report and the figures use M1–M8 for the mountings of the pieces and Series 1–3 for the erasure.

| Report | M1 | M2 | M3 | M4 | M5 | M6 | M7 / Series 1 | M8 / Series 2 | M8 / Series 3 | slit 1 | slit 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Files | first mounting (`90g_3`) | v1 | v4 | v5b | v6 | v7 | v8 | v9 | v10 | right (`soDir`, `so1d`) | left (`soEsq`, `so1e`) |

`p9_fig_como_ler.py` makes `fig_como_ler` (how a frame is read by hand: ten periods, V from the definition, FWHM of the focus).

## How a frame is analysed

1. The background (median of the dark side regions of the same frame) is subtracted.
2. The profile *I(x)* is the mean of the 7 rows around the brightest row of the fringe band.
3. The Fourier-transform method (Takeda et al., JOSA 72, 156, 1982) separates the envelope *E(x)* from the fringe term *C(x)*, giving the fringe period Λ (centroid of |F|² over the side peak; a parabolic fit of its maximum would be biased by +1.3 % because the side peak of two unequal slits has a flat top) and the local visibility *V(x) = 2|C|/E*; the visibility of a frame is the envelope-weighted mean of *V(x)* within ±60 px of the centre. When several frames are repeated, *V* is computed on each frame and then averaged.
4. The slit separation is *d = λ f / (Λ p)*, with p = 4.8 µm.

Uncertainties: pixel noise measured from repeated frames (σ² = 0.25 + 0.47 I) and propagated by Monte Carlo; standard error of repeated frames; ±1° on the polarizer angles (effective variance); 1 % on the focal length; fit uncertainties scaled by √(χ²/ν) when χ²/ν > 1.
