# Reproducing data in "Method-Dependent Variability in Hempseed Lipidomics: Combined Influence of Extraction, Derivatisation, and Genotype on Fatty Acid Composition and Stability" with a random number generator

**Summary**

- 94 standard deviations (the "± SD" parts) printed in Table 1 (three columns, 24 rows each) and Table 3 (one column, 22 rows) equal the output of Python's `random.uniform()` after `random.seed(42)`, to the three decimals printed.
- Each column is `random.seed(42)` followed by 24 `random.uniform(low, high)` calls, one per table row in printed order: C16:0 `uniform(0.03, 0.09)`, C18:2 ω-6 `uniform(0.10, 0.30)`, C18:3 ω-3 `uniform(0.01, 0.10)`. The Table 3 ω-6 column repeats the Table 1 C18:2 ω-6 column.
- The paper presents the values as the SDs of triplicate GC–MS measurements ("Values are expressed as mean ± standard deviation (SD) (n = 3)"). It does not mention simulated or random values. The means in the same cells do not match any generator.
- Supporting: two further SD columns are exact arithmetic progressions, and the Table 3 SDs of SFA, MUFA, PUFA and ω-3 are sums of component SDs, one of which lies in the supplementary table.

## Paper

Doris Floares (Oarga), Iuliana Popescu, Diana Obistioiu, Anca Hulea, Adina Berbecea, Isidora Radulov. "Method-Dependent Variability in Hempseed Lipidomics: Combined Influence of Extraction, Derivatisation, and Genotype on Fatty Acid Composition and Stability". *Molecules* 2026, 31(14), 2480.
DOI: [10.3390/molecules31142480](https://doi.org/10.3390/molecules31142480) · Europe PMC: [PMC13414230](https://europepmc.org/article/PMC/PMC13414230)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Tables

Table 1 ("Major fatty acid composition (% total fatty acids) of hempseed samples under different extraction methods and derivatisation conditions.") and Table 3 ("Nutritional and atherogenicity-related lipid indices of hempseed samples as affected by extraction technique and derivatisation method.") each have 24 rows: six hempseed samples × two extractions (Soxhlet SH, microwave MV) × two derivatisations (basic B, acidic A). Every cell reads `mean ± SD`. The footnotes say: "Values are expressed as mean ± standard deviation (SD) (n = 3) as a percentage of total fatty acids." (Table 1) and "Data are presented as mean ± standard deviation (SD) (n = 3)." (Table 3).

- Section 3.7 (Statistical Analyses): "All experimental analyses, including oil extraction, fatty acid determination, and oxidative stability measurements, were performed in triplicate (n = 3). Data are presented as mean ± standard deviation (SD), and statistical analyses were conducted using the values obtained from the three independent replicates."
- Section 3.3: "The extracted oil was prepared in triplicate and stored in coloured glass vials at 4 °C."
- Data Availability Statement: "The original contributions presented in the study are included in the article. Further inquiries can be directed to the corresponding author."
- Section 2.2 points to Supplementary Table S1 for the complete fatty-acid profile ("In contrast, the complete fatty acid profile is provided in Supplementary Table S1."). S1 (a PDF in the open-access supplement) repeats the Table 1 values for five fatty acids and adds nine more `mean ± SD` columns.

I found no sentence in the article that calls these values simulated, random, illustrative or synthetic.

## Finding

This is the program that produces every claimed value (it prints the four columns):

```python
import random

ROWS = 24   # Tables 1 and 3: six samples x two extractions (SH, MV) x two derivatisations (B, A)


def sd_column(low, high):
    random.seed(42)
    return [random.uniform(low, high) for _ in range(ROWS)]


sd_c16_0 = sd_column(0.03, 0.09)    # Table 1, C16:0 ± SD
sd_c18_2 = sd_column(0.10, 0.30)    # Table 1, C18:2 ω-6 ± SD
sd_c18_3 = sd_column(0.01, 0.10)    # Table 1, C18:3 ω-3 ± SD
sd_omega6 = sd_c18_2                # Table 3, ω-6 ± SD (22 of its 24 rows)

print("row  C16:0  C18:2 ω-6  C18:3 ω-3  Table 3 ω-6")
for i in range(ROWS):
    print(f"{i + 1:3d}  {sd_c16_0[i]:.3f}  {sd_c18_2[i]:.3f}  {sd_c18_3[i]:.3f}  {sd_omega6[i]:.3f}")
```

- **Ranges.** The generator is Python's standard `random` module (seed 42); each column reseeds it, so all three columns use the same 24 draws, scaled differently. Rounded to three decimals, each draw is the printed SD.
- **Stream positions.** Draws 0–23 for every column, row 1 = draw 0.
- **Derived columns.** The Table 3 ω-6 SD column is the Table 1 C18:2 ω-6 column (unrounded values give the same printed digits). It reproduces in 22 of 24 rows; rows 6 and 20 print other values (see "Not explained").
- **Not stated in the paper.** The paper does not say that these SDs were generated or simulated.
- **Not independent.** The Table 3 ω-6 cells repeat Table 1, so the evidence is the three drawn columns (72 cells); the 22 Table 3 cells are counted because they equal the same generated values.

Run `python replay.py`. It rebuilds the columns, writes `compare.csv` and ends with:

```
94 of 94 claimed values reproduced (Table 3 ω-6 SD rows 6 and 20 are listed in compare.csv but not claimed).
```

## Published vs generated values

Rows 1–6 and 19–24 of the four columns (`compare.csv` has all 24 rows and the unrounded generated values). `*` marks the two cells that are not reproduced.

<table>
<tr><th rowspan="2">row</th><th rowspan="2">sample, extraction, derivatisation</th><th colspan="2">T1 C16:0 ± SD</th><th colspan="2">T1 C18:2 ω-6 ± SD</th><th colspan="2">T1 C18:3 ω-3 ± SD</th><th colspan="2">T3 ω-6 ± SD</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>HSL SH B</td><td>0.068</td><td>0.068</td><td>0.228</td><td>0.228</td><td>0.068</td><td>0.068</td><td>0.228</td><td>0.228</td></tr>
<tr><td>2</td><td>HSL SH A</td><td>0.032</td><td>0.032</td><td>0.105</td><td>0.105</td><td>0.012</td><td>0.012</td><td>0.105</td><td>0.105</td></tr>
<tr><td>3</td><td>HSL MV B</td><td>0.047</td><td>0.047</td><td>0.155</td><td>0.155</td><td>0.035</td><td>0.035</td><td>0.155</td><td>0.155</td></tr>
<tr><td>4</td><td>HSL MV A</td><td>0.043</td><td>0.043</td><td>0.145</td><td>0.145</td><td>0.030</td><td>0.030</td><td>0.145</td><td>0.145</td></tr>
<tr><td>5</td><td>HSS SH B</td><td>0.074</td><td>0.074</td><td>0.247</td><td>0.247</td><td>0.076</td><td>0.076</td><td>0.247</td><td>0.247</td></tr>
<tr><td>6</td><td>HSS SH A</td><td>0.071</td><td>0.071</td><td>0.235</td><td>0.235</td><td>0.071</td><td>0.071</td><td>0.262</td><td>0.235 *</td></tr>
<tr><td>19</td><td>HSLV585 MV B</td><td>0.079</td><td>0.079</td><td>0.262</td><td>0.262</td><td>0.083</td><td>0.083</td><td>0.262</td><td>0.262</td></tr>
<tr><td>20</td><td>HSLV585 MV A</td><td>0.030</td><td>0.030</td><td>0.101</td><td>0.101</td><td>0.011</td><td>0.011</td><td>0.240</td><td>0.101 *</td></tr>
<tr><td>21</td><td>HSLV300 SH B</td><td>0.078</td><td>0.078</td><td>0.261</td><td>0.261</td><td>0.083</td><td>0.083</td><td>0.261</td><td>0.261</td></tr>
<tr><td>22</td><td>HSLV300 SH A</td><td>0.072</td><td>0.072</td><td>0.240</td><td>0.240</td><td>0.073</td><td>0.073</td><td>0.240</td><td>0.240</td></tr>
<tr><td>23</td><td>HSLV300 MV B</td><td>0.050</td><td>0.050</td><td>0.168</td><td>0.168</td><td>0.041</td><td>0.041</td><td>0.168</td><td>0.168</td></tr>
<tr><td>24</td><td>HSLV300 MV A</td><td>0.039</td><td>0.039</td><td>0.131</td><td>0.131</td><td>0.024</td><td>0.024</td><td>0.131</td><td>0.131</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Table 3 ω-6 against Table 1 C18:2 ω-6.** The means are equal in 24 of 24 rows, the SDs in 22. The two other cells carry values that Table 1 prints in other rows: Table 3 row 6 prints 0.262 (Table 1 row 6: 0.235; Table 1 prints 0.262 in row 19) and row 20 prints 0.240 (Table 1 row 20: 0.101; Table 1 prints 0.240 in row 22).
2. **Sums of component SDs.** In Table 3 the SD of SFA, MUFA, PUFA and ω-3 equals the sum of the component SDs of Supplementary Table S1 (rounded inputs): 24/24, 24/24, 23/24 and 23/24 rows within the rounding allowance. The means follow the same sums, except SFA (18/24).
3. **With generated inputs.** Using the unrounded generated C18:2 and C18:3 SDs, the printed S1 C20:4 ω-3 SD can complete the PUFA SD in 23 of 24 rows and the ω-3 SD in 23 of 24.
4. **Arithmetic progressions.** Table 1 C18:0 SD equals `round(linspace(0.012, 0.048, 24), 3)` and Table 1 C18:1 ω-9 SD equals `round(linspace(0.015, 0.095, 24), 3)` in 24 of 24 rows. S1 C18:1 ω-7 SD is a straight line in the row number (largest residual 0.00062, not exact at the printed precision).
5. **SDs do not follow the means.** The drawn SDs span their uniform ranges (C16:0 0.030–0.084, C18:2 ω-6 0.101–0.278, C18:3 ω-3 0.011–0.090); their correlations with the same row's mean are −0.33, +0.20 and +0.19.
6. **Ratio means.** Table 3 PUFA/SFA and ω-6/ω-3 means equal the ratios of the printed means to within 0.0008 and 0.0005.
7. **ANOVA from the printed summaries.** A balanced three-way ANOVA recomputed from each row's mean and SD (n = 3 per cell) gives partial η² within 0.01 of the printed Table 2 and 4 value in 44 of 161 cases. C16:0 (6 of 7) and h/H (6 of 7) agree best. Largest gaps: Table 2, C18:3 ω-3, derivatisation, printed p = 0.116 and η²p = 0.051, recomputed p < 0.001 and η²p = 0.826. The recomputation assumes the SDs are sample SDs of three replicates.

## Not explained

- **Table 3 ω-6 SD, rows 6 and 20** (HSS SH A and HSLV585 MV A): printed values differ from the Table 1 C18:2 ω-6 values (observation 1).
- **Table 3 SDs of SFA, MUFA, PUFA and ω-3.** They are sums of component SDs, but the components C14:0, C20:4 ω-3, C16:1 ω-7, C20:1 ω-9, C20:0, C22:0 and C24:0 (Table S1) are not reproduced by any seed-42 line: the best straight line in the draws leaves residuals of 1.5 to 6.1 half-units of the printed digit (C14:0 and C20:4 ω-3 correlate +0.92 and +0.95 with the draws). The sums are therefore not claimed as reproduced.
- **Table 3 SDs of PUFA/SFA, ω-6/ω-3, AI, TI and h/H** are not reproduced. Their correlation with the draws ranges from +0.22 to +0.92 (observation 9 in `checks.py`); I did not identify the formula.
- **Means.** No mean column (Tables 1 and 3, or S1) matches a generator. A screen of all 58 mean and SD columns (`screen/summary.txt`) matched only SD columns, all seed-42 `random.uniform` streams.
- **Table 1 C18:0 and C18:1 ω-9 SDs** are progressions, not draws; how they were obtained is unknown.
- **The ANOVA mismatch** (observation 7) has possible innocent explanations (an analysis of the replicate-level data, a different design) that I cannot check.

## Open checks

- Whether an earlier version of this work (thesis, preprint or conference paper by the first author) exists with the same tables was not searched.
- The replicate-level GC–MS data are not in the article or its supplement; the authors could clarify how the SDs were calculated.
- Figure 2 (oil content) and Figure 5 (induction periods) plot values that were not transcribed here.
- No related reproduction repository was compared through GitHub (not reachable from here); the local author lists show no overlap with other flagged papers.

## Technical notes

Python's `random.random()` is the Mersenne Twister (MT19937); `random.uniform(a, b)` returns `a + (b - a) * random()`. `random.seed(42)` seeds by integer. The generated replay kit ("Generator details" below) was fitted to the article PDF's text, where trailing zeros had been lost. Its blocks are F2B1 = Table 1 C16:0 SD, F1B2 = Table 3 ω-6 SD (rows 7-19 only), F1B1 = Table 3 ω-3 SD and F1B3 = Table 3 PUFA SD; the last two use fitted, non-round constants and are the sums discussed under "Not explained", so they are not claimed here. The kit reproduces 61 of its 70 values; this repository reads Tables 1 and 3 from the article XML at full precision, adds the Table 1 C18:2 ω-6 and C18:3 ω-3 SD columns and the rest of the Table 3 ω-6 column, and reproduces 94 of 94 claimed values.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access article-PDF screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13414230.1/PMC13414230.1.pdf [page 10], column 'p10 col@x341 y181' | `random.seed(42)`, then 24 × `0.021053396452014976 + 0.09785858652441397 * random.random()` | — | 0–23 | 19 of 24 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13414230.1/PMC13414230.1.pdf [page 10], column 'p10 col@x381 y181' | `random.seed(42)`, then 19 × `0.1 + 0.2 * random.random()` | — | 6–18 | 13 of 13 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13414230.1/PMC13414230.1.pdf [page 10], column 'p10 col@x261 y181' | `random.seed(42)`, then 10 × `0.1209003479202289 + 0.29792218951840516 * random.random()` | — | 0–9 | 5 of 9 |
| F2B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13414230.1/PMC13414230.1.pdf [page 6], column 'p6 col@x259 y170' | `random.seed(42)`, then 24 × `0.03 + 0.06 * random.random()` | — | 0–23 | 24 of 24 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `hempseed-fatty-acids.csv` | Tables 1 and 3 as printed, `mean` and `SD` split |
| `hempseed-fatty-acids-tableS1.csv` | Supplementary Table S1 as printed |
| `hempseed-fatty-acids-anova.csv` | Tables 2 and 4 (p-values, partial η²) |
| `transcribe_tables.py` | builds the three CSVs from the article XML and the supplement (needs `sources/`) |
| `replay.py` | regenerates the columns, writes `compare.csv`, exits non-zero on any mismatch |
| `compare.csv` | published, generated (exact) and difference for each cell |
| `checks.py` | the supporting observations above |
| `screen/` | the 58 mean and SD columns screened against every generator (`all_columns.csv`) and the result (`summary.txt`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding statement). "The publication of the present paper was supported by the University of Life Sciences “King Mihai I” Timisoara."
