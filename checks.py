"""Consistency checks that need no random-number generator: recomputed summaries, derived columns, rounding patterns.

Reads only the committed CSVs (the paper's tables as printed). Run: python checks.py
"""
import csv
from pathlib import Path

import numpy as np
from scipy import stats

from replay import draw

HERE = Path(__file__).resolve().parent
T13 = list(csv.DictReader(open(HERE / 'hempseed-fatty-acids.csv', encoding='utf-8')))
S1 = list(csv.DictReader(open(HERE / 'hempseed-fatty-acids-tableS1.csv', encoding='utf-8')))
ANOVA = list(csv.DictReader(open(HERE / 'hempseed-fatty-acids-anova.csv', encoding='utf-8')))
N = 24


def col(rows, c):
    return np.array([0.0 if r[c] == 'nd' else float(r[c]) for r in rows])


def head(n, text):
    print(f'\n[{n}] {text}')


# ---------------------------------------------------------------------------------------------------------
head(1, 'Table 3 ω-6 column against Table 1 C18:2 ω-6 column')
m1, m3 = col(T13, 'Table 1 C18:2 ω-6 mean'), col(T13, 'Table 3 ω-6 mean')
s1, s3 = col(T13, 'Table 1 C18:2 ω-6 SD'), col(T13, 'Table 3 ω-6 SD')
print(f'  means equal in {int((m1 == m3).sum())} of {N} rows')
diff = [i for i in range(N) if s1[i] != s3[i]]
print(f'  SDs equal in {N - len(diff)} of {N} rows; different in rows {[i + 1 for i in diff]}')
for i in diff:
    where = [j + 1 for j in range(N) if s1[j] == s3[i]]
    print(f'  row {i + 1} ({T13[i]["Sample"]} {T13[i]["Extraction"]} {T13[i]["Derivatisation"]}): Table 1 prints {s1[i]:.3f}, '
          f'Table 3 prints {s3[i]:.3f}; Table 1 prints {s3[i]:.3f} in row(s) {where}')

# ---------------------------------------------------------------------------------------------------------
head(2, 'Table 3 sums of fatty-acid SDs against Supplementary Table S1 (rounded inputs)')
GROUPS = {'SFA': ['C14:0', 'C16:0', 'C18:0', 'C20:0', 'C22:0', 'C23:0', 'C24:0'],
          'MUFA': ['C16:1 ω-7', 'C18:1 ω-9', 'C18:1 ω-7', 'C20:1 ω-9'],
          'PUFA': ['C20:4 ω-3', 'C18:2 ω-6', 'C18:3 ω-3'],
          'ω-3': ['C20:4 ω-3', 'C18:3 ω-3']}
for g, comps in GROUPS.items():
    for what in ('SD', 'mean'):
        total = sum(col(S1, f'S1 {c} {what}') for c in comps)
        printed = col(T13, f'Table 3 {g} {what}')
        tol = 0.0005 * (len(comps) + 1)          # each rounded input is within half a unit of the third decimal
        dd = np.abs(printed - total)
        print(f'  {g} {what}: {int((dd <= tol).sum())} of {N} rows within {tol:.4f} of the sum of {len(comps)} components; '
              f'largest difference {dd.max():.3f}')

# ---------------------------------------------------------------------------------------------------------
head(3, 'PUFA and ω-3 SDs with the generated (unrounded) C18:2 and C18:3 SDs, leaving C20:4 ω-3 as the unknown')
g2, g3 = draw(0.10, 0.30), draw(0.01, 0.10)
c20 = col(S1, 'S1 C20:4 ω-3 SD')
for g, extra in (('PUFA', g2 + g3), ('ω-3', g3)):
    printed = col(T13, f'Table 3 {g} SD')
    need_lo, need_hi = printed - 0.0005 - extra, printed + 0.0005 - extra     # what C20:4 must be for the sum to print
    okc = (need_lo <= c20 + 0.0005) & (c20 - 0.0005 <= need_hi)
    print(f'  {g} SD: the printed S1 C20:4 ω-3 SD can complete the sum in {int(okc.sum())} of {N} rows '
          f'(C20:4 ω-3 SD itself is not reproduced; see 8)')

# ---------------------------------------------------------------------------------------------------------
head(4, 'SD columns that are arithmetic progressions in the row number (not random draws)')
for c, lo, hi, rows, pre in (('C18:0', 0.012, 0.048, T13, 'Table 1'), ('C18:1 ω-9', 0.015, 0.095, T13, 'Table 1')):
    y = col(rows, f'{pre} {c} SD')
    g = np.linspace(lo, hi, N)
    n_eq = sum(f'{a:.3f}' == r[f'{pre} {c} SD'] for a, r in zip(g, rows))
    print(f'  {pre} {c} SD = round(linspace({lo}, {hi}, 24), 3) in {n_eq} of {N} rows')
y = col(S1, 'S1 C18:1 ω-7 SD')
b, a = np.polyfit(np.arange(N), y, 1)
print(f'  S1 C18:1 ω-7 SD: straight line in the row number, {a:.4f} + {b:.5f} * (row - 1), largest residual '
      f'{np.abs(y - (a + b * np.arange(N))).max():.5f} (not exact at the printed precision)')

# ---------------------------------------------------------------------------------------------------------
head(5, 'Range of each drawn SD column, and its correlation with the same row\'s mean')
for c, lo, hi in (('C16:0', 0.03, 0.09), ('C18:2 ω-6', 0.10, 0.30), ('C18:3 ω-3', 0.01, 0.10)):
    y, m = col(T13, f'Table 1 {c} SD'), col(T13, f'Table 1 {c} mean')
    print(f'  {c}: SD from {y.min():.3f} to {y.max():.3f} (uniform range [{lo}, {hi})); correlation of SD with mean {np.corrcoef(y, m)[0, 1]:+.2f}')

# ---------------------------------------------------------------------------------------------------------
head(6, 'Ratio means in Table 3 recomputed from the printed means')
P, S = col(T13, 'Table 3 PUFA mean'), col(T13, 'Table 3 SFA mean')
print(f'  PUFA/SFA: largest |printed - PUFA/SFA| = {np.abs(col(T13, "Table 3 PUFA/SFA mean") - P / S).max():.4f}')
w6, w3 = col(T13, 'Table 3 ω-6 mean'), col(T13, 'Table 3 ω-3 mean')
print(f'  ω-6/ω-3: largest |printed - ω-6/ω-3| = {np.abs(col(T13, "Table 3 ω-6/ω-3 mean") - w6 / w3).max():.4f}')

# ---------------------------------------------------------------------------------------------------------
head(7, 'Three-way ANOVA (Tables 2 and 4) recomputed from the printed means and SDs (n = 3 per cell, balanced)')
SAMP = np.array([['HSL', 'HSS', 'HAS', 'HST', 'HSLV585', 'HSLV300'].index(r['Sample']) for r in T13])
EXT = np.array([r['Extraction'] == 'MV' for r in T13]).astype(int)
DER = np.array([r['Derivatisation'] == 'A' for r in T13]).astype(int)
EFFECTS = ['Sample', 'Extraction', 'Derivatisation', 'Sample × Extraction', 'Sample × Derivatisation',
           'Extraction × Derivatisation', 'Sample × Extraction × Derivatisation']


def anova(m, s, n=3):
    gm = m.mean()
    sse, dfe = ((n - 1) * s ** 2).sum(), N * (n - 1)

    def ss(fs):
        tot = 0.0
        for k in set(zip(*fs)):
            sel = np.all([f == v for f, v in zip(fs, k)], axis=0)
            tot += sel.sum() * n * (m[sel].mean() - gm) ** 2
        return tot
    A, B, C = SAMP, EXT, DER
    sA, sB, sC = ss([A]), ss([B]), ss([C])
    sAB, sAC, sBC = ss([A, B]) - sA - sB, ss([A, C]) - sA - sC, ss([B, C]) - sB - sC
    sABC = ss([A, B, C]) - sA - sB - sC - sAB - sAC - sBC
    parts = [(sA, 5), (sB, 1), (sC, 1), (sAB, 5), (sAC, 5), (sBC, 1), (sABC, 5)]
    return [(stats.f.sf((x / d) / (sse / dfe), d, dfe), x / (x + sse)) for x, d in parts]


def printed(table, var):
    out = {}
    for r in ANOVA:
        if r['Table'] == table and r['Variable'] == var:
            out[r['Factor']] = (r['p-value'], r['partial eta squared'])
    return out


def num(t):
    return 0.0 if t.startswith('<') else float(t)


tot_ok = tot = 0
worst = []
variables = ([('Table 2', c, S1, f'S1 {c}') for c in
              ['C14:0', 'C16:1 ω-7', 'C16:0', 'C20:4 ω-3', 'C18:2 ω-6', 'C18:3 ω-3', 'C18:1 ω-9', 'C18:1 ω-7', 'C18:0',
               'C20:1 ω-9', 'C20:0', 'C22:0', 'C24:0']] +
             [('Table 4', c, T13, f'Table 3 {c}') for c in
              ['SFA', 'MUFA', 'PUFA', 'PUFA/SFA', 'ω-3', 'ω-6', 'ω-6/ω-3', 'AI', 'TI', 'h/H']])
for table, var, rows, key in variables:
    res = anova(col(rows, f'{key} mean'), col(rows, f'{key} SD'))
    pr = printed(table, var)
    n_eta = 0
    for eff, (p, eta) in zip(EFFECTS, res):
        pp, ee = pr[eff]
        n_eta += abs(eta - num(ee)) <= 0.01
        worst.append((abs(eta - num(ee)), table, var, eff, ee, f'{eta:.3f}', pp, f'{p:.3f}'))
        tot_ok += abs(eta - num(ee)) <= 0.01
        tot += 1
    print(f'  {table} {var:10s}: {n_eta} of 7 partial eta squared values within 0.01 of the printed ones')
print(f'  all: {tot_ok} of {tot} partial eta squared values within 0.01')
print('  largest differences (printed eta, recomputed eta, printed p, recomputed p):')
for w in sorted(worst, reverse=True)[:6]:
    print(f'    {w[1]} {w[2]} / {w[3]}: eta {w[4]} vs {w[5]}, p {w[6]} vs {w[7]}')

# ---------------------------------------------------------------------------------------------------------
head(8, 'Small-component SDs in Table S1 that follow the draws without matching them')
u = draw(0.0, 1.0)
for c in ('C14:0', 'C20:4 ω-3', 'C16:1 ω-7', 'C20:1 ω-9', 'C20:0', 'C22:0', 'C24:0'):
    y = col(S1, f'S1 {c} SD')
    X = np.c_[np.ones(N), u]
    co, *_ = np.linalg.lstsq(X, y, rcond=None)
    print(f'  {c:10s}: correlation with the seed-42 draws {np.corrcoef(y, u)[0, 1]:+.2f}; best straight line '
          f'{co[0]:.4f} + {co[1]:.4f} u leaves residuals up to {np.abs(y - X @ co).max():.4f} '
          f'({np.abs(y - X @ co).max() / 0.0005:.1f} half-units of the printed digit)')

# ---------------------------------------------------------------------------------------------------------
head(9, 'Table 3 SD columns against the seed-42 draws (correlation over the 24 rows)')
for c in ['SFA', 'MUFA', 'PUFA', 'PUFA/SFA', 'ω-3', 'ω-6', 'ω-6/ω-3', 'AI', 'TI', 'h/H']:
    y = col(T13, f'Table 3 {c} SD')
    print(f'  {c:8s}: r = {np.corrcoef(y, u)[0, 1]:+.2f}')
