"""Regenerate the standard deviations that equal seeded random.uniform() draws and compare them with the paper.

Plain Python (standard-library `random`) and NumPy only. Reads hempseed-fatty-acids.csv (Tables 1 and 3 as
printed), writes compare.csv, exits non-zero unless every claimed cell is reproduced at its printed
precision (three decimals).

Recipe: for each column, random.seed(42), then one random.uniform(lo, hi) per row, in the order the rows
are printed (row 1 = draw 0). Three columns are drawn this way (Table 1: C16:0, C18:2 ω-6, C18:3 ω-3).
The Table 3 ω-6 SD column is the Table 1 C18:2 ω-6 SD column; two of its 24 cells carry a different printed
value, so only 22 of them are claimed (see README, "Not explained").
"""
import csv
import random
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 24

# (column in the CSV, lo, hi) -- random.seed(42); [random.uniform(lo, hi) for _ in range(24)]
DRAWN = [
    ('Table 1 C16:0 SD', 0.03, 0.09),
    ('Table 1 C18:2 ω-6 SD', 0.10, 0.30),
    ('Table 1 C18:3 ω-3 SD', 0.01, 0.10),
]
# columns that reuse a drawn column; the rows listed are printed with a different value and are not claimed
COPIED = [('Table 3 ω-6 SD', 'Table 1 C18:2 ω-6 SD', {6, 20})]


def draw(lo, hi):
    random.seed(42)
    return np.array([random.uniform(lo, hi) for _ in range(N)])


def main():
    rows = list(csv.DictReader(open(HERE / 'hempseed-fatty-acids.csv', encoding='utf-8')))
    assert len(rows) == N
    gen = {c: draw(lo, hi) for c, lo, hi in DRAWN}
    for c, src, _ in COPIED:
        gen[c] = gen[src]
    skip = {c: s for c, _, s in COPIED}

    out = [{'row': r['row'], 'Sample': r['Sample'], 'Extraction': r['Extraction'],
            'Derivatisation': r['Derivatisation']} for r in rows]
    ok = n = bad = 0
    per_col = {}
    for c, g in gen.items():
        k_ok = k_n = 0
        for i, r in enumerate(rows):
            printed = r[c]
            pub, val = float(printed), float(g[i])
            d = pub - val
            out[i][f'{c}_published'] = printed
            out[i][f'{c}_generated'] = repr(val)
            out[i][f'{c}_diff'] = '0' if d == 0 else f'{d:.2e}'
            if int(r['row']) in skip.get(c, ()):
                continue                       # printed value differs from the Table 1 value; not claimed
            k_n += 1
            if f'{val:.3f}' == printed:        # the printed text is the generated value rounded to 3 decimals
                k_ok += 1
        per_col[c] = (k_ok, k_n)
        ok += k_ok
        n += k_n
    with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    for c, (k_ok, k_n) in per_col.items():
        print(f'{c}: {k_ok} of {k_n} claimed values reproduced')
    print(f'\n{ok} of {n} claimed values reproduced (Table 3 ω-6 SD rows 6 and 20 are listed in compare.csv but not claimed).')
    sys.exit(0 if ok == n else 1)


if __name__ == '__main__':
    main()
