"""Transcribe the paper's tables into CSV files (run once; the CSVs are committed).

Inputs, all under sources/ (not committed):
  <doi>.xml                         the article's JATS XML from Europe PMC (Tables 1-4)
  supp/molecules-4397905-supplementary.pdf   Supplementary Table S1 (PMC Open Access bucket zip)

Outputs:
  hempseed-fatty-acids.csv          Tables 1 and 3, every cell 'mean ± SD' split into '<col> mean' / '<col> SD'
                                    (printed text kept, so trailing zeros survive)
  hempseed-fatty-acids-tableS1.csv  Supplementary Table S1 (complete fatty-acid profile), same layout
  hempseed-fatty-acids-anova.csv    Tables 2 and 4 (three-way ANOVA p-values and partial eta squared)
"""
import csv
import re
from pathlib import Path

import fitz  # PyMuPDF
from lxml import etree

DOI = '10.3390--molecules31142480'
HERE = Path(__file__).resolve().parent
S1_COLUMNS = ['C14:0', 'C16:1 ω-7', 'C16:0', 'C20:4 ω-3', 'C18:2 ω-6', 'C18:3 ω-3', 'C18:1 ω-9', 'C18:1 ω-7',
              'C18:0', 'C20:1 ω-9', 'C20:0', 'C22:0', 'C23:0', 'C24:0']


def cells(tr):
    return [''.join(c.itertext()).strip() for c in tr]


def table_rows(tw):
    """(header, rows) with the Sample name carried down (the XML leaves it out on rows 2-4 of a sample)."""
    trs = list(tw.iter('tr'))
    hdr = cells(trs[0])
    rows, sample = [], None
    for tr in trs[1:]:
        c = cells(tr)
        if len(c) == len(hdr):
            sample, rest = c[0], c[1:]
        else:
            rest = c
        rows.append([sample] + rest)
    return hdr, rows


def split(cell):
    mean, sd = [x.strip() for x in cell.split('±')]
    return mean, sd


def main():
    tree = etree.parse(str(HERE / 'sources' / f'{DOI}.xml'))
    tabs = {tw.get('id')[-4:]: tw for tw in tree.iter('table-wrap')}
    h1, d1 = table_rows(tabs['t001'])
    h3, d3 = table_rows(tabs['t003'])
    assert len(d1) == len(d3) == 24
    cols = ['row', 'Sample', 'Extraction', 'Derivatisation']
    for tag, hdr in (('Table 1', h1), ('Table 3', h3)):
        for c in hdr[3:]:
            cols += [f'{tag} {c} mean', f'{tag} {c} SD']
    with open(HERE / 'hempseed-fatty-acids.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(cols)
        for i, (a, b) in enumerate(zip(d1, d3), start=1):
            assert a[:3] == b[:3]
            row = [i] + a[:3]
            for r in (a, b):
                for cell in r[3:]:
                    row += list(split(cell))
            w.writerow(row)
    print('wrote hempseed-fatty-acids.csv:', len(cols), 'columns, 24 rows')

    # Supplementary Table S1: the PDF text breaks each cell ('0.035±0\n.003'); rejoin and read cell by cell.
    pdf = fitz.open(str(HERE / 'sources' / 'supp' / 'molecules-4397905-supplementary.pdf'))
    text = ''.join(pdf[i].get_text() for i in (0, 1)).replace('\n', '')
    text = text.split('hempseed sample:')[0]            # drop the footnote ("nd - not detected")
    toks = re.findall(r'(\d+\.\d{3})±(\d\.\d{3})|\bnd\b', text)
    assert len(toks) == 24 * 14, len(toks)
    scols = ['row', 'Sample', 'Extraction', 'Derivatisation']
    for c in S1_COLUMNS:
        scols += [f'S1 {c} mean', f'S1 {c} SD']
    with open(HERE / 'hempseed-fatty-acids-tableS1.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(scols)
        for i, a in enumerate(d1):
            row = [i + 1] + a[:3]
            for m, s in toks[i * 14:(i + 1) * 14]:
                row += [m, s] if m else ['nd', 'nd']
            w.writerow(row)
    print('wrote hempseed-fatty-acids-tableS1.csv: 24 rows x 14 fatty acids')

    # Tables 2 and 4: '<0.001 (0.794)' = p-value (partial eta squared)
    with open(HERE / 'hempseed-fatty-acids-anova.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['Table', 'Factor', 'Variable', 'p-value', 'partial eta squared'])
        for key, name in (('t002', 'Table 2'), ('t004', 'Table 4')):
            hdr, rows = None, []
            trs = list(tabs[key].iter('tr'))
            hdr = cells(trs[0])
            for tr in trs[1:]:
                c = cells(tr)
                for var, cell in zip(hdr[1:], c[1:]):
                    m = re.match(r'^(<?[\d.]+)\s*\((<?[\d.]+)\)$', cell)
                    w.writerow([name, c[0], var, m.group(1), m.group(2)])
    print('wrote hempseed-fatty-acids-anova.csv')


if __name__ == '__main__':
    main()
