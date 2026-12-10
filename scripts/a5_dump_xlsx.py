# -*- coding: utf-8 -*-
"""Dump Grel.xlsx (G matrix) and family_male.xlsx to CSV.
Direct XML parse (no openpyxl) to avoid KeyError pitfalls on this file family.
"""
import zipfile, re, sys, os
from xml.etree.ElementTree import iterparse

NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
RELNS = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'

def col_letters_to_idx(letters):
    n = 0
    for ch in letters:
        n = n * 26 + (ord(ch) - 64)
    return n - 1  # 0-based

def parse_sheet(path):
    """Return (sheet_names, {sheet_name: rows}) where rows = list of dicts col_idx->cell str."""
    z = zipfile.ZipFile(path)
    # shared strings
    shared = []
    if 'xl/sharedStrings.xml' in z.namelist():
        for ev, el in iterparse(z.open('xl/sharedStrings.xml'), events=('end',)):
            if el.tag == NS + 'si':
                txt = ''.join(t.text or '' for t in el.iter(NS + 't'))
                shared.append(txt)
                el.clear()
    # workbook sheet names in order
    sheet_names = []
    for ev, el in iterparse(z.open('xl/workbook.xml'), events=('end',)):
        if el.tag == NS + 'sheet':
            sheet_names.append(el.get('name'))
            el.clear()
    # sheet files in order (xl/worksheets/sheetN.xml sorted by number)
    sheet_files = sorted([n for n in z.namelist() if re.match(r'xl/worksheets/sheet\d+\.xml$', n)],
                         key=lambda s: int(re.search(r'(\d+)', s).group(1)))
    result = {}
    for name, fname in zip(sheet_names, sheet_files):
        rows = []  # list of (row_num, {col0: text})
        cur = {}
        cur_row = None
        for ev, el in iterparse(z.open(fname), events=('start', 'end')):
            if ev == 'start' and el.tag == NS + 'row':
                cur = {}
                cur_row = int(el.get('r', str(len(rows) + 1)))
            elif ev == 'end' and el.tag == NS + 'c':
                ref = el.get('r', '')
                m = re.match(r'([A-Z]+)', ref)
                ci = col_letters_to_idx(m.group(1)) if m else len(cur)
                t = el.get('t')
                val = ''
                v = el.find(NS + 'v')
                is_node = el.find(NS + 'is')
                if t == 's' and v is not None:
                    val = shared[int(v.text)]
                elif t == 'inlineStr' and is_node is not None:
                    val = ''.join(x.text or '' for x in is_node.iter(NS + 't'))
                elif v is not None:
                    val = v.text or ''
                cur[ci] = val
                el.clear()
            elif ev == 'end' and el.tag == NS + 'row':
                rows.append((cur_row, cur))
                cur = {}
        result[name] = rows
    return sheet_names, result

def rows_to_grid(rows):
    """Normalize sparse rows to a dense grid of strings."""
    maxc = 0
    for _, cur in rows:
        if cur:
            maxc = max(maxc, max(cur.keys()) + 1)
    grid = []
    for _, cur in rows:
        grid.append([cur.get(i, '') for i in range(maxc)])
    return grid

def main(base):
    outdir = os.environ.get("OUT_DIR", "results")
    os.makedirs(outdir, exist_ok=True)
    jobs = [
        (os.path.join(base, '保种分析报告附件', '3.保种分析结果', '3-3.亲缘关系分析', 'Grel.xlsx'),
         'Grel_matrix.csv'),
        (os.path.join(base, '保种分析报告附件', '3.保种分析结果', '3-5.家系构建', 'family_male.xlsx'),
         'family_male.csv'),
    ]
    for src, dst in jobs:
        sheet_names, sheets = parse_sheet(src)
        print(f'== {os.path.basename(src)} ==')
        print('sheets:', sheet_names)
        for sname in sheet_names:
            grid = rows_to_grid(sheets[sname])
            print(f'  sheet "{sname}": {len(grid)} rows x {max((len(r) for r in grid), default=0)} cols')
            print('  preview R1:', grid[0][:8] if grid else [])
            print('  preview R2:', grid[1][:8] if len(grid) > 1 else [])
            out = os.path.join(outdir, dst)
            with open(out, 'w', encoding='utf-8-sig', newline='') as f:
                for row in grid:
                    f.write(','.join('"%s"' % c.replace('"', '""') if ('"' in c or ',' in c) else c
                                     for c in row) + '\n')
            print('  -> saved', out)

if __name__ == '__main__':
    base = sys.argv[1] if len(sys.argv) > 1 else '保种分析报告'
    main(base)
