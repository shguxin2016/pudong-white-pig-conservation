# -*- coding: utf-8 -*-
"""Per-individual FROH / ROH segment statistics (paper section 3.3, Fig. 2 & Fig. 3 data).

Inputs (vendor deliverables, available from the authors on request):
  $RERUN_DIR/ROH分析/Froh.xlsx      -- 181 rows: ID, ROH.num, ROH.kb, Froh
  $RERUN_DIR/ROH分析/roh.hom        -- PLINK --homozyg segment list (1,113 rows)
  $MALEVSFEMALE                      -- 64 boars x 117 sows pairwise relatedness (col1 = boar ID)

Outputs:
  $OUT_DIR/froh_per_indiv.csv  -- rank, ID (PD+ear), FROH, sex
  $OUT_DIR/roh_segments.csv    -- CHR, KB (per-segment lengths)

Direct XML parsing of .xlsx (no openpyxl dependency). Ear-ID suffixes like
"5781_1" (chip duplicates) are stripped before matching.
"""
import csv, os, statistics, zipfile
from xml.etree.ElementTree import iterparse

BASE = os.environ.get("RERUN_DIR", "结果文件-康普森重跑数据")
MVF = os.environ.get("MALEVSFEMALE", os.path.join(BASE, "maleVSfemale.csv"))
OUT = os.environ.get("OUT_DIR", "results")
os.makedirs(OUT, exist_ok=True)
NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'


def dump_sheet(path):
    shared = []
    with zipfile.ZipFile(path) as z:
        if 'xl/sharedStrings.xml' in z.namelist():
            for _, el in iterparse(z.open('xl/sharedStrings.xml'), events=('end',)):
                if el.tag == NS + 'si':
                    shared.append(''.join(t.text or '' for t in el.iter(NS + 't')))
                    el.clear()
        sheet_target = None
        for name in z.namelist():
            if name.startswith('xl/worksheets/sheet') and name.endswith('.xml'):
                sheet_target = name
                break
        rows, cur = [], {}
        for _, el in iterparse(z.open(sheet_target), events=('end',)):
            if el.tag == NS + 'c':
                ref, t = el.get('r'), el.get('t')
                v = el.find(NS + 'v')
                if t == 'inlineStr':
                    is_el = el.find(NS + 'is')
                    val = ''.join(x.text or '' for x in is_el.iter(NS + 't')) if is_el is not None else ''
                elif v is None:
                    val = ''
                elif t == 's':
                    val = shared[int(v.text)]
                else:
                    val = v.text
                col = ''.join(c for c in ref if c.isalpha())
                idx = 0
                for ch in col:
                    idx = idx * 26 + (ord(ch) - 64)
                cur[idx - 1] = val
                el.clear()
            elif el.tag == NS + 'row':
                maxc = max(cur.keys()) + 1 if cur else 0
                rows.append([cur.get(i, '') for i in range(maxc)])
                cur = {}
    return rows


def pid(s):
    s = str(s).strip().upper()
    if s.startswith('PD'):
        s = s[2:]
    return s.split('_')[0]


# boar set from pairwise table (col1 = boar)
boars = set()
with open(MVF, encoding='utf-8-sig') as f:
    for i, row in enumerate(csv.reader(f)):
        if i and row and row[0].strip():
            boars.add(pid(row[0]))
print('boars:', len(boars))

# Froh.xlsx
rows = dump_sheet(os.path.join(BASE, 'ROH分析', 'Froh.xlsx'))
hdr = rows[0]
id_col = next(i for i, h in enumerate(hdr) if 'ID' in str(h).upper())
fr_col = next(i for i, h in enumerate(hdr) if 'FROH' in str(h).upper().replace('_', '').replace(' ', '') or '近交' in str(h))
recs = []
for r in rows[1:]:
    if len(r) <= max(id_col, fr_col) or not r[id_col]:
        continue
    try:
        recs.append((pid(r[id_col]), float(r[fr_col]), None))
    except ValueError:
        continue
recs = [(sid, fv, 'boar' if sid in boars else 'sow') for sid, fv, _ in recs]
recs.sort(key=lambda x: -x[1])
n_ge = lambda t: sum(1 for _, v, _ in recs if v >= t)
print('individuals:', len(recs), '>=0.0625:', n_ge(0.0625), '>=0.10:', n_ge(0.10), '>=0.03:', n_ge(0.03), 'zero-seg:', sum(1 for _, v, _ in recs if v == 0))
for sex in ('boar', 'sow'):
    vals = [v for _, v, s in recs if s == sex]
    print(sex, 'n=%d mean=%.5f median=%.5f max=%.4f' % (len(vals), statistics.mean(vals), statistics.median(vals), max(vals)))
print('all mean=%.5f median=%.5f max=%.4f' % (statistics.mean(v for _, v, _ in recs), statistics.median(v for _, v, _ in recs), max(v for _, v, _ in recs)))
with open(os.path.join(OUT, 'froh_per_indiv.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(['rank', 'ID', 'FROH', 'sex'])
    for i, (sid, fv, sex) in enumerate(recs, 1):
        w.writerow([i, 'PD' + sid, fv, sex])

# roh.hom segments (header row skipped; CHR=col4, KB=col9)
segs = []
with open(os.path.join(BASE, 'ROH分析', 'roh.hom')) as f:
    for line in f:
        t = line.split()
        if len(t) >= 9 and t[0] == '0' and t[2] == '-9.000':
            segs.append((t[3], float(t[8])))
kb = [k for _, k in segs]
print('segments:', len(segs), 'min=%.1f median=%.1f mean=%.1f max=%.1f total=%.1f' % (min(kb), statistics.median(kb), statistics.mean(kb), max(kb), sum(kb)))
perchr = {}
for c, _ in segs:
    perchr[c] = perchr.get(c, 0) + 1
print('per-chr:', dict(sorted(perchr.items(), key=lambda x: int(x[0]))))
with open(os.path.join(OUT, 'roh_segments.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(['CHR', 'KB'])
    for c, k in segs:
        w.writerow([c, k])
