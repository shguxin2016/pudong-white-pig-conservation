# -*- coding: utf-8 -*-
"""build_suppl_tables.py — 电子补充材料 附表 S1–S4 生成（重跑口径）。

输入（检测方交付文件，可向作者索取；不在本仓库内）：
  $RERUN_DIR/ROH分析/Froh.xlsx   ID / ROH.num / ROH.kb / Froh（181 头，zip 直读，绕开 openpyxl 兼容问题）
  $MALEVSFEMALE                  Male, Female, Grelation（64 公 × 117 母 = 7,488 对）
  $FAMILY_MALE                   行 = 家系N，其后各列 = 关联公猪耳号（17 家系 / 166 头次）
输出：
  $OUT  xlsx，4 个 sheet：
    S1_样本信息与FROH          181 头（ROH.num/ROH.kb/Froh 与检测方交付列同源）
    S2_家系归系名单            181 头（公猪 = family_male；母猪 = 与家系成员亲缘 ≥0.1 口径）
    S3_公母选配速查表          7,488 对亲缘系数 + 选配建议（<0.05 可选 / 0.05~0.1 慎用 / ≥0.1 回避）
    S4_公猪归属家系与可配母猪数 64 头（三档阈值 0.05/0.1/0.15 逐对复算）
可选：$COMPARE_XLSX  给定已投稿/旧版 xlsx 时逐 sheet 按行集合比对并报告差异（不复写）。
断言（与论文 3.3/4.3 一致）：FROH 均值 0.00348、最大 0.0562、≥0.0625 0 头、≥0.03 3 头；
三档最少 79/94/104；公猪头次 166、交叉 54、独家 10；7,488 对全覆盖。
"""
import csv, math, os, re, statistics, zipfile
from xml.etree.ElementTree import iterparse

import openpyxl
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter

BASE = os.environ.get("RERUN_DIR", "结果文件-康普森重跑数据")
MVF = os.environ.get("MALEVSFEMALE", os.path.join(BASE, "maleVSfemale.csv"))
FAM = os.environ.get("FAMILY_MALE", "family_male.csv")
OUT = os.environ.get("OUT", "suppl_tables_S1-S4.xlsx")
CMP = os.environ.get("COMPARE_XLSX", "")

NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'


def r4(x):
    """四舍五入到 4 位小数（Excel 口径，避免 Python 银行家舍入）。"""
    return math.floor(abs(x) * 10000 + 0.5) / 10000 * (1 if x >= 0 else -1)


def ear(x):
    s = str(x).strip().upper().replace('PD', '')
    return s.split('_')[0]


def dump_sheet(path):
    """xlsx 直读（sharedStrings + sheet1.xml），返回二维表。"""
    shared = []
    with zipfile.ZipFile(path) as z:
        if 'xl/sharedStrings.xml' in z.namelist():
            for _, el in iterparse(z.open('xl/sharedStrings.xml'), events=('end',)):
                if el.tag == NS + 'si':
                    shared.append(''.join(t.text or '' for t in el.iter(NS + 't'))); el.clear()
        target = next(n for n in z.namelist() if n.startswith('xl/worksheets/sheet') and n.endswith('.xml'))
        rows, cur = [], {}
        for _, el in iterparse(z.open(target), events=('end',)):
            if el.tag == NS + 'c':
                ref, t = el.get('r'), el.get('t')
                v = el.find(NS + 'v')
                if v is None:
                    val = ''
                elif t == 's':
                    val = shared[int(v.text)]
                else:
                    val = v.text
                col = ''.join(c for c in ref if c.isalpha())
                idx = 0
                for ch in col:
                    idx = idx * 26 + ord(ch) - 64
                cur[idx - 1] = val
                el.clear()
            elif el.tag == NS + 'row':
                rows.append([cur.get(i, '') for i in range(max(cur) + 1)]); cur = {}
    return rows


# ---------- 源数据 ----------
fx = {}
for r in dump_sheet(os.path.join(BASE, 'ROH分析', 'Froh.xlsx'))[1:]:
    if len(r) <= 3 or not r[0]:
        continue
    fx[ear(r[0])] = (int(float(r[1])), float(r[2]), float(r[3]))
assert len(fx) == 181, f'Froh.xlsx 应有 181 头，实得 {len(fx)}'

pairs = []
with open(MVF, encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        pairs.append((ear(row['Male']), ear(row['Female']), float(row['Grelation'])))
boars = sorted({b for b, _, _ in pairs})
sows = sorted({s for _, s, _ in pairs})
assert len(pairs) == 7488 and len(boars) == 64 and len(sows) == 117, (len(pairs), len(boars), len(sows))

fam = {}
with open(FAM, encoding='utf-8-sig') as f:
    for r in csv.reader(f):
        if not r or not r[0]:
            continue
        m = re.match(r'家系(\d+)', str(r[0]))
        if not m:
            continue
        for cell in r[1:]:
            if cell and str(cell).strip():
                fam.setdefault(ear(cell), set()).add(int(m.group(1)))
assert len(fam) == 64 and sum(len(v) for v in fam.values()) == 166, (len(fam), sum(len(v) for v in fam.values()))

by_boar = {}
for b, s, g in pairs:
    by_boar.setdefault(b, []).append((s, g))


def counts(b):
    vs = [g for _, g in by_boar[b]]
    return (sum(1 for v in vs if v < 0.05), sum(1 for v in vs if v < 0.1), sum(1 for v in vs if v < 0.15))


# ---------- 断言（与论文一致） ----------
vals = [fx[e][2] for e in fx]
assert abs(statistics.mean(vals) - 0.00348) < 5e-5, statistics.mean(vals)
assert abs(max(vals) - 0.0562) < 5e-5, max(vals)
assert sum(1 for v in vals if v >= 0.0625) == 0
assert sum(1 for v in vals if v >= 0.03) == 3
mins = [min(counts(b)[i] for b in boars) for i in range(3)]
assert mins == [79, 94, 104], mins
nc = sum(1 for b in boars if len(fam.get(b, ())) >= 2)
assert nc == 54, nc
print(f'断言通过：FROH {statistics.mean(vals):.5f}/{max(vals)}/0·3 头；三档最少 {mins}；交叉 {nc}')

# ---------- 组表 ----------
def sex_cn(e):
    return '公' if e in fam else ('母' if e in sows else '?')

def grade(v):
    return '高（≥0.0625）' if v >= 0.0625 else ('中（0.03~0.0625）' if v >= 0.03 else '低（<0.03）')

s1 = [[f'PD{e}', e, sex_cn(e), fx[e][0], round(fx[e][1], 2), round(fx[e][2], 4), grade(fx[e][2])]
      for e in sorted(fx, key=lambda x: (-fx[x][2], x))]

s2, s3, s4 = [], [], []

# 母猪关联家系：与某家系成员（公猪）亲缘 ≥0.1 即关联该家系
sow_fams = {}
for b, s, g in pairs:
    if g >= 0.1:
        for f in fam.get(b, ()):
            sow_fams.setdefault(s, set()).add(f)

for b in boars:
    fs = sorted(fam[b])
    s4.append([f'PD{b}', len(fs), '、'.join(str(x) for x in fs), *counts(b)])
for e in sorted(fx, key=lambda x: int(re.sub(r'\D', '', x) or 0)):
    if e in fam:
        fs = sorted(fam[e])
    else:
        fs = sorted(sow_fams.get(e, ()))
    s2.append([f'PD{e}', e, '公' if e in fam else '母', '、'.join(f'家系{x}' for x in fs) if fs else '—',
               len(fs), '是' if len(fs) >= 2 else '否'])
for b, s, g in pairs:
    s3.append([b, s, r4(g), '可选' if r4(g) < 0.05 else ('慎用' if r4(g) < 0.1 else '回避')])

# ---------- 写盘 ----------
wb = openpyxl.Workbook()
thin = Side(style='thin', color='999999')
border = Border(left=thin, right=thin, top=thin, bottom=thin)
hfont = Font(name='宋体', size=10, bold=True)
cfont = Font(name='宋体', size=10)


def add(name, header, data, widths):
    ws = wb.create_sheet(name)
    ws.append(header)
    for r in data:
        ws.append(list(r))
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = w
    for c in ws[1]:
        c.font = hfont; c.alignment = Alignment(horizontal='center'); c.border = border
    for row in ws.iter_rows(min_row=2):
        for c in row:
            c.font = cfont; c.alignment = Alignment(horizontal='center'); c.border = border
    ws.freeze_panes = 'A2'


add('S1_样本信息与FROH', ['样本编号', '耳号', '性别', 'ROH片段数', 'ROH总长度（kb）', 'FROH', '近交等级'], s1,
    [12, 10, 8, 12, 18, 10, 18])
add('S2_家系归系名单', ['样本编号', '耳号', '性别', '家系', '涉及家系数', '是否交叉家系'], s2, [12, 10, 8, 30, 12, 12])
add('S3_公母选配速查表', ['公猪耳号', '母猪耳号', '亲缘系数', '配种建议'], s3, [10, 10, 12, 10])
add('S4_公猪归属家系与可配母猪数', ['公猪', '归属家系数', '归属家系',
    '可配母猪数(r<0.05)', '可配母猪数(r<0.1)', '可配母猪数(r<0.15)'], s4, [10, 12, 26, 16, 16, 16])
if 'Sheet' in wb.sheetnames:
    del wb['Sheet']
wb.save(OUT)
print(f'已写出：{OUT}（S1 {len(s1)} 行 / S2 {len(s2)} 行 / S3 {len(s3)} 行 / S4 {len(s4)} 行）')

# ---------- 可选：与已投稿表按行集合比对 ----------
if CMP:
    ref = {ws.title: [tuple(r) for r in ws.iter_rows(values_only=True)] for ws in openpyxl.load_workbook(CMP, read_only=True).worksheets}
    mine = {ws.title: [tuple(r) for r in ws.iter_rows(values_only=True)] for ws in openpyxl.load_workbook(OUT, read_only=True).worksheets}
    ok = True
    for k in mine:
        a = {tuple(str(c) for c in r) for r in ref.get(k, [])[1:] if r and r[0] is not None}
        b = {tuple(str(c) for c in r) for r in mine[k][1:] if r and r[0] is not None}
        same = a == b
        ok &= same
        print(f'比对 [{k}]：{"一致" if same else "不一致"}（参考 {len(a)} 行 / 生成 {len(b)} 行，差异 {len(a ^ b)} 行）')
    print('比对结论：', 'PASS' if ok else 'FAIL')
