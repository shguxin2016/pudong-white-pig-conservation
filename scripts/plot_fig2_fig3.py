# -*- coding: utf-8 -*-
"""Regenerate paper Fig. 2 (per-individual FROH bars by sex) and Fig. 3
(A: ROH length distribution; B: ROH counts per chromosome).

Inputs (shipped in this repository):
  results/froh_per_indiv.csv  -- rank, ID, FROH, sex   (from roh_froh_stats.py)
  results/roh_segments.csv    -- CHR, KB

Output:
  $FIG_DIR/fig2_froh_individual.png
  $FIG_DIR/fig3_roh_distribution.png

Requires Python 3.10+, matplotlib, numpy.
"""
import csv, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'SimHei', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

PREP = os.environ.get("FIG_DATA", "results")
FIGDIR = os.environ.get("FIG_DIR", ".")
os.makedirs(FIGDIR, exist_ok=True)

ids, froh, sex = [], [], []
with open(os.path.join(PREP, 'froh_per_indiv.csv'), encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        ids.append(row['ID']); froh.append(float(row['FROH'])); sex.append(row['sex'])
froh = np.array(froh)

# ---- Fig. 2 ----
fig, ax = plt.subplots(figsize=(27, 12))
colors = ['#1f77b4' if s == 'boar' else '#d62728' for s in sex]
ax.bar(range(1, len(froh) + 1), froh, color=colors, width=1.0, edgecolor='none')
ax.axhline(0.0625, color='black', linestyle='--', linewidth=2)
ax.text(len(froh) * 0.98, 0.0625 + 0.001, 'F$_{ROH}$ = 0.0625', ha='right', va='bottom', fontsize=26)
ax.axhline(0.03, color='black', linestyle=':', linewidth=2)
ax.text(len(froh) * 0.98, 0.03 + 0.001, 'F$_{ROH}$ = 0.03', ha='right', va='bottom', fontsize=26)
ax.set_xlabel('个体（按 F$_{ROH}$ 降序，n = 181）', fontsize=28)
ax.set_ylabel('F$_{ROH}$', fontsize=28)
ax.tick_params(labelsize=24)
ax.set_xlim(0, len(froh) + 1)
ax.set_ylim(0, 0.062)
ax.legend(handles=[Patch(color='#1f77b4', label='公猪'), Patch(color='#d62728', label='母猪')],
          fontsize=26, loc='upper right', frameon=False)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
fig.tight_layout()
p2 = os.path.join(FIGDIR, 'fig2_froh_individual.png')
fig.savefig(p2, dpi=100); plt.close(fig)
print('fig2 saved', os.path.getsize(p2), 'bytes')

# ---- Fig. 3 ----
chrs, kbs = [], []
with open(os.path.join(PREP, 'roh_segments.csv'), encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        chrs.append(int(row['CHR'])); kbs.append(float(row['KB']))
kbs = np.array(kbs)

fig, (axA, axB) = plt.subplots(2, 1, figsize=(18, 22))
bins = np.arange(1.0, 3.0 + 0.0001, 0.1)
axA.hist(kbs / 1000.0, bins=bins, color='#4c72b0', edgecolor='white', linewidth=1.2)
axA.set_xlabel('ROH 长度（Mb）', fontsize=26)
axA.set_ylabel('ROH 数量（个）', fontsize=26)
axA.set_title('A', loc='left', fontsize=30, fontweight='bold')
axA.tick_params(labelsize=22)
axA.spines['top'].set_visible(False); axA.spines['right'].set_visible(False)

counts = [sum(1 for c in chrs if c == i) for i in range(1, 19)]
axB.bar(range(1, 19), counts, color='#4c72b0', edgecolor='white', linewidth=1.0)
axB.set_xlabel('染色体', fontsize=26)
axB.set_ylabel('ROH 数量（个）', fontsize=26)
axB.set_xticks(range(1, 19))
axB.set_title('B', loc='left', fontsize=30, fontweight='bold')
axB.tick_params(labelsize=22)
axB.spines['top'].set_visible(False); axB.spines['right'].set_visible(False)
fig.tight_layout()
p3 = os.path.join(FIGDIR, 'fig3_roh_distribution.png')
fig.savefig(p3, dpi=100); plt.close(fig)
print('fig3 saved', os.path.getsize(p3), 'bytes')
