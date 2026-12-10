# -*- coding: utf-8 -*-
"""A5 家系阈值敏感性分析（自算）。

数据源：
  Grel_matrix.csv   —— 康普森交付 Grel.xlsx（VanRaden G 矩阵，LD 修剪 413,341 位点集，181 头，无 PD 前缀）
  maleVSfemale.csv  —— 64 公猪 × 117 母猪全部配对亲缘值（7,488 对）
  family_male.csv   —— 论文 17 家系公猪归属（用于复算校验）

方法（与论文 2.5/3.5/4.1 口径对应，阈值 t ∈ {0.05, 0.10, 0.15}）：
  1) 公猪图聚类：公猪两两 G ≥ t 连边，连通分量 = 核心家系（近似论文"亲缘 ≥ 0.1 + NJ 拓扑"；
     NJ 拓扑无法精确复现，故连通分量法为近似口径，结果按此解读）。
  2) 家系关联：公猪对某分量内任一成员 G ≥ t 即"关联"该家系；归属家系数 ≥ 2 记交叉家系。
  3) 可配母猪：每头公猪对 117 头母猪 G < t 的个数（论文附表 S5 规则，直接复现）。
  4) "其他"母猪：与全部 64 头公猪 G < t 的母猪数（论文 3.4 口径）。
输出：A5_sensitivity_results.csv + A5_boar_pairable_counts.csv + 控制台摘要。
"""
import csv, os, statistics, sys

OUT = os.path.dirname(os.path.abspath(__file__))

def load_matrix(path):
    with open(path, encoding='utf-8-sig') as f:
        rows = [r.rstrip('\n').split(',') for r in f if r.strip()]
    ids = rows[0][1:]
    M = {}
    for r in rows[1:]:
        i = r[0]
        M[i] = {ids[j]: float(r[j + 1]) for j in range(len(ids))}
    return ids, M

def load_pairs(path):
    pairs = []
    with open(path, encoding='utf-8-sig') as f:
        rd = csv.DictReader(f)
        for row in rd:
            pairs.append((row['Male'].strip(), row['Female'].strip(), float(row['Grelation'])))
    return pairs

def load_paper_families(path):
    fams = []
    with open(path, encoding='utf-8-sig') as f:
        for r in csv.reader(f):
            if not r or not r[0].strip():
                continue
            fams.append((r[0].strip(), [c.strip() for c in r[1:] if c.strip()]))
    return fams

def components(nodes, edges):
    """Union-find connected components."""
    parent = {n: n for n in nodes}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    comp = {}
    for n in nodes:
        comp.setdefault(find(n), []).append(n)
    return list(comp.values())

def main():
    ids, M = load_matrix(os.path.join(OUT, 'Grel_matrix.csv'))
    pairs = load_pairs(os.path.join(OUT, 'maleVSfemale.csv'))
    paper_fams = load_paper_families(os.path.join(OUT, 'family_male.csv'))

    boars = sorted({m for m, _, _ in pairs})
    sows = sorted({w for _, w, _ in pairs})
    print(f'G 矩阵样本数: {len(ids)}; 配对表: {len(boars)} 公猪 × {len(sows)} 母猪 = {len(pairs)} 对')
    missing = [b for b in boars if b not in M] + [w for w in sows if w not in M]
    if missing:
        print('!! 配对表个体不在 G 矩阵中:', missing[:10]); sys.exit(1)

    # 数据一致性抽查：maleVSfemale.csv 与 G 矩阵同对数值
    diffs = []
    for m, w, g in pairs[:50]:
        if abs(M[m][w] - g) > 1e-9:
            diffs.append((m, w, g, M[m][w]))
    print(f'前 50 对 maleVSfemale 与 G 矩阵数值一致性: {"完全一致" if not diffs else diffs[:5]}')

    # ---- 校验 1：可配母猪数（论文附表 S5：t=0.1 min 94 / median 109 / mean 108；0.05→min 79；0.15→min 104）
    print('\n===== 可配母猪数（G < t）=====')
    print(f'{"阈值":>6} {"最少":>6} {"中位":>8} {"平均":>8} {"论文值":>22}')
    pairable_counts = {}
    for t in (0.05, 0.10, 0.15):
        cnt = {m: sum(1 for mm, w, g in pairs if mm == m and g < t) for m in boars}
        vals = list(cnt.values())
        pairable_counts[t] = cnt
        ref = {0.05: 'min 79', 0.10: 'min 94 / 中位 109 / 平均 108', 0.15: 'min 104'}[t]
        print(f'{t:>6} {min(vals):>6} {statistics.median(vals):>8.1f} {statistics.mean(vals):>8.2f}   {ref}')

    # ---- 校验 2：与全部公猪均 < t 的母猪数（论文 3.4：t=0.1 → 0 头；0.15 → 2 头）
    print('\n===== 与全部 64 头公猪亲缘均 < t 的母猪数（"其他"类）=====')
    for t in (0.05, 0.10, 0.15):
        other = [w for w in sows if all(M[w].get(m, M[m][w]) < t for m in boars)]
        ref = {0.05: '—', 0.10: '论文 0 头', 0.15: '论文 2 头'}[t]
        print(f'  t={t}: {len(other)} 头  {ref}' + (f'  ({",".join(other)})' if other else ''))

    # ---- 家系结构敏感性：公猪图连通分量
    print('\n===== 公猪家系结构（连通分量近似口径）=====')
    results = []
    for t in (0.05, 0.10, 0.15):
        edges = [(a, b) for a in boars for b in boars if a < b and M[a][b] >= t]
        comps = components(boars, edges)
        comps.sort(key=len, reverse=True)
        # 归属家系数：对某分量内任一成员 G ≥ t
        assign = {m: [] for m in boars}
        for ci, comp in enumerate(comps, 1):
            for m in boars:
                if any(M[m][c] >= t for c in comp):
                    assign[m].append(ci)
        cross = sum(1 for m in boars if len(assign[m]) >= 2)
        solo = sum(1 for m in boars if len(assign[m]) == 1)
        assoc_total = sum(len(v) for v in assign.values())
        mean_assign = assoc_total / len(boars)
        results.append((t, len(comps), cross, solo, mean_assign, assoc_total,
                        [len(c) for c in comps]))
        print(f'  t={t}: 核心家系(连通分量) {len(comps)} 个；分量大小 {sorted([len(c) for c in comps], reverse=True)[:12]}')
        print(f'         交叉家系个体 {cross} 头（{cross/64*100:.1f}%）；独家单一家系 {solo} 头；'
              f'平均每头关联 {mean_assign:.2f} 个家系；关联总人次 {assoc_total}')
        print(f'         论文 t=0.1 口径: 17 家系(NJ+拓扑)、交叉 54 头(84.4%)、平均 2.59、关联合计 166 头次')

    # ---- 论文家系表与复算分量对照（t=0.1）
    print('\n===== 论文 17 家系 vs t=0.1 连通分量对照 =====')
    t01 = results[1][6] if results[1][0] == 0.10 else None
    comp_edges = [(a, b) for a in boars for b in boars if a < b and M[a][b] >= 0.10]
    comp_list = sorted(components(boars, comp_edges), key=len, reverse=True)
    comp_of = {}
    for ci, comp in enumerate(comp_list, 1):
        for m in comp:
            comp_of[m] = ci
    # 论文家系内成员是否落在同一分量（拓扑一致性近似）
    consistent = 0
    for fname, members in paper_fams:
        cs = {comp_of[m] for m in members if m in comp_of}
        if len(cs) == 1:
            consistent += 1
    print(f'论文 17 家系中，成员全部落于同一 t=0.1 连通分量的家系数: {consistent}/17'
          f'（其余为 NJ 拓扑切分所致，属口径差异）')

    # ---- 输出 CSV
    out1 = os.path.join(OUT, 'A5_sensitivity_results.csv')
    with open(out1, 'w', encoding='utf-8-sig', newline='') as f:
        wr = csv.writer(f)
        wr.writerow(['指标', 't=0.05', 't=0.10', 't=0.15'])
        vals = list(pairable_counts[0.05].values())
        v10 = list(pairable_counts[0.10].values()); v15 = list(pairable_counts[0.15].values())
        wr.writerow(['每头公猪可配母猪数-最少', min(vals), min(v10), min(v15)])
        wr.writerow(['每头公猪可配母猪数-中位', statistics.median(vals), statistics.median(v10), statistics.median(v15)])
        wr.writerow(['每头公猪可配母猪数-平均', round(statistics.mean(vals), 2), round(statistics.mean(v10), 2), round(statistics.mean(v15), 2)])
        other = {t: len([w for w in sows if all(M[w][m] < t for m in boars)]) for t in (0.05, 0.10, 0.15)}
        wr.writerow(['"其他"类母猪数(与全部公猪均<t)', other[0.05], other[0.10], other[0.15]])
        wr.writerow(['核心家系数(连通分量)', results[0][1], results[1][1], results[2][1]])
        wr.writerow(['交叉家系个体数', results[0][2], results[1][2], results[2][2]])
        wr.writerow(['交叉家系比例', f'{results[0][2]/64*100:.1f}%', f'{results[1][2]/64*100:.1f}%', f'{results[2][2]/64*100:.1f}%'])
        wr.writerow(['独家单一家系个体数', results[0][3], results[1][3], results[2][3]])
        wr.writerow(['平均每头关联家系数', round(results[0][4], 2), round(results[1][4], 2), round(results[2][4], 2)])
        wr.writerow(['分量大小分布', ';'.join(map(str, sorted(results[0][6], reverse=True))),
                     ';'.join(map(str, sorted(results[1][6], reverse=True))),
                     ';'.join(map(str, sorted(results[2][6], reverse=True)))])
    out2 = os.path.join(OUT, 'A5_boar_pairable_counts.csv')
    with open(out2, 'w', encoding='utf-8-sig', newline='') as f:
        wr = csv.writer(f)
        wr.writerow(['公猪'] + [f'可配母猪数_t={t}' for t in (0.05, 0.10, 0.15)])
        for m in boars:
            wr.writerow([m] + [pairable_counts[t][m] for t in (0.05, 0.10, 0.15)])
    print('\n已输出:', out1)
    print('已输出:', out2)

if __name__ == '__main__':
    main()
