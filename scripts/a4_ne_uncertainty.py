# -*- coding: utf-8 -*-
"""A4: Ne 不确定度 —— 基于 SNeP 的 neSNeP.ld 逐对 LD 样本做 jackknife（留一染色体）与配对 bootstrap。

口径与 SNeP 一致（neSNeP.log 参数）：
  Ne_bin = 1 / (4 * c * mean_r2),  c = dist_bp * 1e-8 (Morgans, recrate 1e-8/bp)
  headline Ne = GenAgo0 五档 bin 的调和平均（备忘录已验证：HM(8,12,16,20,23)=13.7245）
分箱边界：用 ne.NeAll 报告的 14 个 bin 均值距离（降序）以几何中点切分；mindist 50 kb、maxdist 2^32-1。
"""
import os, sys
import numpy as np

BASE = os.environ.get("RERUN_DIR", os.path.join("结果文件-康普森重跑数据", "抽稀10万SNP_Ne-未LD修剪位点集合"))
OUT_DIR = os.environ.get("OUT_DIR", "results")

def parse_neall(path):
    rows = []
    with open(path, encoding='utf-8', errors='replace') as f:
        header = f.readline().strip().split()
        for line in f:
            t = line.strip().split()
            if len(t) < 6:
                continue
            rows.append(dict(GenAgo=int(t[0]), Ne=float(t[1]), dist=float(t[2]),
                             r2=float(t[3]), r2SD=float(t[4]), items=int(t[5])))
    return rows

def load_ld(path):
    """读 neSNeP.ld → (chr array, dist array, r2 array)。"""
    chrs, dists, r2s = [], [], []
    with open(path, encoding='utf-8', errors='replace') as f:
        f.readline()
        for line in f:
            t = line.split('\t')
            if len(t) < 3:
                continue
            try:
                chrs.append(int(t[0])); dists.append(float(t[1])); r2s.append(float(t[2]))
            except ValueError:
                continue
    return np.array(chrs, dtype=np.int8), np.array(dists, dtype=np.float64), np.array(r2s, dtype=np.float64)

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    neall = parse_neall(os.path.join(BASE, "ne.NeAll"))
    print("ne.NeAll 行数:", len(neall))
    chrs, dists, r2s = load_ld(os.path.join(BASE, "neSNeP.ld"))
    print(f"LD 对样本: {len(dists):,} 对; 染色体 {sorted(set(chrs.tolist()))}")

    # 分箱边界：14 个报告均值距离降序 → 相邻几何中点；两端 mindist=50kb / maxdist=2^32-1
    means = [r['dist'] for r in neall]
    assert all(means[i] >= means[i+1] for i in range(len(means)-1)), "NeAll dist 未严格降序"
    bounds = [50000.0]
    for i in range(len(means)-1):
        bounds.append((means[i] * means[i+1]) ** 0.5)
    bounds.append(4294967295.0)
    # bounds[i] = 第 i 个 bin 的下界（dist 降序 → bin0 是最大距离段）
    def bin_of(d):
        # d 落在哪个 bin：bounds[i+1] <= d < bounds[i] → 返回 i（降序）
        idx = np.searchsorted(-np.array(bounds), -d, side='right') - 1
        return np.clip(idx, 0, len(means)-1)

    def evaluate(d_mask, r2, d, chrs_sel=None):
        """按 14 个 bin 汇总 → 每 bin Ne → GenAgo0 五档调和平均。"""
        keep = d_mask
        mean_r2 = np.full(len(means), np.nan)
        mean_d = np.full(len(means), np.nan)
        n_items = np.zeros(len(means), dtype=np.int64)
        b = bin_of(d[keep])
        for i in range(len(means)):
            m = b == i
            n_items[i] = m.sum()
            if n_items[i] > 0:
                mean_r2[i] = r2[keep][m].mean()
                mean_d[i] = d[keep][m].mean()
        ne = np.where(mean_r2 > 0, 1.0 / (4.0 * (mean_d * 1e-8) * np.where(mean_r2 > 0, mean_r2, 1.0)), np.nan)
        g0 = ne[:5]
        hm = 5.0 / np.nansum(1.0 / g0) if np.all(np.isfinite(g0)) else np.nan
        return ne, hm, mean_r2, mean_d, n_items

    # 1) 全样本复算（校验）
    ne_full, hm_full, mr2, md, ni = evaluate(np.ones(len(dists), bool), r2s, dists)
    print("\n===== 全样本复算（校验 SNeP 输出）=====")
    print(f"{'bin':>3} {'GenAgo':>6} {'复算r2':>10} {'报告r2':>10} {'复算dist(Mb)':>13} {'报告dist(Mb)':>13} {'复算Ne':>8} {'报告Ne':>7} {'复算n':>9} {'报告n':>9}")
    for i, row in enumerate(neall):
        r2s_str = f"{mr2[i]:.6f}" if np.isfinite(mr2[i]) else "   nan  "
        ne_str = f"{ne_full[i]:.2f}" if np.isfinite(ne_full[i]) else "  nan "
        print(f"{i:>3} {row['GenAgo']:>6} {r2s_str:>10} {row['r2']:>10.6f} {md[i]/1e6:>13.1f} {row['dist']/1e6:>13.1f} {ne_str:>8} {row['Ne']:>7.0f} {ni[i]:>9,} {row['items']:>9,}")
    print(f"\n复算 headline（GenAgo0 五档调和平均）: {hm_full:.4f}  vs 备忘录 13.7245")

    # 2) 留一染色体 jackknife
    chroms = sorted(set(chrs.tolist()))
    jk = []
    print("\n===== 留一染色体 jackknife =====")
    for k in chroms:
        keep = chrs != k
        _, hm_k, *_ = evaluate(keep, r2s, dists)
        jk.append(hm_k)
        print(f"  去掉 chr{k:>2}: headline Ne = {hm_k:.4f}")
    jk = np.array(jk)
    n = len(jk)
    jk_mean = jk.mean()
    se = np.sqrt((n - 1) / n * np.sum((jk - jk_mean) ** 2))
    bias_corrected = n * hm_full - (n - 1) * jk_mean
    print(f"\njackknife 均值 {jk_mean:.4f}; SE {se:.4f}; 偏差校正估计 {bias_corrected:.4f}; "
          f"95% CI [{hm_full - 1.96*se:.2f}, {hm_full + 1.96*se:.2f}]（正态近似）")

    # 3) 配对 bootstrap（按 bin 分层重抽样 LD 对）
    rng = np.random.default_rng(42)
    boot = []
    b_all = bin_of(dists)
    idx_by_bin = [np.where(b_all == i)[0] for i in range(len(means))]
    for rep in range(1000):
        sel = []
        for i in range(len(means)):
            idx = idx_by_bin[i]
            if len(idx):
                sel.append(idx[rng.integers(0, len(idx), len(idx))])
        sel = np.concatenate(sel) if sel else np.array([], dtype=int)
        mask = np.zeros(len(dists), bool)
        mask[sel] = True
        _, hm_b, *_ = evaluate(mask, r2s, dists)
        if np.isfinite(hm_b):
            boot.append(hm_b)
    boot = np.array(boot)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    print(f"\nbootstrap（1000 次，按 bin 分层重抽样）: 中位 {np.median(boot):.3f}; "
          f"95% 区间 [{lo:.2f}, {hi:.2f}]")

    # 4) 输出结果文件
    with open(os.path.join(OUT_DIR, "A4_ne_uncertainty.txt"), "w", encoding="utf-8") as f:
        f.write("A4 Ne 不确定度复算（基于 SNeP neSNeP.ld 逐对 LD 样本）\n")
        f.write(f"LD 对数: {len(dists):,}; 染色体: 1-18\n")
        f.write(f"全样本 headline: {hm_full:.4f}（备忘录值 13.7245）\n")
        f.write(f"留一染色体 jackknife: 均值 {jk_mean:.4f}, SE {se:.4f}, 偏差校正 {bias_corrected:.4f}\n")
        f.write(f"95% CI（正态近似）: [{hm_full - 1.96*se:.2f}, {hm_full + 1.96*se:.2f}]\n")
        f.write(f"配对 bootstrap 95% 区间: [{lo:.2f}, {hi:.2f}]（中位 {np.median(boot):.3f}）\n\n")
        f.write("分 bin 明细（复算 vs 报告）:\n")
        for i, row in enumerate(neall):
            f.write(f"bin{i}: GenAgo={row['GenAgo']} 复算r2={mr2[i]:.6f} 报告r2={row['r2']:.6f} "
                    f"复算dist={md[i]/1e6:.1f}Mb 报告dist={row['dist']/1e6:.1f}Mb "
                    f"复算Ne={ne_full[i]:.2f} 报告Ne={row['Ne']:.0f} n={ni[i]} vs {row['items']}\n")
        f.write("\nGenAgo0 五档 r2 与 r2SD 对比（噪声脆弱性）:\n")
        for i in range(5):
            f.write(f"bin{i}: r2={neall[i]['r2']:.6f} r2SD={neall[i]['r2SD']:.6f} r2/r2SD={neall[i]['r2']/neall[i]['r2SD']:.2f}\n")
    print("\n已输出:", os.path.join(OUT_DIR, "A4_ne_uncertainty.txt"))

if __name__ == '__main__':
    main()
