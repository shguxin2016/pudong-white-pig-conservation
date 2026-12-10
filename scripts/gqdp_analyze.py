# -*- coding: utf-8 -*-
"""GQ/DP 结果分析：从直方图 gqdp_summary.csv 计算中位数/分位数/缺失率，输出备忘录用摘要。"""
import csv, os, sys

def load_hist(path):
    h = {}   # (group, metric) -> {bucket: count}
    means = {}
    with open(path, encoding='utf-8-sig') as f:
        rd = csv.reader(f)
        for row in rd:
            if not row or row[0].startswith('#'):
                continue
            if len(row) == 4 and row[1] in ('GQ', 'DP'):
                g, m, b, c = row[0].strip(), row[1], row[2].strip(), int(row[3])
                h.setdefault((g, m), {})[b] = c
    mean_path = os.path.join(os.path.dirname(path), 'gqdp_mean.csv')
    if os.path.exists(mean_path):
        with open(mean_path, encoding='utf-8-sig') as f:
            rd = csv.DictReader(f)
            for row in rd:
                means[row['group']] = row
    return h, means

def quantiles(hist, total):
    """hist: bucket->count（bucket 为 int 字符串或 MISS 等）。返回中位数等分位数。"""
    items = sorted(((float(b), c) for b, c in hist.items() if b not in ('MISS', '61_100', 'GT100', 'HIGH')))
    # 展开精确桶（0-60），61_100 / GT100 只计入累计定位
    seq = []
    for b, c in items:
        seq.append((b, c))
    def q(p):
        target = total * p
        acc = 0
        for b, c in seq:
            acc += c
            if acc >= target:
                return b
        return float('nan')
    return q(0.25), q(0.5), q(0.75)

def main():
    path = sys.argv[1] if len(sys.argv) > 1 else \
        os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gqdp_summary.csv')
    h, means = load_hist(path)
    out_lines = []
    for g in ('PD', 'SWT'):
        gq = h.get((g, 'GQ'), {})
        dp = h.get((g, 'DP'), {})
        gq_total = sum(gq.values()); dp_total = sum(dp.values())
        gq_miss = gq.get('MISS', 0); dp_miss = dp.get('MISS', 0)
        gq_q1, gq_med, gq_q3 = quantiles(gq, gq_total - gq_miss)
        dp_q1, dp_med, dp_q3 = quantiles(dp, dp_total - dp_miss)
        dp_ge10 = sum(c for b, c in dp.items() if b.isdigit() and int(b) >= 10) + \
                  dp.get('61_100', 0) + dp.get('GT100', 0)
        dp_valid = dp_total - dp_miss
        gq_ge20 = sum(c for b, c in gq.items() if b.isdigit() and int(b) >= 20) + gq.get('HIGH', 0)
        gq_valid = gq_total - gq_miss
        m = means.get(g, {})
        lines = [
            f'== {g} ==',
            f'  记录数（窗口内变异位点）: {m.get("n_records", "?")}',
            f'  GQ: 均值 {m.get("gq_mean", "?")}；缺失 {gq_miss}（{gq_miss/max(gq_total,1)*100:.3f}%）；'
            f'Q1/中位/Q3 = {gq_q1:.0f}/{gq_med:.0f}/{gq_q3:.0f}；GQ>=20 占 {gq_ge20/max(gq_valid,1)*100:.2f}%',
            f'  DP: 均值 {m.get("dp_mean", "?")}；缺失 {dp_miss}（{dp_miss/max(dp_total,1)*100:.3f}%）；'
            f'Q1/中位/Q3 = {dp_q1:.0f}/{dp_med:.0f}/{dp_q3:.0f}；DP>=10 占 {dp_ge10/max(dp_valid,1)*100:.2f}%',
        ]
        print('\n'.join(lines))
        out_lines.extend(lines)
        out_lines.append('')

    out_path = os.path.join(os.path.dirname(path), 'gqdp_report.txt')
    with open(out_path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(out_lines))
    print('已输出:', out_path)

if __name__ == '__main__':
    main()
