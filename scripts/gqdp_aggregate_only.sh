#!/bin/bash
# aggregate_only.sh — 只重跑 GQ/DP 的聚合段（抽取已完成，raw TSV 9.87 GB 完好）
# 修复点: mawk 的 getline 重定向目标必须加括号（out "/file" → (out "/file")）
set -euo pipefail
OUT="${OUT_DIR:-./gqdp_results}"
RAW="$OUT/gqdp_all_raw.tsv"
echo "[`date '+%F %T'`] 聚合开始: $(ls -lh "$RAW" | awk '{print $5}')"

awk -F'\t' -v pdidx="$OUT/pd_indices.txt" -v out="$OUT" '
  BEGIN {
    n_pd = 0
    while ((getline l < pdidx) > 0) { gsub(/\r/, "", l); if (l != "") is_pd[l + 0] = 1; n_pd++ }
    ns = 0
    while ((getline l < (out "/sample_names.txt")) > 0) { gsub(/\r/, "", l); name_of[++ns] = l }
    n_swt = 0
    for (c = 1; c <= ns; c++) if (!(c in is_pd)) swt_col[++n_swt] = c
  }
  {
    nrec++
    nf = NF
    # raw TSV 前 4 列为 chrom/st/en/pos，样本 i 位于第 4+i 列 → 循环 5..nf，组键 c-4
    for (c = 5; c <= nf; c++) {
      split($c, v, "/"); dp = v[1]; gq = v[2]
      grp = (c - 4 in is_pd) ? "PD" : "SWT"
      if (gq == "." || gq == "") gq_h[grp, "MISS"]++
      else if (gq + 0 >= 0 && gq + 0 <= 99) gq_h[grp, gq + 0]++
      else gq_h[grp, "HIGH"]++
      if (dp == "." || dp == "") dp_h[grp, "MISS"]++
      else if (dp + 0 <= 60) dp_h[grp, dp + 0]++
      else if (dp + 0 <= 100) dp_h[grp, "61_100"]++
      else dp_h[grp, "GT100"]++
      if (gq != "." && gq != "") { gq_sum[grp] += gq; gq_n[grp]++ }
      if (dp != "." && dp != "") { dp_sum[grp] += dp; dp_n[grp]++ }
    }
  }
  END {
    file1 = out "/gqdp_summary.csv"
    print "group,metric,bucket,count" > file1
    for (k in gq_h) { split(k, kk, SUBSEP); print kk[1], "GQ", kk[2], gq_h[k] > file1 }
    for (k in dp_h) { split(k, kk, SUBSEP); print kk[1], "DP", kk[2], dp_h[k] > file1 }
    file2 = out "/gqdp_mean.csv"
    print "group,gq_mean,gq_n,dp_mean,dp_n,n_records" > file2
    for (grp in gq_sum) {
      printf "%s,%.4f,%d,%.4f,%d,%d\n", grp, gq_sum[grp] / gq_n[grp], gq_n[grp],
             dp_sum[grp] / dp_n[grp], dp_n[grp], nrec > file2
    }
    printf "记录数(窗口内变异位点): %d\nPD 样本: %d, SWT 样本: %d\n", nrec, n_pd, n_swt > "/dev/stderr"
  }
' "$RAW"
echo "[`date '+%F %T'`] 聚合完成 → $OUT/gqdp_summary.csv"
