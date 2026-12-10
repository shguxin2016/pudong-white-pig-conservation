#!/usr/bin/env bash
# ============================================================================
# gqdp_window_stats.sh — 2026 项目 362 样本联合 SNP VCF 基因型级 GQ/DP 窗口统计
# ----------------------------------------------------------------------------
# 用法:  bash gqdp_window_stats.sh <vcf路径> <fam文件> <输出目录>
#   vcf路径: vcf.finalSNP.vcf（纯文本 VCF，251.6 GB；索引为 GATK .idx，非 tabix）
#   fam文件: bestqc_noLD.fam（181 头浦东白猪，IID 带 PD 前缀）
#   输出目录: 默认 ./gqdp_results
#
# 执行位置（二选一）:
#   A) 分析服务器: 先挂载共享盘，VCF 走挂载路径；输出目录建议放服务器本地大容量磁盘，避免写共享盘。
#      mount -t cifs //<共享主机>/<共享名> /mnt/share -o username=<user>,password=<pass>,ro,iocharset=utf8
#      bash gqdp_window_stats.sh /mnt/share/<项目目录>/04.vcf/vcf.finalSNP.vcf bestqc_noLD.fam ./gqdp_results
#   B) 共享存储本机: 若在该存储的 SSH 环境执行，VCF 用卷内真实路径（如 /volume1/<共享名>/...），
#      输出放同卷临时目录。脚本只需 bash + awk + gzip。
#
# 设计要点（为什么不用 bcftools）:
#   - VCF 为纯文本且索引是 GATK .idx，无法区域随机查询；bgzip 重压缩 251 GB 成本过高。
#   - 单遍流式 awk：命中窗口的行才解析 FORMAT，其余行 O(1) 跳过；输出压缩后 ~1 GB。
#   - 全部 362 样本的 DP/GQ 逐基因型落盘（gzip -1），支持事后按任意样本子集聚合。
# ============================================================================
set -euo pipefail

VCF="${1:?用法: gqdp_window_stats.sh <vcf> <fam> <outdir>}"
FAM="${2:?缺 fam 文件}"
OUT="${3:-$(pwd)/gqdp_results}"
NWIN_PER_CHR=20          # 每染色体等距窗口数
WIN_MB=1                 # 窗口宽度 1 Mb（与 1 Mb 块对齐，O(1) 哈希命中）
CHR_RANGE="1 18"         # 统计染色体范围（与论文常染色体口径一致: 1–18）

mkdir -p "$OUT"
echo "[`date '+%F %T'`] 开始: VCF=$VCF OUT=$OUT"

# ---------- 0) 可达性与格式确认 ----------
if [ ! -r "$VCF" ]; then echo "FATAL: VCF 不可读: $VCF" >&2; exit 2; fi
FIRST=$(head -c 1 "$VCF" || true)
if [ "$FIRST" != "#" ]; then
  echo "FATAL: 首字节非 '#': 可能是 bgzip 压缩 VCF，本脚本仅支持纯文本" >&2; exit 2
fi
ls -lh "$VCF" || true

# ---------- 1) 头部枚举（完整工具链证据 + contig 长度 + 样本清单） ----------
# GATK/bcftools/source 头行 → header_tools.txt（确认是否存在其他过滤步骤）
awk '/^##/ && (/GATKCommandLine/ || /bcftools_/ || /^##source/ || /^##fileformat/) { print }
     /^#CHROM/ { print; exit }' "$VCF" > "$OUT/header_tools.txt"
awk '/^#/ { if (/^##contig=/) print; next } { exit }' "$VCF" > "$OUT/contigs.txt"
awk '/^#CHROM/ { for (i=10; i<=NF; i++) print $i; exit }' "$VCF" > "$OUT/sample_names.txt"
echo "[`date '+%F %T'`] 头部枚举完成: header_tools=$(wc -l < "$OUT/header_tools.txt") 行, contigs=$(wc -l < "$OUT/contigs.txt") 行, 样本=$(wc -l < "$OUT/sample_names.txt")"
echo "--- 工具链头行 ---"; cat "$OUT/header_tools.txt"

# ---------- 2) PD 样本列号（fam IID 与 VCF 样本名匹配：精确，其次去 PD 前缀） ----------
awk 'NR>0 { print $2 }' "$FAM" > "$OUT/fam_iids.txt"
awk -v samp="$OUT/sample_names.txt" -v iids="$OUT/fam_iids.txt" -v out="$OUT/pd_indices.txt" 'BEGIN {
  while ((getline l < samp) > 0) { ns++; name_of[ns] = l; idx_of[l] = ns }
  n = 0
  while ((getline iid < iids) > 0) {
    gsub(/\r/, "", iid); if (iid == "") continue
    j = idx_of[iid]
    if (!j) { sub(/^PD/, "", iid); j = idx_of[iid] }
    if (j) { n++; print j > out } else { miss[++nm] = iid }
  }
  printf "PD 样本命中 %d/%d\n", n, nm + n > "/dev/stderr"
  if (nm) { for (k = 1; k <= nm; k++) printf "  未命中: %s\n", miss[k] > "/dev/stderr" }
}'

# ---------- 3) 窗口定义（每染色体等距 NWIN_PER_CHR 个、对齐 1 Mb 块；主块处理兼容 mawk） ----------
awk -v nwin="$NWIN_PER_CHR" -v wmb="$WIN_MB" \
    -v chrlo="${CHR_RANGE% *}" -v chrhi="${CHR_RANGE#* }" \
    -v out="$OUT/windows.tsv" '
{
  if (!match($0, /ID=[^,>]+/)) next
  id = substr($0, RSTART + 3, RLENGTH - 3)     # 必须在第二次 match 前取（RSTART 会被覆盖）
  if (!match($0, /length=[0-9]+/)) next
  if (id !~ /^[0-9]+$/) next
  if (id + 0 < chrlo || id + 0 > chrhi) next
  len = substr($0, RSTART + 7, RLENGTH - 7) + 0
  for (i = 0; i < nwin; i++) {
    st = int(i * len / nwin)
    st = st - (st % (wmb * 1000000))
    en = st + wmb * 1000000
    if (en > len) en = len
    if (st >= en) continue
    print id "\t" st "\t" en > out
  }
}' "$OUT/contigs.txt"
echo "[`date '+%F %T'`] 窗口定义: $(wc -l < "$OUT/windows.tsv") 个窗口（chr$CHR_RANGE，每染色体 $NWIN_PER_CHR 个 1 Mb）"

# 防呆检查
if [ ! -s "$OUT/contigs.txt" ]; then
  echo "FATAL: VCF 头无 ##contig 行——请手动提供 $OUT/contigs.txt（每行 ##contig=<ID=..,length=..>）后重跑" >&2; exit 3
fi
if [ ! -s "$OUT/windows.tsv" ]; then
  echo "FATAL: 窗口定义产出为空（contigs 解析失败或无 1–18 号染色体）" >&2; exit 3
fi
NPD=$(wc -l < "$OUT/pd_indices.txt")
if [ "$NPD" -lt 181 ]; then
  echo "FATAL: PD 样本列号命中仅 $NPD/181——fam 与 VCF 样本名匹配失败，检查 pd_indices.txt" >&2; exit 4
fi
echo "[`date '+%F %T'`] 防呆检查通过: PD 列号 $NPD/181"

# ---------- 4) 单遍流式抽取（命中窗口的行 → 全样本 DP/GQ） ----------
# 性能要点: 非窗口行不做整行字段切分（substr 取 CHROM/POS 后哈希跳过），仅命中行触发表切分
RAW="$OUT/gqdp_all_raw.tsv"
awk -F'\t' -v OFS='\t' -v win="$OUT/windows.tsv" '
  BEGIN {
    while ((getline line < win) > 0) {
      split(line, a, "\t"); key = a[1] ":" int(a[2] / 1000000)
      win_of[key] = 1; chrom_of[key] = a[1]; st_of[key] = a[2]; en_of[key] = a[3]
    }
  }
  /^@/ || /^#/ { next }
  {
    p1 = index($0, "\t"); if (!p1) next
    chrom = substr($0, 1, p1 - 1)
    rest = substr($0, p1 + 1)
    p2 = index(rest, "\t"); if (!p2) next
    pos = substr(rest, 1, p2 - 1) + 0
    key = chrom ":" int(pos / 1000000)
    if (!(key in win_of)) next
    # 命中窗口: 触发完整字段切分（FS=tab），解析 FORMAT 的 DP/GQ 位置
    nf = split($9, F, ":")
    idp = 0; igq = 0
    for (i = 1; i <= nf; i++) { if (F[i] == "DP") idp = i; else if (F[i] == "GQ") igq = i }
    if (!idp && !igq) next
    printf "%s\t%s\t%s\t%s", chrom_of[key], st_of[key], en_of[key], pos
    # 全部 362 样本: 列 10..NF，与 sample_names.txt 顺序一致
    for (c = 10; c <= NF; c++) {
      split($c, G, ":")
      printf "\t%s/%s", (idp ? G[idp] : "."), (igq ? G[igq] : ".")
    }
    printf "\n"
  }
' "$VCF" > "$RAW"
echo "[`date '+%F %T'`] 流式抽取完成: $(ls -lh "$RAW" | awk '{print $5}')"

# ---------- 5) 聚合（PD / SWT 两组直方图 + 均值） ----------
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
      # GQ 直方图: 0-99 精确 + MISS;  DP 直方图: 0-60 精确 + 61_100 + GT100 + MISS
      if (gq == "." || gq == "") gq_h[grp, "MISS"]++
      else if (gq + 0 >= 0 && gq + 0 <= 99) gq_h[grp, gq + 0]++
      else gq_h[grp, "HIGH"]++
      if (dp == "." || dp == "") dp_h[grp, "MISS"]++
      else if (dp + 0 <= 60) dp_h[grp, dp + 0]++
      else if (dp + 0 <= 100) dp_h[grp, "61_100"]++
      else dp_h[grp, "GT100"]++
      # 均值累计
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
echo "完成。输出: header_tools.txt / contigs.txt / sample_names.txt / windows.tsv / gqdp_all_raw.tsv / gqdp_summary.csv / gqdp_mean.csv"
