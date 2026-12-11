# 浦东白猪保种群体全基因组遗传评估与家系构建 — 分析复现包

本仓库收录论文《浦东白猪保种群体全基因组遗传评估与家系构建》全部分析的**命令记录与自编脚本**，供审稿与读者核对、复现。

## 本包包含 / 不包含

**包含**：质控与 LD 修剪、Ne 估计、ROH 检测、VCF 硬过滤与工具链、G 矩阵/家系敏感性复算、GQ/DP 窗口统计的**命令记录**与**自编脚本**，以及相应**结果表**。

**不包含**：原始测序 FASTQ（已提交公开数据库，见下）、PLINK 基因型文件（.bed/.bim/.fam，体积大且含个体基因型）、厂商完整流水线源码（仅保留命令记录，见 `commands/`）。

**数据可得性**：原始测序数据已提交国家基因组科学数据中心（NGDC）GSA，编号 **CRA090112**；BioSample 样本名与文中"PD+耳号"个体编号一一对应。基因型中间文件（`bestqc_noLD` 等）可按需向作者索取。

## 目录结构

```
├── README.md                      本文件
├── commands/                      厂商/自算的命令记录
│   ├── 01_质控命令记录.txt         PLINK 质控全流程（含样本筛查 R 脚本块）
│   ├── 02_Ne_CMD.txt               SNP 抽稀 + SNeP 1.1 命令
│   ├── 03_ROH_command.txt          PLINK --homozyg 参数组（自 roh.log 摘录）
│   └── 04_VCF_pipeline_header.txt  VCF 头中的 GATK/bcftools 完整命令行
├── scripts/                       自编复算脚本（Python 3 / awk bash）
│   ├── a4_ne_uncertainty.py        Ne 不确定度：留一染色体 jackknife + 分层 bootstrap
│   ├── a5_dump_xlsx.py             xlsx 直读（绕开 openpyxl 兼容问题）
│   ├── a5_sensitivity.py           G 矩阵家系阈值敏感性（0.05/0.10/0.15）
│   ├── a5_part2_partition_fixed.py 家系划分与交叉家系统计复算
│   ├── gqdp_window_stats.sh        360 窗口 GQ/DP 逐基因型统计（mawk）
│   ├── gqdp_aggregate_only.sh      仅重跑聚合段
│   ├── gqdp_analyze.py             直方图 → 中位/分位/达标率报告
│   ├── roh_froh_stats.py           逐头 FROH/ROH 段统计（图 2/图 3 数据来源，需检测方交付文件）
│   ├── plot_fig2_fig3.py           图 2/图 3 重绘（可直接用 results/ 两个 CSV 复现）
│   └── build_suppl_tables.py       电子补充材料 附表 S1–S4 重建（Froh.xlsx + maleVSfemale + family_male → 4 个 sheet，含论文口径断言）
└── results/                       复算结果表
    ├── A4_ne_uncertainty.txt
    ├── A5_sensitivity_results.csv
    ├── A5_boar_pairable_counts.csv
    ├── gqdp_mean.csv / gqdp_summary.csv / gqdp_report.txt
    ├── froh_per_indiv.csv            181 头逐头 FROH（排名/编号/性别）
    └── roh_segments.csv              1 113 个 ROH 片段（染色体/长度）
```

## 软件环境

| 环节 | 软件 | 版本 |
|---|---|---|
| 变异检测 | GATK | 4.3.0.0 |
| VCF 位置掩蔽 | bcftools | 1.21（`filter -g 5 -G 10`） |
| 质控 / ROH / LD | PLINK | 1.90b6.26（Linux 64-bit） |
| 有效群体大小 | SNeP | 1.1 |
| 亲缘矩阵 | GCTA | 1.94（VanRaden） |
| 系统发育 | MEGA X | NJ 树 |
| 复算脚本 | Python | 3.13 + numpy 2.2（附表生成另需 openpyxl） |
| 绘图（图 2/图 3） | Python matplotlib | 3.10 |
| 统计脚本 | GNU awk (mawk) | 1.3.4 |

## 复现步骤 ↔ 论文各节

1. **2.1 测序与变异检测** — `commands/04_VCF_pipeline_header.txt`
   三步：① GATK `SelectVariants` 硬过滤（`QD>=2.0 && FS<=60.0 && SOR<=3.0 && MQRankSum>=-12.5 && ReadPosRankSum>=-8.0`；INDEL `QD>=2.0 && FS<=200.0 && SOR<=10.0 && ReadPosRankSum>=-20.0`）；② `bcftools filter -g 5 -G 10`（SnpGap/IndelGap **位置掩蔽**，非基因型级过滤）；③ `SelectVariants --select-type-to-include SNP` 拆出 SNP。**无基因型级 GQ/DP 硬过滤**，缺失由 call rate 控制（见 `results/gqdp_report.txt` 实测 GQ/DP 分布）。

2. **2.2 质控** — `commands/01_质控命令记录.txt`
   `--snps-only just-acgt --chr 1-18 --geno 0.1 --maf 0.01 --hwe 0.000001` → `bestqc_noLD`；LD 修剪（`--indep-pairwise 50 10 0.2`）仅用于重复样本 IBS 筛查。漏斗：28,986,883 → −13,208,389 (MAF<0.01) → −90,576 (HWE<1e-6) → −778,300 (call rate<0.90) → −1,542,342 (indel) = **13,367,276**。

3. **2.3 有效群体大小 Ne** — `commands/02_Ne_CMD.txt` + `scripts/a4_ne_uncertainty.py`
   `--thin 0.0075` → 99,909 SNP；SNeP 1.1（`-chr 1-18 -ld -mindist 50 -maxdist 2^32-1 -recrate 1e-8`）。**headline Ne = GenAgo0 五档调和平均 = 14.20**（SNeP 表列截断整数 13.72，差异 3.5%，论文中标注区间 13.7–14.2）。不确定度：留一染色体 jackknife SE **0.414**，95% CI **13.39–15.01**；bin 分层 bootstrap 95% CI 14.12–14.29；GenAgo0 bin r² 仅 0.0129–0.0189（近噪声底）。

4. **2.4 ROH 与 FROH** — `commands/03_ROH_command.txt`
   `--homozyg-density 1000 --homozyg-gap 1000 --homozyg-kb 1000 --homozyg-snp 30 --homozyg-window-het 1 --homozyg-window-missing 1 --homozyg-window-snp 50`；1,113 段 ROH（1.0–2.8 Mb）。**FROH = ROH 长度(kb) / 2,265,388 kb**（未修剪 bim 常染色体 18 条总跨度，实测；vendor Froh 列即此口径）。

5. **2.5 亲缘与家系** — `scripts/a5_dump_xlsx.py`、`a5_sensitivity.py`、`a5_part2_partition_fixed.py`
   GCTA VanRaden G 矩阵（LD 修剪 413,341 SNP，181 头）；三档阈值 0.05/0.10/0.15 复算可配母猪数与"其他"归属；17 家系/166 头次/交叉 54（84.4%）/独家 10 全部复现。**注意**：纯亲缘阈值 t≤0.10 时 64 公猪为单一连通分量，家系数依赖 NJ 拓扑判读（论文 4.1 已声明该口径）。

6. **2.1 测序质量与基因型级 GQ/DP 质量描述** — `scripts/gqdp_*.sh`、`gqdp_analyze.py`
   360 窗口（18 染色体 × 20 × 1 Mb）= 360 Mb（15.6% 常染色体），命中 4,984,688 SNP、约 18.05 亿基因型调用。浦东白猪（181 头）：GQ 均值 36.06/中位 30，GQ≥20 占 76.69%；DP 均值 9.98/中位 9，DP≥10 占 49.67%；缺失 0。与全基因组平均深度 10.53× 互洽。

7. **图 2/图 3 重绘与 3.3 逐头 ROH/FROH 统计** — `scripts/roh_froh_stats.py`、`scripts/plot_fig2_fig3.py`
   `roh_froh_stats.py` 解析检测方交付的 `Froh.xlsx`（181 头逐头 FROH）与 `roh.hom`（1,113 个 ROH 片段），输出 `results/froh_per_indiv.csv` 与 `results/roh_segments.csv`（已随仓库发布，性别判定以 64 公×117 母全配对表为准，芯片重复编号后缀 `_1` 已剥离）；`plot_fig2_fig3.py` 仅用这两个 CSV 即可复现论文图 2（逐头 FROH 降序条形图，公/母分色，参考线 0.0625 与 0.03）与图 3（A 长度分布、B 各染色体计数）。检测方交付文件（Froh.xlsx、roh.hom、maleVSfemale.csv）不在仓库内，可向作者索取。

8. **电子补充材料 附表 S1–S4** — `scripts/build_suppl_tables.py`
   输入检测方交付三表（`Froh.xlsx`、`maleVSfemale.csv`、`family_male.csv`），参数化生成投稿用 4 个 sheet：S1 样本信息与逐头 FROH（列值同源于 Froh.xlsx）；S2 家系归系名单（公猪 = family_male；母猪 = 与家系成员亲缘 ≥0.1 关联口径）；S3 公母选配速查表（7 488 对亲缘系数 + 0.05/0.1 两档建议）；S4 公猪归属家系与三档可配母猪数（0.05/0.1/0.15 逐对复算）。脚本内置论文口径断言（FROH 均值 0.00348、最大 0.0562、≥0.0625 0 头、≥0.03 3 头；三档最少 79/94/104；交叉 54/独家 10/头次 166），设 `COMPARE_XLSX` 可与已投稿表逐行集合比对——本仓库版本对投稿表的比对结果为 **4 个 sheet 全部一致（差异 0 行）**。依赖检测方交付文件，不在仓库内。

## 结果口径注意事项

- SNeP 输出表列 Ne 为**截断整数**（8/12/16/20/23），全精度 8.40/12.57/16.04/20.54/23.55；论文 headline 与不确定度均按全精度口径。
- FROH/Table 2 新旧结果**不可直接比较**（位点集合不同：旧口径含 LD 修剪，新口径为 13,367,276 未修剪 SNP）。
- 命令记录中的绝对路径（如 `/beegfs/project/...`）为检测方服务器工作路径，仅作参数示例，复现时需替换为本机路径。

## 版本

- **v1.2**（2026-12-11）：新增 `scripts/build_suppl_tables.py`（电子补充材料附表 S1–S4 全量重建：Froh.xlsx + maleVSfemale.csv + family_male.csv → 4 个 sheet，内置论文口径断言；设 `COMPARE_XLSX` 可与已投稿表逐行比对，实测 4 个 sheet 差异 0 行）；FROH 分母更正为实测未修剪常染色体跨度 2 265 388 kb（`commands/03`、README、`scripts/*` 口径统一）。
- **v1.1**（2026-12-11）：与论文修订版同步——新增图 2/图 3 重绘与逐头 FROH/ROH 段统计（`scripts/roh_froh_stats.py`、`scripts/plot_fig2_fig3.py`，`results/froh_per_indiv.csv`、`results/roh_segments.csv`）；节号映射更新（GQ/DP 归入 2.1）。
- v1.0（2026-12-11）：首次发布。

## 许可与引用

- 脚本与文档：MIT License（`scripts/`）、CC BY 4.0（`commands/`、`results/`）。
- 数据：按 NGDC GSA CRA090112 的使用条款；基因型中间数据归委托方与检测方共同所有。
- 引用：论文正式发表后请引用论文；命令行记录溯源见各文件头部注释。

通讯作者信息见论文题页。
