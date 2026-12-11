# Regenerate paper Fig.2 / Fig.3 from shipped CSVs (author-run wrapper).
# Writes BOTH figure directories used by the manuscript and the vendor report.
$ErrorActionPreference = 'Stop'
$repo = Split-Path -Parent $MyInvocation.MyCommand.Path
$figs = @(
  "E:\我的文档\课题研究\2024沪芯项目\paper_review\figures",
  "E:\我的文档\课题研究\2024沪芯项目\康普森数据\KPSNY032026009C_上海市动物疫病预防控制中心_保种分析_重测序_分析报告_2026_11_13--浦东白猪\figures"
)
$env:FIG_DATA = Join-Path $repo 'results'
foreach ($d in $figs) {
  Write-Host "== Rendering into $d =="
  $env:FIG_DIR = $d
  python (Join-Path $repo 'scripts\plot_fig2_fig3.py')
  if ($LASTEXITCODE -ne 0) { Write-Host "FAILED (exit $LASTEXITCODE) for $d" -ForegroundColor Red; Read-Host 'Press Enter to exit'; exit 1 }
}
Write-Host ''
Write-Host '== Output files (check LastWriteTime) =='
foreach ($d in $figs) {
  foreach ($f in 'fig2_froh_individual.png', 'fig3_roh_distribution.png') {
    $i = Get-Item (Join-Path $d $f)
    Write-Host ("{0}  LastWrite={1:yyyy-MM-dd HH:mm:ss}  Size={2} B" -f $i.FullName, $i.LastWriteTime, $i.Length)
  }
}
Read-Host 'Done. Press Enter to exit'
