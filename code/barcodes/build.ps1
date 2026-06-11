$ErrorActionPreference = 'Stop'
. (Join-Path (Split-Path $PSScriptRoot -Parent) 'common\sci_env.ps1')
$figDir = Join-Path (Split-Path (Split-Path $PSScriptRoot -Parent) -Parent) 'figures\barcodes'
New-Item -ItemType Directory -Force $figDir | Out-Null
$exe = Build-SciExample -SrcDir $PSScriptRoot -Libs @('SciData.lib','SciSvFilter.lib','SciSvSampling.lib','SciSvBarCode.lib','SciSvMatrixCode.lib')
Push-Location $PSScriptRoot
try { Invoke-SciExample -Exe $exe -Args @("$script:SDK\testImage\BarCode.bmp") } finally { Pop-Location }
# 注意：SDK 的 PNG 编码字节级不确定（像素内容相同）。重跑后若 git 显示 figures 变更，
# 可用 git restore figures 恢复，不必提交字节差异。