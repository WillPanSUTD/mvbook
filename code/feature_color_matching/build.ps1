$ErrorActionPreference = 'Stop'
. (Join-Path (Split-Path $PSScriptRoot -Parent) 'common\sci_env.ps1')
$figDir = Join-Path (Split-Path (Split-Path $PSScriptRoot -Parent) -Parent) 'figures\feature_color_matching'
New-Item -ItemType Directory -Force $figDir | Out-Null
$exe = Build-SciExample -SrcDir $PSScriptRoot -Libs @('SciData.lib','SciSvFeatureMatch.lib','SciSvColorMatch.lib')
Push-Location $PSScriptRoot
try { Invoke-SciExample -Exe $exe } finally { Pop-Location }