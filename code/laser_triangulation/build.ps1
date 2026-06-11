$ErrorActionPreference = 'Stop'
. (Join-Path (Split-Path $PSScriptRoot -Parent) 'common\sci_env.ps1')
$figDir = Join-Path (Split-Path (Split-Path $PSScriptRoot -Parent) -Parent) 'figures\laser_triangulation'
New-Item -ItemType Directory -Force $figDir | Out-Null
$exe = Build-SciExample -SrcDir $PSScriptRoot -Libs @('SciData.lib','Sci3DData.lib','SciSv3DLaserTriangle.lib')
Push-Location $PSScriptRoot
try { Invoke-SciExample -Exe $exe } finally { Pop-Location }