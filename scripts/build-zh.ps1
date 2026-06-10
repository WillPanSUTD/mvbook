$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
# 不带 --to：_quarto.yml 中定义了 html+pdf 两种格式，一次渲染全部产出，
# 避免分两次渲染时后一次清掉前一次的产物
& (Join-Path $PSScriptRoot 'sync-figures.ps1')
quarto render (Join-Path $root 'zh')
Write-Host "zh build done -> $root\zh\_book"
