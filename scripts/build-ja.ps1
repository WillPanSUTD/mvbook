$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
& (Join-Path $PSScriptRoot 'sync-figures.ps1')
quarto render (Join-Path $root 'ja')
Write-Host "ja build done -> $root\ja\_book"
