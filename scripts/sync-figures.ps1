# 把根目录共享 figures 同步进 zh/ 和 en/ 项目内（gitignored），
# 使 Quarto 将图片作为项目资源拷贝进 _book/
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
foreach ($lang in 'zh','en','ja') {
    robocopy (Join-Path $root 'figures') (Join-Path $root "$lang\figures") /MIR /NJH /NJS /NDL /NFL | Out-Null
    if ($LASTEXITCODE -ge 8) { throw "robocopy failed ($LASTEXITCODE)" }
}
$global:LASTEXITCODE = 0
Write-Host "figures synced into zh/ and en/"