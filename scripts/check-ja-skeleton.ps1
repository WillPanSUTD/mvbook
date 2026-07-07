[CmdletBinding()]
param(
    [Parameter(Mandatory)][string]$Source,
    [Parameter(Mandatory)][string]$Target
)
$ErrorActionPreference = 'Stop'

function Get-Tokens($path) {
    $t = Get-Content -Raw -Encoding UTF8 $path
    $noDisp = [regex]::Replace($t, '(?s)\$\$.*?\$\$', '')
    [ordered]@{
        figpaths = [regex]::Matches($t, 'figures/[^\s)\]\}"]+')       | ForEach-Object { $_.Value }
        anchors  = [regex]::Matches($t, '\{#[^}]+\}')                 | ForEach-Object { $_.Value }
        refs     = [regex]::Matches($t, '@[A-Za-z][\w:\-]+')          | ForEach-Object { $_.Value }
        dispmath = [regex]::Matches($t, '(?s)\$\$.*?\$\$')            | ForEach-Object { ($_.Value -replace '\s+','') }
        inlmath  = [regex]::Matches($noDisp, '\$[^$\n]+\$')           | ForEach-Object { ($_.Value -replace '\s+','') }
        divattrs = [regex]::Matches($t, ':::+\s*\{[^}]*\}')           | ForEach-Object { ($_.Value -replace '\s+','') }
    }
}

$s = Get-Tokens $Source
$g = Get-Tokens $Target
$fail = $false
foreach ($k in $s.Keys) {
    $sv = @($s[$k]); $gv = @($g[$k])
    if ((($sv | Sort-Object) -join "`n") -ne (($gv | Sort-Object) -join "`n")) {
        $fail = $true
        $cmp = Compare-Object $sv $gv
        Write-Host "MISMATCH [$k]:"
        Write-Host "  only in source:" (($cmp | Where-Object SideIndicator -eq '<=').InputObject -join ' | ')
        Write-Host "  only in target:" (($cmp | Where-Object SideIndicator -eq '=>').InputObject -join ' | ')
    }
}

# Numeric multiset check — WARNING only (fullwidth digits normalized to ASCII).
function Get-Numbers($path) {
    $t = Get-Content -Raw -Encoding UTF8 $path
    $norm = -join ($t.ToCharArray() | ForEach-Object {
        $c = [int][char]$_
        if ($c -ge 0xFF10 -and $c -le 0xFF19) { [char]($c - 0xFF10 + 0x30) } else { $_ }
    })
    [regex]::Matches($norm, '\d+(?:\.\d+)?') | ForEach-Object { $_.Value }
}
$sn = @(Get-Numbers $Source | Sort-Object)
$gn = @(Get-Numbers $Target | Sort-Object)
if (($sn -join ',') -ne ($gn -join ',')) {
    $cmp = Compare-Object $sn $gn
    Write-Host "WARNING [numbers]: numeric multiset differs (review for dropped/changed values):"
    Write-Host "  only in source:" (($cmp | Where-Object SideIndicator -eq '<=').InputObject -join ' | ')
    Write-Host "  only in target:" (($cmp | Where-Object SideIndicator -eq '=>').InputObject -join ' | ')
}

if ($fail) { Write-Host "skeleton preservation FAILED for $Target"; exit 1 }
Write-Host "skeleton OK: $Target matches $Source"
exit 0
