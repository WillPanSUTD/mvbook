[CmdletBinding()]
param()
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
$work = Join-Path $env:TEMP ("ja-font-preflight-" + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Force -Path $work | Out-Null

# Candidate (main, sans) JA font pairs, most-reliable-on-Windows first.
$candidates = @(
    @{ Main = 'Yu Mincho';          Sans = 'Yu Gothic' },
    @{ Main = 'Harano Aji Mincho';  Sans = 'Harano Aji Gothic' },
    @{ Main = 'MS Mincho';          Sans = 'MS Gothic' },
    @{ Main = 'Noto Serif CJK JP';  Sans = 'Noto Sans CJK JP' }
)

$chosen = $null
foreach ($c in $candidates) {
    $tex = @"
\documentclass{scrreprt}
\usepackage{xeCJK}
\setCJKmainfont{$($c.Main)}
\setCJKsansfont{$($c.Sans)}
\begin{document}
日本語テスト：機械視覚、閾値処理、点群。数式 `$x^{2}+\sigma`$。
\end{document}
"@
    $texPath = Join-Path $work 'probe.tex'
    Set-Content -Path $texPath -Value $tex -Encoding UTF8
    Push-Location $work
    try {
        # NOTE: capture stdout/stderr to a name distinct from xelatex's own
        # auto-generated transcript (probe.tex -> probe.log). Redirecting to
        # the same filename locks it before xelatex opens it for its own
        # log, causing "I can't write on file `probe.log'" regardless of
        # font availability.
        & xelatex -interaction=nonstopmode -halt-on-error probe.tex *> (Join-Path $work 'run-stdout.log')
        $ok = ($LASTEXITCODE -eq 0) -and (Test-Path (Join-Path $work 'probe.pdf'))
    } catch { $ok = $false }
    Pop-Location
    if ($ok) { $chosen = $c; break }
}

if (-not $chosen) {
    throw "No Japanese font resolved. Tried: $($candidates.Main -join ', '). Install one (e.g. MiKTeX 'haranoaji' package, or ensure Windows Yu Mincho/Yu Gothic present)."
}
Set-Content -Path (Join-Path $PSScriptRoot 'ja-font.txt') -Value $chosen.Main -Encoding ASCII
Write-Host "JA font locked: main='$($chosen.Main)' sans='$($chosen.Sans)' (probe PDF built OK)"
Write-Host "Wrote $($PSScriptRoot)\ja-font.txt"
exit 0
