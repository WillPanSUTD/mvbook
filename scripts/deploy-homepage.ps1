[CmdletBinding()]
param(
    [string]$DestRoot = 'F:\WillPAN',
    [switch]$SkipRender
)
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent   # mvbook repo root

# 1. Render both books (HTML + PDF) unless reusing existing output
if (-not $SkipRender) {
    & (Join-Path $PSScriptRoot 'build-en.ps1')
    & (Join-Path $PSScriptRoot 'build-zh.ps1')
    & (Join-Path $PSScriptRoot 'build-ja.ps1')
}

# 2. Resolve source _book dirs
$enBook = Join-Path $root 'en\_book'
$zhBook = Join-Path $root 'zh\_book'
$jaBook = Join-Path $root 'ja\_book'
foreach ($b in @($enBook, $zhBook, $jaBook)) {
    if (-not (Test-Path $b)) { throw "Rendered book not found: $b (run without -SkipRender first)" }
}

# 3. Prepare destination
$bookDest = Join-Path $DestRoot 'static\book'
New-Item -ItemType Directory -Force -Path $bookDest | Out-Null

# 4. Mirror HTML sites; exclude the in-book PDF (ASCII copies published at parent)
function Invoke-Mirror($src, $dst) {
    robocopy $src $dst /MIR /XF *.pdf *.qmd *.cpp *.h *.hpp /NFL /NDL /NJH /NJS /NP | Out-Null
    if ($LASTEXITCODE -ge 8) { throw "robocopy failed ($LASTEXITCODE): $src -> $dst" }
}
Invoke-Mirror $enBook (Join-Path $bookDest 'en')
Invoke-Mirror $zhBook (Join-Path $bookDest 'zh')
Invoke-Mirror $jaBook (Join-Path $bookDest 'ja')

# 5. Copy + ASCII-rename the single PDF from each _book
function Copy-BookPdf($srcBook, $destName) {
    $pdf = Get-ChildItem -Path $srcBook -Filter *.pdf | Sort-Object Name | Select-Object -First 1
    if (-not $pdf) { throw "No PDF found in $srcBook" }
    Copy-Item $pdf.FullName (Join-Path $bookDest $destName) -Force
}
Copy-BookPdf $enBook 'machine-vision-algorithms-en.pdf'
Copy-BookPdf $zhBook 'machine-vision-algorithms-zh.pdf'
Copy-BookPdf $jaBook 'machine-vision-algorithms-ja.pdf'

# 6. Refresh chooser page from the version-controlled template
Copy-Item (Join-Path $PSScriptRoot 'homepage\book-index.html') (Join-Path $bookDest 'index.html') -Force

# 7. Guard: no source files leaked into the published tree
$leak = Get-ChildItem -Path $bookDest -Recurse -Include *.qmd,*.cpp,*.h,*.hpp -ErrorAction SilentlyContinue
if ($leak) { throw "Source files leaked into ${bookDest}:`n$($leak.FullName -join "`n")" }

Write-Host "Deployed book -> $bookDest"
Write-Host ""
Write-Host "To publish, in $DestRoot :"
Write-Host "  git add static/book config/_default/menus.yaml content"
Write-Host "  git commit -m 'content: publish machine-vision book (HTML + PDF)'"
Write-Host "  git push   # then run your usual Hugo -> github.io deploy"

exit 0
