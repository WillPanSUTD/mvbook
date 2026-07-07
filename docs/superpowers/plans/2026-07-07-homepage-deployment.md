# Homepage Deployment Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Publish the rendered bilingual book (HTML + PDF, zh + en) on the author's Hugo homepage at `/book/`, without exposing any `.qmd`/C++ source.

**Architecture:** A PowerShell script in the `mvbook` repo renders both books and copies only the rendered `_book/` HTML + ASCII-renamed PDFs into the **private** `WillPAN` Hugo repo's `static/book/{en,zh}`. Hugo folds `static/` into `public/`, which deploys to the **public** `github.io` site. A top-nav "Book" item points to a small bilingual chooser page. The book source stays in the private `mvbook` repo.

**Tech Stack:** PowerShell 7, robocopy, Quarto (existing `build-en.ps1`/`build-zh.ps1`), Hugo 0.126.3 (Hugo Blox), static HTML/CSS.

## Global Constraints

- Only rendered output (HTML + PDF) may reach the homepage; no `.qmd`, `.cpp`, `.h`, `.hpp` may appear under `F:\WillPAN\static\` or `public/`.
- Platform: Windows, PowerShell 7 (`pwsh`). Scripts use `$ErrorActionPreference = 'Stop'`.
- Homepage baseURL is root (`https://WillPanSUTD.github.io/`); chooser links are **relative** so they survive any baseURL prefix.
- PDF published names are ASCII: `machine-vision-algorithms-en.pdf`, `machine-vision-algorithms-zh.pdf`.
- Follow the existing `menus.yaml` pattern: literal `name:` (no i18n on menu labels).
- The deploy script never auto-commits or auto-pushes the homepage repo — it prints the git commands for the author to run.
- robocopy success is exit code `< 8` (0–7 are success bit-flags); treat `>= 8` as failure.
- Two git repos are touched: `mvbook` (E:\openSourceProject\mvbook — the script + template + plan) and `WillPAN` (F:\WillPAN — menus, url_book fix, published `static/book`). Commit each in its own repo.

---

### Task 1: Bilingual chooser page template

**Files:**
- Create: `E:\openSourceProject\mvbook\scripts\homepage\book-index.html`

**Interfaces:**
- Consumes: nothing.
- Produces: a self-contained static HTML file the deploy script copies to `F:\WillPAN\static\book\index.html` (served at `/book/`). Relative links: `en/`, `zh/`, `machine-vision-algorithms-en.pdf`, `machine-vision-algorithms-zh.pdf`.

- [ ] **Step 1: Create the chooser page**

Create `E:\openSourceProject\mvbook\scripts\homepage\book-index.html`:

```html
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Machine Vision Algorithms — Principles and Industrial Practice</title>
  <style>
    :root { color-scheme: light dark; }
    body { margin: 0; font-family: system-ui, -apple-system, "Segoe UI", "Microsoft YaHei", sans-serif;
           display: flex; min-height: 100vh; align-items: center; justify-content: center;
           background: #f7f7f8; color: #1a1a1a; }
    @media (prefers-color-scheme: dark) { body { background: #16181d; color: #e8e8ea; } }
    main { max-width: 640px; padding: 2.5rem 1.5rem; text-align: center; }
    h1 { font-size: 1.6rem; margin: 0 0 .3rem; line-height: 1.3; }
    h2 { font-size: 1.05rem; font-weight: 500; margin: 0 0 1.75rem; opacity: .75; }
    .lang { margin: 1.5rem 0; }
    .lang h3 { font-size: .8rem; letter-spacing: .08em; text-transform: uppercase;
               opacity: .55; margin: 0 0 .6rem; }
    a.btn { display: inline-block; margin: .3rem; padding: .6rem 1.25rem; border-radius: 8px;
            text-decoration: none; font-weight: 600; font-size: .95rem;
            background: #2b6cb0; color: #fff; }
    a.btn.pdf { background: transparent; color: #2b6cb0; border: 1.5px solid #2b6cb0; }
    a.btn:hover { opacity: .9; }
    footer { margin-top: 2rem; font-size: .8rem; opacity: .6; }
    footer a { color: inherit; }
  </style>
</head>
<body>
  <main>
    <h1>Machine Vision Algorithms<br>机器视觉算法——原理与工业实践</h1>
    <h2>Principles and Industrial Practice · 潘威 (Will Pan)</h2>

    <div class="lang">
      <h3>English</h3>
      <a class="btn" href="en/">Read online</a>
      <a class="btn pdf" href="machine-vision-algorithms-en.pdf">Download PDF</a>
    </div>

    <div class="lang">
      <h3>中文</h3>
      <a class="btn" href="zh/">在线阅读</a>
      <a class="btn pdf" href="machine-vision-algorithms-zh.pdf">下载 PDF</a>
    </div>

    <footer>
      <a href="/">← Back to homepage</a>
    </footer>
  </main>
</body>
</html>
```

- [ ] **Step 2: Verify it is valid, self-contained HTML**

Run: `pwsh -c "$h = Get-Content -Raw 'E:\openSourceProject\mvbook\scripts\homepage\book-index.html'; if ($h -match 'href=\"en/\"' -and $h -match 'href=\"zh/\"' -and $h -match 'machine-vision-algorithms-en.pdf' -and $h -match 'machine-vision-algorithms-zh.pdf' -and $h -notmatch 'http://|https://cdn') { 'OK' } else { throw 'chooser links wrong' }"`
Expected: `OK` (all four relative links present, no external CDN dependency).

- [ ] **Step 3: Commit**

```bash
cd /e/openSourceProject/mvbook
git add scripts/homepage/book-index.html
git commit -m "feat(deploy): bilingual chooser page for /book/"
```

---

### Task 2: Deploy script

**Files:**
- Create: `E:\openSourceProject\mvbook\scripts\deploy-homepage.ps1`

**Interfaces:**
- Consumes: `scripts\build-en.ps1`, `scripts\build-zh.ps1` (existing; each renders HTML+PDF into `en\_book` / `zh\_book`). `scripts\homepage\book-index.html` (Task 1). The single `*.pdf` inside each `_book`.
- Produces: populated `<DestRoot>\static\book\` with `en\`, `zh\`, `index.html`, and the two ASCII PDFs. Params: `-DestRoot` (default `F:\WillPAN`), `-SkipRender` (reuse existing `_book`).

- [ ] **Step 1: Write the deploy script**

Create `E:\openSourceProject\mvbook\scripts\deploy-homepage.ps1`:

```powershell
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
}

# 2. Resolve source _book dirs
$enBook = Join-Path $root 'en\_book'
$zhBook = Join-Path $root 'zh\_book'
foreach ($b in @($enBook, $zhBook)) {
    if (-not (Test-Path $b)) { throw "Rendered book not found: $b (run without -SkipRender first)" }
}

# 3. Prepare destination
$bookDest = Join-Path $DestRoot 'static\book'
New-Item -ItemType Directory -Force -Path $bookDest | Out-Null

# 4. Mirror HTML sites; exclude the in-book PDF (ASCII copies published at parent)
function Invoke-Mirror($src, $dst) {
    robocopy $src $dst /MIR /XF *.pdf /NFL /NDL /NJH /NJS /NP | Out-Null
    if ($LASTEXITCODE -ge 8) { throw "robocopy failed ($LASTEXITCODE): $src -> $dst" }
}
Invoke-Mirror $enBook (Join-Path $bookDest 'en')
Invoke-Mirror $zhBook (Join-Path $bookDest 'zh')

# 5. Copy + ASCII-rename the single PDF from each _book
function Copy-BookPdf($srcBook, $destName) {
    $pdf = Get-ChildItem -Path $srcBook -Filter *.pdf | Select-Object -First 1
    if (-not $pdf) { throw "No PDF found in $srcBook" }
    Copy-Item $pdf.FullName (Join-Path $bookDest $destName) -Force
}
Copy-BookPdf $enBook 'machine-vision-algorithms-en.pdf'
Copy-BookPdf $zhBook 'machine-vision-algorithms-zh.pdf'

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
```

- [ ] **Step 2: Run the script against a scratch dir (reusing existing _book), verify outputs**

The current `en\_book` and `zh\_book` already exist from prior renders, so `-SkipRender` works.

Run:
```bash
pwsh -c "\$s='C:\Users\willpan\AppData\Local\Temp\claude\E--openSourceProject-mvbook\a1558e80-8c95-4aad-b837-5fe06c1880c9\scratchpad\deploytest'; Remove-Item \$s -Recurse -Force -ErrorAction SilentlyContinue; & 'E:\openSourceProject\mvbook\scripts\deploy-homepage.ps1' -DestRoot \$s -SkipRender; 'exit=' + \$LASTEXITCODE"
```
Expected: prints `Deployed book -> ...\deploytest\static\book` and the git hint; no error.

- [ ] **Step 3: Assert the published tree is correct and leak-free**

Run:
```bash
pwsh -c "\$b='C:\Users\willpan\AppData\Local\Temp\claude\E--openSourceProject-mvbook\a1558e80-8c95-4aad-b837-5fe06c1880c9\scratchpad\deploytest\static\book'; foreach (\$f in 'en\index.html','zh\index.html','index.html','machine-vision-algorithms-en.pdf','machine-vision-algorithms-zh.pdf') { if (-not (Test-Path (Join-Path \$b \$f))) { throw \"missing \$f\" } }; \$leak = Get-ChildItem \$b -Recurse -Include *.qmd,*.cpp,*.h,*.hpp -ErrorAction SilentlyContinue; if (\$leak) { throw 'LEAK' }; \$cjkpdf = Get-ChildItem \$b -Recurse -Filter '*.pdf' | Where-Object { \$_.Name -notmatch '^machine-vision' }; if (\$cjkpdf) { throw 'unexpected CJK-named PDF in tree' }; 'ALL GOOD'"
```
Expected: `ALL GOOD` (all five files exist, no source leak, no stray CJK-named PDF).

- [ ] **Step 4: Commit**

```bash
cd /e/openSourceProject/mvbook
git add scripts/deploy-homepage.ps1
git commit -m "feat(deploy): idempotent deploy-homepage.ps1 (render + mirror + PDF + chooser)"
```

---

### Task 3: Wire the homepage and publish (real deploy)

**Files:**
- Modify: `F:\WillPAN\config\_default\menus.yaml` (add "Book" nav item)
- Modify: `F:\WillPAN\content\project\opt-scivision-sdk\index.md` (repoint `url_book`); also any `content\zh` / `content\ja` copy of it.
- Create (generated): `F:\WillPAN\static\book\**` via the deploy script.

**Interfaces:**
- Consumes: `deploy-homepage.ps1` (Task 2), the existing fresh `en\_book`/`zh\_book`.
- Produces: a Hugo site that builds with `/book/` served. Commit lands in the `WillPAN` repo (not pushed).

- [ ] **Step 1: Add the "Book" nav item**

Edit `F:\WillPAN\config\_default\menus.yaml` — append under `main:` (after the Teaching entry):

```yaml
  - name: Book
    url: /book/
    weight: 35
```

- [ ] **Step 2: Repoint the stale SciVision book link**

Find every `url_book` pointing at the private repo:

Run: `pwsh -c "Get-ChildItem 'F:\WillPAN\content' -Recurse -Filter index.md | Select-String -Pattern 'url_book.*mvbook' | ForEach-Object Path | Sort-Object -Unique"` (note the actual file paths in output).

In each matching `index.md`, change:
```yaml
url_book: "https://github.com/WillPanSUTD/mvbook"
```
to:
```yaml
url_book: "/book/"
```

Verify none remain:
Run: `pwsh -c "if (Get-ChildItem 'F:\WillPAN\content' -Recurse -Filter *.md | Select-String -Pattern 'github.com/WillPanSUTD/mvbook') { throw 'stale private-repo link still present' } else { 'no stale links' }"`
Expected: `no stale links`.

- [ ] **Step 3: Run the real deploy into the homepage**

Reuse the fresh `_book` outputs (already built with author metadata this session):

Run: `pwsh -c "& 'E:\openSourceProject\mvbook\scripts\deploy-homepage.ps1' -SkipRender; 'exit=' + \$LASTEXITCODE"`
Expected: `Deployed book -> F:\WillPAN\static\book` and the git hint, no error.
(For a from-scratch publish later, run the same command **without** `-SkipRender` to re-render first.)

- [ ] **Step 4: Build the Hugo site and verify /book/ is published and leak-free**

Run:
```bash
pwsh -c "Set-Location 'F:\WillPAN'; hugo --gc --minify; 'hugo exit=' + \$LASTEXITCODE"
```
Expected: `hugo exit=0`.

Then assert the published output:
```bash
pwsh -c "\$p='F:\WillPAN\public\book'; foreach (\$f in 'index.html','en\index.html','zh\index.html','machine-vision-algorithms-en.pdf','machine-vision-algorithms-zh.pdf') { if (-not (Test-Path (Join-Path \$p \$f))) { throw \"missing public\book\\\$f\" } }; \$leak = Get-ChildItem 'F:\WillPAN\public' -Recurse -Include *.qmd,*.cpp,*.h,*.hpp -ErrorAction SilentlyContinue; if (\$leak) { throw 'SOURCE LEAK in public/' }; if (-not (Select-String -Path 'F:\WillPAN\public\index.html' -Pattern '/book/' -Quiet)) { throw 'Book nav link not in homepage' }; 'PUBLISHED OK'"
```
Expected: `PUBLISHED OK` (chooser + both book sites + both PDFs present in `public/book/`, no source leaked, "Book" nav link rendered on the homepage).

- [ ] **Step 5: Stage and commit in the homepage repo (do NOT push automatically)**

```bash
cd /f/WillPAN
git add static/book config/_default/menus.yaml content
git status   # review what will be committed
git commit -m "content: publish machine-vision book (HTML + PDF) at /book/ and add Book nav"
```

Leave the push to the author (their homepage → github.io deploy is their call). Report the commit hash and remind them to `git push` + run their usual Hugo deploy when ready.

---

## Notes for the executor

- **Re-running after figure/cover upgrades:** once the pending figure work (Tasks 4–9 in `2026-07-06-figures-author-cover.md`) and the AI cover land, just re-run `deploy-homepage.ps1` (without `-SkipRender`) and repeat Task 3 Steps 4–5 to refresh the published copy. `robocopy /MIR` keeps the tree clean.
- **Adding the cover to the chooser later:** when the cover image exists, drop it into `scripts\homepage\` and add an `<img>` above the `<h1>` in `book-index.html`; the deploy script republishes it automatically.
- **Homepage branch:** the `WillPAN` repo is currently on branch `INITIAL`; commit there, but confirm the branch/remote before pushing.
