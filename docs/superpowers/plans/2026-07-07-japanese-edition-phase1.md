# Japanese Edition — Phase 1 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Stand up a working Japanese (`ja/`) Quarto edition toolchain — proven end-to-end by building a clean JA PDF of a 7-file pilot — without touching the live deploy/chooser/nav.

**Architecture:** Add a third parallel `ja/` Quarto project mirroring `zh/`, translating only prose/captions via an LLM (from the parallel zh+en source, glossary-guided) while preserving every ID/ref/figure-path/math/number verbatim. Prove the xeCJK Japanese PDF toolchain on the smallest content first, then grow the pilot chapter-by-chapter, each gated by an automated skeleton-preservation check + a clean build.

**Tech Stack:** Quarto 1.7.29, MiKTeX xelatex + xeCJK, PowerShell 7, robocopy, an LLM chat MCP (translation), a Japanese OS font (Yu Mincho/Yu Gothic or Harano Aji).

## Global Constraints

- **Preserve the scaffolding verbatim** in every translated file: cross-ref anchors `{#…}`, references `@…`, figure paths `figures/…`, inline/display math `$…$`/`$$…$$`, fenced code blocks, Quarto fenced-div attributes `::: {…}`, and **all numeric values**. Only prose paragraphs, figure captions, headings text, table cell text, and titles are translated.
- Editions stay parallel: the JA chapter list, IDs, refs, and figure paths match the zh source exactly.
- Do **not** modify `en/` or `zh/`, `scripts/deploy-homepage.ps1`, `scripts/homepage/book-index.html`, or the homepage nav — those are Phase 2.
- PDF: `pdf-engine: xelatex`, `documentclass: scrreprt`, Japanese CJK via `\usepackage{xeCJK}` (NOT `ctex`). The JA font is whatever Task 1 locks in.
- Platform: Windows, PowerShell 7 (`pwsh`); scripts use `$ErrorActionPreference = 'Stop'`. robocopy success is exit `< 8`.
- Translation source = both `zh/<file>` and `en/<file>` in parallel, guided by `references/glossary-ja.tsv`. Author review of the pilot is the Phase-1 exit gate.
- Files are UTF-8. Commit each task in the `mvbook` repo (`E:\openSourceProject\mvbook`) on the current branch; do not create/switch branches.

---

### Task 1: Lock the Japanese PDF font (xeCJK preflight)

**Files:**
- Create: `scripts/ja-font-preflight.ps1`

**Interfaces:**
- Consumes: nothing.
- Produces: a validated JA font family name written to `scripts/ja-font.txt` (one line, e.g. `Yu Mincho`), and a proven `\setCJKmainfont`/`\setCJKsansfont` pair. Later tasks read `scripts/ja-font.txt` to fill `ja/_quarto.yml`.

- [ ] **Step 1: Write the preflight script**

Create `scripts/ja-font-preflight.ps1`:

```powershell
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
日本語テスト：機械視覚、閾値処理、点群。数式 \$x^{2}+\sigma\$。
\end{document}
"@
    $texPath = Join-Path $work 'probe.tex'
    Set-Content -Path $texPath -Value $tex -Encoding UTF8
    Push-Location $work
    try {
        & xelatex -interaction=nonstopmode -halt-on-error probe.tex *> (Join-Path $work 'probe.log')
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
```

- [ ] **Step 2: Run the preflight**

Run: `pwsh scripts/ja-font-preflight.ps1`
Expected: prints `JA font locked: main='…' sans='…' (probe PDF built OK)` and writes `scripts/ja-font.txt`. (First xelatex run may pause while MiKTeX auto-installs `xeCJK`; allow it.)

- [ ] **Step 3: Confirm the locked font**

Run: `pwsh -c "Get-Content scripts/ja-font.txt"`
Expected: a single font family name (most likely `Yu Mincho` on this Windows 11 box).

- [ ] **Step 4: Commit**

```bash
git add scripts/ja-font-preflight.ps1 scripts/ja-font.txt
git commit -m "feat(ja): lock Japanese PDF font via xeCJK preflight probe"
```

---

### Task 2: Skeleton-preservation checker + glossary seed + engine bake-off

**Files:**
- Create: `scripts/check-ja-skeleton.ps1`
- Create: `references/glossary-ja.tsv`
- Create: `scripts/translate-ja-prompt.md` (canonical translation prompt)
- Create (scratch, not committed): a bake-off sample under the session scratchpad

**Interfaces:**
- Consumes: `zh/<file>.qmd` sources.
- Produces:
  - `scripts/check-ja-skeleton.ps1 -Source <zh file> -Target <ja file>` → exit 0 + `skeleton OK: …` when all token classes (figpaths, anchors, refs, inline math, display math, div attrs) match as sorted multisets; exit 1 + `MISMATCH […]` otherwise; a `WARNING [numbers]` line (non-fatal) if numeric multisets differ.
  - `references/glossary-ja.tsv` — tab-separated `zh<TAB>en<TAB>ja` term table.
  - `scripts/translate-ja-prompt.md` — the exact prompt every translation task uses.
  - A recorded engine choice (written into `scripts/translate-ja-prompt.md`'s header) for Phase-2 default.

- [ ] **Step 1: Write the skeleton checker**

Create `scripts/check-ja-skeleton.ps1`:

```powershell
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
        refs     = [regex]::Matches($t, '@[A-Za-z][\w:.\-]+')         | ForEach-Object { $_.Value }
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
```

- [ ] **Step 2: Unit-test the checker on crafted good/bad samples**

Create two tiny fixtures and verify PASS vs FAIL. Run:
```bash
pwsh -c "
\$sp = 'C:\Users\willpan\AppData\Local\Temp\claude\E--openSourceProject-mvbook\a1558e80-8c95-4aad-b837-5fe06c1880c9\scratchpad'
Set-Content \$sp\src.qmd -Encoding UTF8 -Value '# Title {#sec-x}`nSee @fig-a. `$x^2`$`n![cap](figures/x/y.png){#fig-a}`nValue 42.'
Set-Content \$sp\good.qmd -Encoding UTF8 -Value '# 題名 {#sec-x}`n@fig-a を参照。 `$x^2`$`n![キャプション](figures/x/y.png){#fig-a}`n値 42。'
Set-Content \$sp\bad.qmd  -Encoding UTF8 -Value '# 題名 {#sec-x}`n@fig-a を参照。 `$x^3`$`n![キャプション](figures/x/z.png){#fig-a}`n値 43。'
Write-Host '--- good (expect exit 0) ---'; pwsh scripts/check-ja-skeleton.ps1 -Source \$sp\src.qmd -Target \$sp\good.qmd; Write-Host ('exit=' + \$LASTEXITCODE)
Write-Host '--- bad (expect exit 1, MISMATCH figpaths+inlmath, WARNING numbers) ---'; pwsh scripts/check-ja-skeleton.ps1 -Source \$sp\src.qmd -Target \$sp\bad.qmd; Write-Host ('exit=' + \$LASTEXITCODE)
"
```
Expected: good → `skeleton OK` + `exit=0`; bad → `MISMATCH [figpaths]` and `MISMATCH [inlmath]` + `skeleton preservation FAILED` + `exit=1` (and a `WARNING [numbers]`).

- [ ] **Step 3: Seed the glossary**

Create `references/glossary-ja.tsv` (tab-separated; header line then core terms). Use literal TAB characters:

```
zh	en	ja
机器视觉	machine vision	マシンビジョン
阈值分割	thresholding	閾値処理
灰度	grayscale	グレースケール
卷积	convolution	畳み込み
边缘检测	edge detection	エッジ検出
形态学	morphology	モルフォロジー
标定	calibration	キャリブレーション
点云	point cloud	点群
立体视觉	stereo vision	ステレオビジョン
结构光	structured light	構造化光
光度立体	photometric stereo	照度差ステレオ
平坦度	flatness	平面度
前景	foreground	前景
背景	background	背景
像素	pixel	画素
直方图	histogram	ヒストグラム
特征	feature	特徴
匹配	matching	マッチング
缺陷检测	defect detection	欠陥検出
轮廓	contour	輪郭
```

- [ ] **Step 4: Write the canonical translation prompt**

Create `scripts/translate-ja-prompt.md`:

```markdown
# JA translation prompt (Phase 1)

**Chosen engine (Phase-2 default):** <FILL IN AFTER BAKE-OFF, Step 6>

Given a chapter's Chinese source, its parallel English source, and the glossary,
produce the Japanese `.qmd`. Rules (non-negotiable):

1. Translate ONLY natural-language text: prose, figure captions, headings text,
   table cell text, front-matter title. Produce fluent, technical Japanese (です・ます
   or である consistent with a textbook; match the register of the zh/en).
2. Copy these VERBATIM, never translate or reorder them:
   - anchors `{#...}`, references `@...`
   - figure/asset paths `figures/...`
   - inline/display math `$...$`, `$$...$$`
   - fenced code blocks and inline `code`
   - Quarto fenced-div lines `::: {...}` and their attributes
3. Preserve EVERY number exactly as written.
4. Preserve the line/paragraph/blank-line structure and the heading levels.
5. Use the glossary term for any listed term; do not invent inconsistent variants.
6. Output ONLY the translated `.qmd` content — no commentary, no code fences around it.

Inputs are provided as: [ZH]\n<zh file>\n[EN]\n<en file>\n[GLOSSARY]\n<tsv>.
```

- [ ] **Step 5: Run the engine bake-off on one pilot section**

Translate the first ~2 sections of `zh/thresholding.qmd` (+ `en/thresholding.qmd`) through **two** candidate chat MCP engines — `mcp__qwen__chat` and `mcp__doubao__chat` (both strong at CJK; substitute another chat MCP or the `codex`/GPT MCP if the author prefers) — using the prompt in `scripts/translate-ja-prompt.md`. Write each output to the session scratchpad (`…/scratchpad/bakeoff-qwen.qmd`, `…/scratchpad/bakeoff-doubao.qmd`). Run `scripts/check-ja-skeleton.ps1` against each vs the zh source and report the results plus both texts for the author to compare.

Expected: both outputs pass the skeleton check (or the differences are reported); the author (controller) picks the better engine.

- [ ] **Step 6: Record the chosen engine and commit**

Fill the `<FILL IN…>` line in `scripts/translate-ja-prompt.md` with the engine the author picked.

```bash
git add scripts/check-ja-skeleton.ps1 references/glossary-ja.tsv scripts/translate-ja-prompt.md
git commit -m "feat(ja): skeleton checker, glossary seed, translation prompt + engine choice"
```
(The scratchpad bake-off files are outside the repo and are not committed.)

---

### Task 3: Bootstrap the ja/ project + translate index (toolchain end-to-end)

**Files:**
- Create: `ja/_quarto.yml`
- Create: `ja/mvbook.css`
- Create: `scripts/build-ja.ps1`
- Modify: `scripts/sync-figures.ps1` (add `ja` to the language loop)
- Create: `ja/index.qmd` (translated)

**Interfaces:**
- Consumes: `scripts/ja-font.txt` (Task 1), the prompt + checker + glossary (Task 2), `zh/index.qmd` + `en/index.qmd`.
- Produces: `pwsh scripts/build-ja.ps1` → `ja/_book/` with HTML + a JA PDF. `ja/_quarto.yml` chapter list currently = `[index.qmd]`.

- [ ] **Step 1: Extend sync-figures to include ja**

Modify `scripts/sync-figures.ps1` line 5 — change the loop to include `ja`:

```powershell
foreach ($lang in 'zh','en','ja') {
```
(everything else in that file unchanged.)

- [ ] **Step 2: Create the JA Quarto config**

Create `ja/_quarto.yml` — clone of `zh/_quarto.yml` with: JA title, `lang: ja` under html, xeCJK PDF header using the font from `scripts/ja-font.txt` (this example assumes `Yu Mincho`/`Yu Gothic`; substitute the locked font + its sans pair), and the **pilot chapter list starting with only `index.qmd`**:

```yaml
project:
  type: book

book:
  title: マシンビジョンアルゴリズム——原理と産業実践
  author:
    - name: 潘威 (Will Pan)
      orcid: 0000-0002-0933-2453
      affiliations:
        - name: OPT Machine Vision
  chapters:
    - index.qmd
  sidebar:
    style: floating
    collapse-level: 2
    search: true
  page-navigation: true

bibliography:
  - ../references/all.bib

format:
  html:
    lang: ja
    css: mvbook.css
    toc-depth: 3
    fig-align: center
    lightbox: true
    theme:
      light: cosmo
      dark: darkly
  pdf:
    pdf-engine: xelatex
    latex-tinytex: false
    documentclass: scrreprt
    toc: true
    toc-depth: 2
    keep-tex: false
    include-in-header:
      text: |
        \usepackage{xeCJK}
        \setCJKmainfont{Yu Mincho}
        \setCJKsansfont{Yu Gothic}
        \usepackage{rotating}
        \usepackage{booktabs}
```

- [ ] **Step 3: Copy the shared CSS**

Run: `pwsh -c "Copy-Item zh/mvbook.css ja/mvbook.css -Force"`

- [ ] **Step 4: Create the JA build script**

Create `scripts/build-ja.ps1` (clone of `build-zh.ps1`):

```powershell
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
& (Join-Path $PSScriptRoot 'sync-figures.ps1')
quarto render (Join-Path $root 'ja')
Write-Host "ja build done -> $root\ja\_book"
```

- [ ] **Step 5: Translate index.qmd**

Using the chosen engine (Task 2) and `scripts/translate-ja-prompt.md`, translate `zh/index.qmd` + `en/index.qmd` → `ja/index.qmd`. The `## 关于作者`/`## About the Author` section becomes `## 著者について {.unnumbered}`; the title heading `# 前言 {.unnumbered}` becomes a natural JA equivalent (e.g. `# まえがき {.unnumbered}`). Keep the `{.unnumbered}` attributes verbatim.

- [ ] **Step 6: Verify skeleton preservation on index**

Run: `pwsh scripts/check-ja-skeleton.ps1 -Source zh/index.qmd -Target ja/index.qmd`
Expected: `skeleton OK: ja/index.qmd matches zh/index.qmd` (index has no figures/refs/math, so all classes are empty and match; a numbers WARNING is acceptable).

- [ ] **Step 7: Build the JA book and confirm the PDF renders Japanese**

Run: `pwsh scripts/build-ja.ps1`
Expected: exits 0; `ja/_book/index.html` and a JA `*.pdf` exist under `ja/_book/`.

Then confirm Japanese text is in the PDF (not tofu/blanks) by checking the HTML title and that the PDF is non-trivial:
```bash
pwsh -c "
if (-not (Test-Path ja/_book/index.html)) { throw 'no index.html' }
\$pdf = Get-ChildItem ja/_book/*.pdf | Select-Object -First 1
if (-not \$pdf -or \$pdf.Length -lt 20000) { throw 'JA PDF missing or too small' }
if (-not (Select-String -Path ja/_book/index.html -Pattern 'lang=\"ja\"' -Quiet)) { throw 'html lang not ja' }
'JA toolchain OK: ' + \$pdf.Name + ' (' + [int](\$pdf.Length/1kb) + ' KB)'
"
```
Expected: `JA toolchain OK: <name>.pdf (… KB)`.

- [ ] **Step 8: Commit**

```bash
git add scripts/sync-figures.ps1 scripts/build-ja.ps1 ja/_quarto.yml ja/mvbook.css ja/index.qmd
git commit -m "feat(ja): bootstrap ja/ project + JA PDF toolchain proven on index"
```
(`ja/figures/` and `ja/_book/` are gitignored like zh/en — do not commit them.)

---

### Task 4: Translate notations + references, grow the pilot build

**Files:**
- Create: `ja/notations.qmd`, `ja/references.qmd`
- Modify: `ja/_quarto.yml` (chapter list)

**Interfaces:**
- Consumes: Task 3 outputs, the checker, `zh/notations.qmd`+`en/notations.qmd`, `zh/references.qmd`+`en/references.qmd`.
- Produces: JA book building `[index, notations, references]`.

- [ ] **Step 1: Translate notations.qmd and references.qmd**

Using the chosen engine + prompt, translate `zh/notations.qmd`+`en/notations.qmd` → `ja/notations.qmd`, and `zh/references.qmd`+`en/references.qmd` → `ja/references.qmd`. `notations.qmd` is a symbol table full of inline math (`$f[n,m]$`, `$\sigma$`, …) — those math spans and the table structure are copied verbatim; only the「含义」/"meaning" column text is translated (heading `# 符号约定` → `# 記号の約束` or similar; keep `{.unnumbered}`). `references.qmd` is just a heading + `::: {#refs} :::` — translate only the heading (`# 参考文献` → `# 参考文献` is already valid JA; keep the `::: {#refs}` div verbatim).

- [ ] **Step 2: Verify skeleton preservation**

Run:
```bash
pwsh scripts/check-ja-skeleton.ps1 -Source zh/notations.qmd -Target ja/notations.qmd
pwsh scripts/check-ja-skeleton.ps1 -Source zh/references.qmd -Target ja/references.qmd
```
Expected: both print `skeleton OK` (exit 0). The `notations` inline-math multiset MUST match (this is the meaningful check here). Fix the translation and re-run if any `MISMATCH` appears.

- [ ] **Step 3: Add both files to the chapter list**

Modify `ja/_quarto.yml` — replace the `chapters:` block with:

```yaml
  chapters:
    - index.qmd
    - notations.qmd
    - references.qmd
```

- [ ] **Step 4: Build and verify**

Run: `pwsh scripts/build-ja.ps1`
Expected: exits 0; `ja/_book/notations.html` exists and the JA PDF rebuilds. Then:
```bash
pwsh -c "if (Select-String -Path ja/_book/notations.html -Pattern '\?\?' -Quiet) { throw 'unresolved cross-ref (??) in notations' } else { 'notations OK, no broken refs' }"
```
Expected: `notations OK, no broken refs`.

- [ ] **Step 5: Commit**

```bash
git add ja/_quarto.yml ja/notations.qmd ja/references.qmd
git commit -m "feat(ja): translate notations + references; grow pilot build"
```

---

### Task 5: Translate part_foundations + math_preliminaries (math-heavy)

**Files:**
- Create: `ja/part_foundations.qmd`, `ja/math_preliminaries.qmd`
- Modify: `ja/_quarto.yml` (chapter list)

**Interfaces:**
- Consumes: Task 4 outputs, the checker, `zh/part_foundations.qmd`+`en`, `zh/math_preliminaries.qmd`+`en`.
- Produces: JA book building the foundations part + its math chapter.

- [ ] **Step 1: Translate the two files**

Using the chosen engine + prompt, translate:
- `zh/part_foundations.qmd` + `en/part_foundations.qmd` → `ja/part_foundations.qmd` (short part intro; heading `# 基础 {.unnumbered}` → `# 基礎 {.unnumbered}`).
- `zh/math_preliminaries.qmd` + `en/math_preliminaries.qmd` → `ja/math_preliminaries.qmd` (math-heavy — many `$…$`/`$$…$$` spans and `@eq-`/`@sec-` refs; all copied verbatim).

- [ ] **Step 2: Verify skeleton preservation (the key gate for math)**

Run:
```bash
pwsh scripts/check-ja-skeleton.ps1 -Source zh/part_foundations.qmd -Target ja/part_foundations.qmd
pwsh scripts/check-ja-skeleton.ps1 -Source zh/math_preliminaries.qmd -Target ja/math_preliminaries.qmd
```
Expected: both `skeleton OK`. The `math_preliminaries` `inlmath`/`dispmath`/`refs` multisets MUST match exactly — if any `MISMATCH`, the LLM altered a formula or reference; fix the JA file (restore the exact math/ref from the zh source) and re-run until it passes.

- [ ] **Step 3: Add to chapter list (as a part)**

Modify `ja/_quarto.yml` `chapters:` block to:

```yaml
  chapters:
    - index.qmd
    - notations.qmd
    - part: part_foundations.qmd
      chapters: [math_preliminaries.qmd]
    - references.qmd
```

- [ ] **Step 4: Build and verify no broken refs**

Run: `pwsh scripts/build-ja.ps1`
Expected: exits 0. Then:
```bash
pwsh -c "if (Select-String -Path ja/_book/math_preliminaries.html -Pattern '\?\?' -Quiet) { throw 'unresolved cross-ref in math_preliminaries' } else { 'math_preliminaries OK' }"
```
Expected: `math_preliminaries OK`.

- [ ] **Step 5: Commit**

```bash
git add ja/_quarto.yml ja/part_foundations.qmd ja/math_preliminaries.qmd
git commit -m "feat(ja): translate foundations part + math_preliminaries (math-heavy)"
```

---

### Task 6: Translate part_enhancement + thresholding; final pilot PDF

**Files:**
- Create: `ja/part_enhancement.qmd`, `ja/thresholding.qmd`
- Modify: `ja/_quarto.yml` (chapter list)

**Interfaces:**
- Consumes: Task 5 outputs, the checker, `zh/part_enhancement.qmd`+`en`, `zh/thresholding.qmd`+`en`.
- Produces: the complete 7-file pilot JA book (HTML + PDF) — the Phase-1 deliverable.

- [ ] **Step 1: Translate the two files**

Using the chosen engine + prompt, translate:
- `zh/part_enhancement.qmd` + `en/part_enhancement.qmd` → `ja/part_enhancement.qmd` (heading `# 图像增强 {.unnumbered}` → `# 画像強調 {.unnumbered}`).
- `zh/thresholding.qmd` + `en/thresholding.qmd` → `ja/thresholding.qmd` (figure/caption-heavy — many `figures/thresholding/*.png` paths, `::: {layout-ncol=2 #fig-…}` fenced divs, `@fig-`/`@sec-` refs; all verbatim).

- [ ] **Step 2: Verify skeleton preservation (figures + divs are the key gate)**

Run:
```bash
pwsh scripts/check-ja-skeleton.ps1 -Source zh/part_enhancement.qmd -Target ja/part_enhancement.qmd
pwsh scripts/check-ja-skeleton.ps1 -Source zh/thresholding.qmd -Target ja/thresholding.qmd
```
Expected: both `skeleton OK`. The `thresholding` `figpaths`/`divattrs`/`refs`/`anchors` multisets MUST match exactly — fix and re-run on any `MISMATCH`.

- [ ] **Step 3: Add to chapter list (final pilot list)**

Modify `ja/_quarto.yml` `chapters:` block to the full Phase-1 pilot set:

```yaml
  chapters:
    - index.qmd
    - notations.qmd
    - part: part_foundations.qmd
      chapters: [math_preliminaries.qmd]
    - part: part_enhancement.qmd
      chapters: [thresholding.qmd]
    - references.qmd
```

- [ ] **Step 4: Build the final pilot and verify figures + refs render**

Run: `pwsh scripts/build-ja.ps1`
Expected: exits 0. Then verify the figures copied into the book and no broken refs:
```bash
pwsh -c "
if (Select-String -Path ja/_book/thresholding.html -Pattern '\?\?' -Quiet) { throw 'unresolved cross-ref in thresholding' }
if (-not (Test-Path 'ja/_book/figures/thresholding/real_input.png')) { throw 'figure not copied into ja/_book' }
\$pdf = Get-ChildItem ja/_book/*.pdf | Select-Object -First 1
if (-not \$pdf -or \$pdf.Length -lt 200kb) { throw 'pilot PDF missing or too small' }
'PILOT OK: ' + \$pdf.Name + ' (' + [int](\$pdf.Length/1kb) + ' KB), figures + refs resolved'
"
```
Expected: `PILOT OK: <name>.pdf (… KB), figures + refs resolved`.

- [ ] **Step 5: Commit**

```bash
git add ja/_quarto.yml ja/part_enhancement.qmd ja/thresholding.qmd
git commit -m "feat(ja): translate enhancement part + thresholding; complete Phase-1 pilot"
```

---

## Phase-1 exit gate (author review — controller-driven, not a task)

After Task 6, the controller presents the pilot artifacts to the author:
- `ja/_book/<title>.pdf` (the JA pilot PDF) — for a **typography** check (kanji/kana/math render correctly, no tofu, line-breaking acceptable).
- `ja/_book/thresholding.html` / `math_preliminaries.html` — for a **translation-quality** check.

The author approves quality + typography (and may amend `references/glossary-ja.tsv`). Only on approval does Phase 2 (bulk translation + publish `/book/ja/`) begin, under its own spec/plan.

## Notes for the executor

- The JA font in `ja/_quarto.yml` (Step 3.2) must match `scripts/ja-font.txt` from Task 1. The example shows `Yu Mincho`/`Yu Gothic`; if Task 1 locked a different family, use it (and its matching sans).
- Translation output is LLM-generated, so its exact text is not in this plan; every translation step is gated deterministically by `check-ja-skeleton.ps1` (hard fail on structural drift) + a clean `build-ja.ps1` + the no-`??` ref check. Re-prompt/fix until those pass; the author judges prose quality at the exit gate.
- Do NOT touch `deploy-homepage.ps1`, `scripts/homepage/book-index.html`, or the homepage nav — Phase 2 owns publishing `/book/ja/`.
