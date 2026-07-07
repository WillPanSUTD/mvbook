# Design: Japanese edition (日本語版) of the machine-vision textbook

**Date:** 2026-07-07
**Status:** Approved (brainstorming)
**Author:** 潘威 (Will Pan), with Claude

## Goal

Add a third, fully parallel Japanese edition of the bilingual Quarto textbook at
`E:\openSourceProject\mvbook`, matching the existing `zh/` and `en/` projects in
structure and quality, and eventually publishing it at `/book/ja/` on the
homepage next to the Chinese and English editions.

## Context

The book today ships two parallel Quarto projects:

- `zh/` and `en/`, each with `_quarto.yml` + 54 `.qmd` files (index, notations,
  9 `part_*.qmd`, 42 chapters, references), rendered by `scripts/build-zh.ps1` /
  `build-en.ps1` (each runs `sync-figures.ps1` then `quarto render`, producing
  HTML + a PDF in one pass).
- The two language editions are **fully parallel**: identical headings, identical
  cross-reference IDs (`{#sec-thresholding}`, `@fig-th-real`), identical math,
  identical figure references. Figures live in the shared root `figures/` and are
  robocopy-mirrored into `zh/figures` and `en/figures` (gitignored) by
  `sync-figures.ps1`; **the image files are language-neutral** — only the
  Markdown captions differ per language.
- PDF is built with `xelatex`, `documentclass: scrreprt`. The `zh` edition adds
  `\usepackage{ctex}` for CJK; `en` does not. `ctex` is Chinese-specific and
  cannot typeset Japanese correctly.
- Volume: ~0.8M characters of prose in `zh`, ~1.0M in `en`, across the 54 files.
- The homepage deploy (`scripts/deploy-homepage.ps1`, already built) renders both
  editions and publishes rendered HTML + ASCII-named PDFs into the private
  `WillPAN` Hugo repo's `static/book/{en,zh}`; the nav "Book" link is
  language-aware (`en → /book/en/`, `zh → /book/zh/`, `ja → /book/` chooser
  fallback today).

## Core principle: translate prose, never the scaffolding

A JA edition is the same 54 files with only natural-language text translated.
Everything else must be preserved **verbatim**, because the book's correctness
depends on it:

- Cross-reference IDs and references: `{#sec-…}`, `{#fig-…}`, `@sec-…`, `@fig-…`,
  `@tbl-…`, `@eq-…` — must match the shared structure or links break.
- Figure paths: `figures/<chapter>/<name>.png` — reused unchanged (shared images).
- LaTeX math (`$…$`, `$$…$$`), code blocks/inline code, and Quarto fenced divs
  (`::: {layout-ncol=2 #fig-…}`) — copied unchanged.
- **All numbers, measured values, and experimental results** — identical across
  editions (they come from the same real exe runs; see `docs/CONVENTIONS.md`
  ground-truth honesty rule). Translation never changes a number.

Only prose paragraphs, figure captions, headings text, table cell text, and
front-matter titles are translated.

## Translation strategy (decided)

**Hybrid: LLM draft against a fixed glossary, then author post-edit.**

- **Source = both `zh` + `en` in parallel.** Each chapter's Chinese and English
  are fed to the model together: English disambiguates meaning; Chinese kanji
  informs natural Japanese term choices (閾値, 点群, 平坦度, …).
- **Glossary-driven.** `references/glossary-ja.tsv` holds a curated
  `zh <TAB> en <TAB> ja` term table, injected into every translation prompt so
  terminology stays consistent across 54 files. Seeded in Phase 1, extended as
  the author reviews.
- **Engine: chosen at the Phase-1 pilot by comparison.** The pilot runs the same
  pilot chapters through two candidate CJK-capable LLMs (e.g. a GPT-class model
  via the `codex` MCP and a strong CJK chat model such as `qwen` via the
  `qwen` MCP) and the author picks the better JA output. That engine becomes the
  Phase-2 default. (No engine is hardcoded in this spec.)
- **Author review is the quality gate.** The LLM output is a draft; the author
  post-edits each chapter for fluency and term fidelity before it is considered
  done. The JA edition is a reviewed edition, not labelled machine translation.

## PDF typesetting (decided)

Keep `xelatex` and `documentclass: scrreprt` (same engine as en/zh). Replace the
Chinese `ctex` with a Japanese `xeCJK` setup in `ja/_quarto.yml`'s PDF
`include-in-header`:

```
\usepackage{xeCJK}
\setCJKmainfont{Harano Aji Mincho}
\setCJKsansfont{Harano Aji Gothic}
\usepackage{rotating}
\usepackage{booktabs}
```

Harano Aji (原ノ味) fonts are free and bundled with TeX Live, covering JIS. A
**font preflight** (a tiny xelatex probe, or `fc-list`/`kpsewhich` check) confirms
the fonts resolve before a full build, failing fast with a clear message if not.
Rationale: `ctex` is itself built on `xeCJK`, so this mirrors the zh setup almost
exactly — minimal toolchain deviation. (LuaLaTeX + luatexja was considered for
superior kinsoku line-breaking but rejected as a larger deviation from the shared
scrreprt/xelatex toolchain.)

## Components

1. **`ja/` Quarto project** — clone of `zh/`:
   - `ja/_quarto.yml`: JA `book.title`, author `潘威 (Will Pan)` (ORCID +
     affiliation, JA affiliation label), `lang: ja` under `format: html`, the
     xeCJK PDF header above, same chapter list / sidebar / bibliography
     (`../references/all.bib`, shared) as zh.
   - `ja/mvbook.css`: copy of the shared CSS (as zh/en each have their own copy).
   - `ja/index.qmd`: JA landing + `## 著者について {.unnumbered}` bio.
   - `ja/notations.qmd`, `ja/part_*.qmd` (9), `ja/references.qmd`, and the 42
     chapter `.qmd` files — translated per the strategy above.
2. **`references/glossary-ja.tsv`** — curated `zh <TAB> en <TAB> ja` term table
   (committed, shared, author-owned).
3. **`scripts/build-ja.ps1`** — clone of `build-zh.ps1` (`sync-figures.ps1` then
   `quarto render ja`).
4. **`scripts/sync-figures.ps1`** — extend the `foreach ($lang in 'zh','en')`
   loop to `'zh','en','ja'` so the shared figures mirror into `ja/figures`.
5. **Font preflight** — a check invoked by `build-ja.ps1` (and reused by the
   deploy) that verifies the Harano Aji fonts are installed before rendering.

## Phasing

The translation is the bulk of the effort, so it is de-risked with a pilot.

### Phase 1 — scaffold + pipeline + glossary + pilot (this spec's implementation target)

Deliverable: a working JA toolchain proven end-to-end on a small, author-approved
sample, **not** yet wired into the live deploy/nav.

To keep the pilot build clean (no empty parts, no untranslated stubs), the
Phase-1 `ja/_quarto.yml` lists **only the translated subset**, and the full
54-file chapter list is restored incrementally in Phase 2 as chapters land.

- Create the `ja/` project skeleton: `ja/_quarto.yml` (xeCJK PDF header; chapter
  list = the pilot subset only) and `ja/mvbook.css` (copy of the shared CSS).
- Translate exactly the pilot subset (7 files):
  - `index.qmd` (incl. `## 著者について` bio),
  - `notations.qmd`, `references.qmd`,
  - `part_foundations.qmd` + its pilot chapter `math_preliminaries.qmd`
    (math-heavy),
  - `part_enhancement.qmd` + its pilot chapter `thresholding.qmd`
    (figure/caption-heavy).
  These exercise math, figures, fenced divs, cross-refs, part intros, and the
  bibliography in one small coherent book. The Phase-1 `_quarto.yml` chapter list
  is exactly: `index`, `notations`, `part_foundations`→`[math_preliminaries]`,
  `part_enhancement`→`[thresholding]`, `references`.
- Seed `references/glossary-ja.tsv` (v1) with the core term set.
- Stand up the translation pipeline; run the **engine comparison** on the pilot
  chapters and record which engine the author picks (Phase-2 default).
- `sync-figures.ps1` extended to `ja` + `build-ja.ps1` in place; the font
  preflight passes.
- `pwsh scripts/build-ja.ps1` produces HTML + a clean JA **PDF** (xeCJK) of the
  pilot subset locally.
- Author reviews the pilot sample and approves the translation quality + the PDF
  typesetting before Phase 2 begins.
- No change to `deploy-homepage.ps1`, the `/book/` chooser, or the nav in Phase 1.

### Phase 2 — bulk translation + publish (separate later spec/plan)

- Bulk-translate the remaining ~50 chapter files through the proven pipeline +
  author review, extending the glossary as needed.
- Full `ja` build (HTML + JA PDF).
- Extend `scripts/deploy-homepage.ps1`: add `ja` to the render/mirror set, publish
  `static/book/ja/` and `machine-vision-algorithms-ja.pdf`.
- Add a 日本語 section to `scripts/homepage/book-index.html` (the `/book/` chooser).
- Flip the homepage nav `ja` branch in `navbar.html` from `/book/` to `/book/ja/`
  (the single "go public" switch), thrown only when the edition is complete and
  reviewed.

Publishing `/book/ja/` happens only at the end of Phase 2 — a half-translated book
under the author's name is never made public.

## Verification (Phase 1)

- Font preflight reports the Harano Aji fonts resolve.
- `pwsh scripts/build-ja.ps1` exits 0; `ja/_book/` contains HTML for the pilot
  files and a JA PDF; the PDF renders Japanese text correctly (spot-check a
  page with kanji + kana + math).
- In the pilot `.qmd` outputs, every `{#…}` ID, `@…` reference, `figures/…` path,
  math span, and numeric value matches the corresponding zh/en source (no drift).
- Cross-references resolve in the rendered HTML (no "??" link markers).
- The author approves the pilot translation + typography.
- No change appears in `en/`, `zh/`, `deploy-homepage.ps1`, the chooser, or the
  nav.

## Out of scope

- Regenerating or editing any figure (images are reused as-is).
- Any change to the `en/` or `zh/` editions.
- Changing any number, measurement, or experimental result.
- Publishing `/book/ja/` or touching the deploy/chooser/nav (Phase 2 only).
- LuaLaTeX/luatexja typesetting.
- A professional human translation engagement.
