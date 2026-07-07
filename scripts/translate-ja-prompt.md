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
