# Task 90 — Inline documentation in the HTML report: rich tooltips and modals

**Phase:** Out-of-phase (report enhancement). Touches the templates under
`scripts/report/templates/`, `scripts/report/static/`, possibly
`bin/report/report.py`, and spec §6a. No pipeline stage changes.

**Status:** stub, not started. Scope decisions in §4 were settled on
2026-12-31.
**Precondition:** none. Tasks 83 and 87 are in progress and both add
report components; document whatever has merged when this task starts.

## Overview

The per-sample report explains itself through small "ⓘ" info badges. Hover
over one and a tooltip gives a sentence or two about the number or chart
beside it. For simple values ("Total assembly length") that is enough.

For the components that summarise a whole analysis it is not. A reader
looking at the coverage gate, the annotation confidence icons or the
BLAST homology table needs to know how the result was produced before
they can decide how far to trust it, and a tooltip cannot hold that. Some
tooltips have grown to several long sentences trying.

This task lets selected info badges open a modal dialog on click. Each
modal is a short explanation of the analysis behind that component: what
was done, what the numbers mean, and how to read a good or bad result.
Where a diagram says it faster than a paragraph, the modal uses a diagram.

The tooltips themselves are also limited to a single run of plain text.
Several would read far better with a line break, a bold term or a short
bulleted list. This task also changes the info-badge tooltip so that it
can hold simple formatted HTML.

The target reader is a diagnostician or bioinformatician who wants to
interpret the report. They should come away understanding how the
analysis was conducted, without tool flags, thresholds-by-config-key or
implementation detail.

## 1. Constraints

- **Offline, single-file report (spec §6a.1).** Modal text and figures
  are inlined at render time. No external fetch, no link to hosted docs
  as the primary explanation.
- **Report size.** Figures are inline SVG, kept small. Reuse one figure
  across modals rather than duplicating it.
- **Tooltips stay.** Every badge keeps a hover tooltip. A badge that
  opens a modal keeps a one-line tooltip too, so hover still answers
  "what is this" and click answers "how was it worked out".
- **Negative clarity (principle 7).** The documentation must describe
  `fail`, `no_assembly`, `no_barcode` and `low_coverage` consistently
  with spec §2.1.3, and must be reachable on reports in those states
  where the component is still rendered.
- **Scope (principle 1).** The homology modal must not present the BLAST
  check as taxonomic identification.
- **Accuracy over time.** Text that restates a threshold or a tool name
  goes stale. Prefer values rendered from the report context (as the
  coverage floors already are) over numbers typed into prose.

## 2. Proposed scope

### 2.1 Mechanism

- Extend the `info_badge` macro in
  `scripts/report/templates/macros/info-badge.html` with an optional
  modal target. Example of intended use:
  `info_badge("One-line summary.", modal="coverageGateDoc")`.
- A badge with a modal keeps the same "ⓘ" icon but is styled in
  Bootstrap's info blue (`bg-info`, or `text-info` if a filled
  background does not suit the glyph), with a pointer cursor. Tooltip-only
  badges keep today's grey and `help` cursor. Use Bootstrap's theme
  colour, not a hard-coded hex value.
- A modal badge must be reachable by keyboard (focusable, opens on
  Enter/Space).
- One shared modal shell (title, scrollable body, close button) with the
  per-topic content in its own template partial, e.g. under
  `scripts/report/templates/docs/`. Keep documentation text out of
  `bin/report/*.py`.
- Follow the existing precedent: `#plastidGraphGuideModal` in
  `components/assembly.html` already shows a figure-only guide from
  `static/img/plastid-graph-annotated.svg`. Fold it into the new
  mechanism rather than keeping two patterns.
- Several existing modals are fullscreen (graph, genome map). Check that
  a documentation modal opened from inside another modal behaves, or
  avoid placing modal badges there.

### 2.2 Rich HTML tooltips

- Info-badge tooltips accept formatted content: line breaks, bold and
  italic, short bulleted lists, inline code. No images, tables, links or
  interactive elements; anything that needs those belongs in a modal.
- **Implementation choice.** The request was for a custom tooltip
  component. Bootstrap's own tooltip already renders HTML when its
  `html` option is on, and it is vendored, positioned and
  keyboard-accessible. Try that first and write a custom component only
  if it falls short; record which was used, and why, in Outcomes. Known
  things to check with the Bootstrap route:
  - its sanitiser strips tags outside an allow-list (the formatting
    tags above are allowed by default);
  - the default width (about 200 px) is too narrow for a list, so
    info-badge tooltips need their own class with a wider, left-aligned
    body, as `.map-tooltip` in `static/css/main.css` already does for
    the genome map;
  - a tooltip must stay inside the viewport and above any open modal.
- **Authoring.** HTML inside a `title="..."` attribute is unreadable and
  easy to break with a stray quote. Let the macro take its content as a
  block, e.g.
  `{% call info_badge() %}<b>Raw</b>: all bases…<br>…{% endcall %}`,
  and do the escaping in one place. Plain-string calls keep working.
- **Safety.** Tooltip content is template-authored. Any sample-derived
  value interpolated into it (sample ID, gene name, file name) must stay
  autoescaped; do not mark whole tooltip strings `safe`.
- **What changes.** All `info_badge` tooltips move to the new mechanism.
  Reformat the ones that pack several definitions into one sentence
  (e.g. "Read recruitment", "Estimated coverage", "Estimate basis").
  Short one-sentence tooltips keep their text.
- **What does not change.** Button hints ("Copy to clipboard"), badge
  hover text from `macros/badge.html` and `macros/confidence-icon.html`,
  and the SVG tooltips promoted by `static/js/svg-title-tooltips.js`
  stay plain text, unless one clearly needs formatting.
- **Division of labour.** A rich tooltip is still a tooltip: a few
  lines, read at a glance. If one needs more than about five lines,
  give it a modal instead.

### 2.3 Candidate components

This list is the agreed starting point. Check it against a rendered
report for each supported target (`animal_mt`, `plant_pt`); merge
neighbouring rows into one modal where they describe the same analysis,
and record any row dropped or added in Outcomes.

| Tab | Component | Why a tooltip is not enough | Figure? |
|---|---|---|---|
| Validation | Recruitment & coverage gate (status, estimate basis, sibling fraction, both charts) | Five related badges each explain a fragment of one analysis | Yes: reads → clean → recruited → target/sibling → coverage vs fail/warn floors |
| Validation | Subsampling | Already a modal; needs a sentence on why and how | No |
| Validation | Annotation cross-checks (animal mt) | Agreed / miniprot-only / MITOS2-only needs the two-annotator logic explained | Maybe: small overlap diagram |
| Validation | Homology | How the BLAST check is run and what a hit does and does not show | No |
| Assembly | Assembly graph | Tooltip is long; plastid guide exists, animal mt has none | Yes (existing plastid SVG; consider an mt equivalent) |
| Assembly | Plastid quadripartite structure | LSC/SSC/IR and rotation to the conventional frame | Yes |
| Assembly | Genome annotation map and duplicates toggle | Long tooltip; how genes are called and what a duplicate is | Maybe |
| Assembly | Annotation statistics and confidence icons | The completeness and reference axes and their severity levels | Yes: annotated example row or 2×2 |
| Barcodes | Barcode table | ORF status, genetic code, identity, how a locus is extracted | Maybe |
| Overview | Key findings / status | What each outcome status means | Maybe: decision flow from spec §2.1.3 |

`run-report.html` is out of scope unless the status-meanings modal can be
reused there at no extra cost.

### 2.4 Writing guidelines

- One modal answers three questions: what was done, what do the values
  mean, what does good or bad look like.
- Target 100–200 words per modal, plain language, readable by a
  bioinformatics graduate. Name the tool once; no flags or config keys.
- Use a figure when it replaces a paragraph, not as decoration. Figures
  are hand-authored static SVGs in `scripts/report/static/img/`, styled
  to match the report, legible in the modal without zooming.
- Draw content from spec §2 (stages) and §6a (reports) so the report and
  spec do not disagree. Where the spec is wrong or silent, fix the spec.
- Shorten any tooltip whose content moves into a modal.

## 3. Testing

- Unit tests (`scripts/tests/`), for any Python touched and for the
  rendered template: a badge with a modal target renders the trigger
  attributes and its modal exists exactly once in the document; a badge
  without one renders as today; every modal target referenced has a
  matching partial (no dead triggers); organelle-specific modals render
  only for the matching `assembly_target`.
- A block-form badge renders its formatting in the tooltip; a
  plain-string badge renders as before; a value containing `<`, `&` or a
  quote is escaped in the tooltip and does not break the attribute.
- Render-level check that the report still makes no network request and
  contains no external `src`/`href` introduced by the docs.
- Record the report size before and after in Outcomes.
- Manual review in a browser for `animal_mt` and `plant_pt` reports,
  including one non-`ok` status. No integration fixture changes are
  expected, as no workflow step changes.

## 4. Decisions (2026-12-31)

1. **Components:** start with the list in §2.3.
2. **Badge style:** same icon, Bootstrap info blue (§2.1).
3. **Whole-pipeline overview:** a single "How this report was produced"
   modal is out of scope here; it is recorded in `tasks/todo.md`.
4. **Client review:** not required before merge.

## 5. Spec updates

- spec §6a.1: info-badge tooltips may hold simple formatted HTML, and
  what is allowed in them.
- spec §6a.1: info badges may open a documentation modal; the rule for
  when to use tooltip versus modal; documentation is inlined.
- spec §6a.2: note which components carry a documentation modal.

## 6. Acceptance criteria

- Info-badge tooltips render formatted HTML, and the multi-definition
  tooltips have been reformatted to use it.
- Selected info badges open a modal on click and by keyboard.
- Each modal lets a reader explain, in their own words, how that
  component's result was produced and how to interpret it.
- Figures replace prose where they are clearer; no modal needs scrolling
  past roughly one screen at a normal desktop size.
- The report remains a single self-contained offline file.
- flake8 clean, unit tests pass, and freshly rendered `animal_mt` and
  `plant_pt` reports are given to the user to inspect.

## Outcomes

_(fill in on completion)_
