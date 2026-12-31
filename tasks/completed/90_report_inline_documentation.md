# Task 90 — Inline documentation in the HTML report: rich tooltips and modals

**Phase:** Out-of-phase (report enhancement). Touches
`scripts/report/templates/`, `scripts/report/static/`, a small part of
`bin/report/report.py`, `scripts/tests/test_report.py` and spec §6a. No
pipeline stage, container or fixture changes.

**Status:** complete (2026-12-31). Scope decisions are in §7.
**Precondition:** none. Task 83 (read depth track) has merged and is
covered in §4.10. Task 87 is in progress and adds a report component;
document it if it has merged when this task starts. Re-read the
templates first: details below describe the report as of 2026-12-31.

## Overview

The per-sample report explains itself through small "ⓘ" info badges. Hover
over one and a tooltip gives a sentence or two about the number or chart
beside it. For simple values ("Total assembly length") that is enough.

For the components that summarise a whole analysis it is not. A reader
looking at the coverage gate, the annotation confidence icons or the
BLAST homology table needs to know how the result was produced before
they can decide how far to trust it, and a tooltip cannot hold that. Some
tooltips have grown to several long sentences trying. Other components
(Homology, the barcode table, Key findings) have no explanation at all.

This task does two things:

1. **Documentation modals.** Selected info badges open a modal dialog on
   click. Each modal is a short explanation of the analysis behind that
   component: what was done, what the numbers mean, and how to read a
   good or bad result. Where a diagram says it faster than a paragraph,
   the modal uses a diagram.
2. **Rich tooltips.** Info-badge tooltips can hold simple formatted HTML
   (line breaks, bold, short lists), and the tooltips that pack several
   definitions into one sentence are reformatted to use it.

The target reader is a diagnostician or bioinformatician who wants to
interpret the report. They should come away understanding how the
analysis was conducted, without tool flags, config keys or
implementation detail.

## 1. Constraints

- **Offline, single-file report (spec §6a.1, §6a.5).** Modal text and
  figures are inlined at render time. No external fetch, and no link to
  hosted docs as the primary explanation.
- **Report size.** Figures are small inline SVG or plain HTML. Budget:
  the modals together add no more than about 60 kB to a report (the
  existing plastid graph figure alone is 14 kB).
- **Tooltip or modal, never both.** A badge that opens a modal has no
  tooltip: the modal replaces it, so the reader is prompted to click
  (user decision at the checkpoint review, 2026-12-31).
- **Negative clarity (principle 7).** The documentation must describe
  `fail`, `no_assembly`, `no_barcode` and `low_coverage` consistently
  with spec §2.1.3 and §6a.4. `low_coverage` is a real, partial result
  and must never be worded as a failure. A partial barcode is a
  recovered barcode.
- **Scope (principle 1).** The homology modal must not present the BLAST
  check as taxonomic identification; that is Taxodactyl's job.
- **No composite confidence score.** The annotation-confidence modal
  explains two independent axes. It must not introduce, or imply, a
  combined score (`bin/report/confidence.py`, rule 1 in its docstring).
- **Accuracy over time (rule 18).** A threshold typed into prose goes
  stale. Every number in a modal or tooltip comes from the render
  context, as the coverage floors already do. Where a value is not yet
  in the context, add it there (§3.4) rather than typing it.
- **Tests and containers (rules 11, 14, 15).** Python changes are unit
  tested to 100% branch coverage. No new test framework: browser
  behaviour is checked by hand and recorded in Outcomes.

## 2. Things the executor needs to know first

These were found while scoping and each one shapes the design.

- **Bootstrap is 5.0.2**, vendored in `scripts/report/static/`. Check any
  API against that version, not current documentation.
- **Jinja autoescape is off.** `render()` in `bin/report/report.py`
  builds a plain `Environment`, and templates escape by hand with `| e`
  where it matters. Nothing escapes tooltip text today.
- **One element cannot carry two `data-bs-toggle` values.** A badge that
  opens a modal uses `data-bs-toggle="modal"`, so its tooltip cannot be
  found by the page's `[data-bs-toggle="tooltip"]` selector in
  `templates/index.html`. Tooltips for info badges must be initialised
  by class instead.
- **Bootstrap does not stack modals.** Opening a modal from inside
  another closes the first. Several report modals already exist
  (`#subsamplingModal`, `#contigStatsModal`, `#confidenceModal`, and the
  fullscreen `#graphModal` and `#mapModal`).
- **Focus returns to the trigger when a modal closes**, which re-opens a
  focus-triggered tooltip on that badge and leaves it stuck open.
- **Static SVGs are inlined as markup**, not as `<img>`
  (`get_img_src()` in `bin/report/utils.py`). Element IDs inside two
  figures can therefore collide with each other and with the page.
- **"Save as read-only"** (`static/js/save-report.js`) clones the whole
  document. Anything this task adds must survive in a saved copy.

## 3. Design

### 3.1 The `info_badge` macro

`scripts/report/templates/macros/info-badge.html` becomes the single
entry point for both features. Intended use:

```
{{ info_badge("Plain one-line text.") }}

{% call info_badge() %}
  <b>Raw</b>: all bases in the submitted reads.<br>
  <b>Clean</b>: bases left after quality filtering.
{% endcall %}

{{ info_badge(modal="doc-coverage-gate", about="the coverage gate") }}
```

- **Plain string or block.** A block body is the tooltip's HTML. Both
  forms keep working, so existing call sites need no change unless their
  text is being reformatted.
- **Escaping lives in the macro.** The macro writes the content into an
  HTML attribute, so it must attribute-escape it there (the block's
  markup becomes `&lt;b&gt;…` in the source and is decoded by the
  browser before Bootstrap reads it). Callers never pre-escape markup.
- **Sample-derived values.** Because autoescape is off, any value from
  `metadata.json` interpolated into a block-form tooltip (sample ID,
  gene name, file name, BLAST subject title) is escaped at the call site
  with `| e` before the macro escapes the whole body. Tooltip text
  authored in templates needs nothing extra.
- **`modal=`** takes the ID of a documentation modal (§3.3). The badge
  then renders as a real `<button type="button">`, so it is focusable
  and opens on Enter or Space without extra script, with an
  `aria-label` such as "About the coverage gate".
- **`class_list` and `placement`** keep their current meaning.

### 3.2 Rich tooltips

- **Allowed content:** `<br>`, `<b>`/`<strong>`, `<i>`/`<em>`, `<code>`,
  and one short `<ul>` or `<ol>`. No images, tables, links or
  interactive elements; anything needing those belongs in a modal.
- **Implementation.** The request was for a custom tooltip component.
  Bootstrap's own tooltip already renders HTML when its `html` option is
  on, and it is vendored, positioned and keyboard-accessible. Use it,
  and write a custom component only if it falls short; record which was
  used, and why, in Outcomes.
  - Its sanitiser strips tags outside an allow-list. Confirm against the
    vendored 5.0.2 bundle that every tag above survives, and keep the
    sanitiser on.
  - Initialise info-badge tooltips by class (`.info-badge`) with `html`
    on, in the same place `templates/index.html` initialises the others.
    The existing `[data-bs-toggle="tooltip"]` initialisation stays for
    everything else.
  - Give them a custom class (e.g. `info-tooltip`) with a wider,
    left-aligned body, following `.map-tooltip` in
    `static/css/main.css`. Bootstrap's 200 px default is too narrow for
    a list; about 320 px is a reasonable start. Tighten list margins so
    a list does not look indented into empty space.
  - Check the tooltip stays inside the viewport near the right edge and
    in a narrow window, and renders above an open modal (three badges
    live inside `#subsamplingModal`).
- **Tooltip or modal.** A rich tooltip is still read at a glance. More
  than about five lines, or more than one list, means it needs a modal.
- **What does not change.** Button hints ("Copy to clipboard",
  "Download"), hover text from `macros/badge.html`,
  `macros/confidence-icon.html`, `macros/genetic-code.html` and
  `macros/severity-badge.html`, and the SVG tooltips promoted by
  `static/js/svg-title-tooltips.js` stay plain text. The strings held in
  `bin/report/` (`AXIS_TOOLTIPS`, `ANNOTATOR_ONLY_REASONS`, barcode
  explanations) are not moved or reformatted.

### 3.3 Documentation modals

- **Badge style.** A modal badge keeps the "ⓘ" character, coloured with
  Bootstrap's `text-primary` and no background or outline. Cursor is
  `pointer`. Tooltip-only badges keep today's grey and `help` cursor.
  Give the button a visible focus ring. A badge that stands alone or
  beside a button takes the larger `info-badge-lg` class; one in line with
  text takes the text's size.
- **Shared shell.** One macro, e.g. `doc_modal(id, title)` taking its
  body as a block, renders the standard Bootstrap modal: title, close
  button, `modal-dialog-scrollable`, `modal-lg`, `aria-labelledby`.
- **One partial per topic** under `scripts/report/templates/docs/`,
  named after its ID (`docs/coverage-gate.html` for
  `#doc-coverage-gate`). All documentation prose lives in these
  partials, not in `bin/report/*.py` and not in the component templates.
- **Rendered once, at body level.** A new
  `components/doc-modals.html`, included from `templates/index.html`
  beside the other body-level modals, includes each partial under the
  same condition as its trigger (§4). Do not define documentation modals
  inside a tab pane or inside another modal.
- **No modal badges inside modals.** Where the thing being documented
  lives in a modal (annotation statistics, subsampling), the modal badge
  sits on the main page beside the button that opens it.
- **No tooltip on a modal badge.** It carries an `aria-label` for screen
  readers and nothing on hover.
- **IDs.** All documentation modal IDs start with `doc-`. Tests rely on
  this prefix.

### 3.4 Figures

- **Static figures** are hand-authored SVG files in
  `scripts/report/static/img/`, named `doc-<topic>.svg`, inlined the way
  `plastid-graph-annotated.svg` is today.
  - Schematic only: no sample values and no thresholds drawn into a
    static file.
  - Prefix every `id` inside a figure with its file name, so two inlined
    figures cannot collide.
  - Set a `viewBox` and let width follow the modal; include a `<title>`
    for screen readers; text at least 12 px at `modal-lg` width.
  - Colours match the report: Bootstrap theme colours for status
    (success, warning, danger, info) and the existing target / secondary
    / off-target colours from the graph colour key.
  - Keep each file under about 8 kB. Hand-write or optimise the SVG;
    do not commit editor metadata.
- **Figures that need a value** (a threshold, a floor) are built in the
  partial as HTML or templated inline SVG, reading the value from the
  context. A 2×2 HTML grid counts as a figure.
- **New context values.** Add a small `doc` (or similarly named) dict to
  `build_context()` in `bin/report/report.py` exposing constants the
  documentation needs and that are not already in the context:
  `SPECIES_IDENTITY_THRESHOLD`, and `PIDENT_THRESHOLD` and
  `QCOVHSP_THRESHOLD` from `bin/report/confidence.py`. Coverage floors
  are already available through `validation_view`. Add others only as a
  modal needs them.

## 4. The modals

Ten modals. For each: where its badge goes, when it renders, what it
must cover, and its figure. "Must cover" lists content, not wording;
the executor writes the text following §5. Read the named spec sections
before writing each one, and check each claim against the code, since
the spec has known stale passages.

### 4.1 `doc-status` — what the outcome means

- **Trigger:** the "Key findings" heading (Overview). Renders for every
  `sample_status`, including the terminal ones.
- **Cover:** the six statuses and what each tells the reader to do:
  `ok`, `low_coverage` (assembled below the warn floor; real but
  possibly incomplete), `no_barcode` (an organelle was assembled and is
  shipped; only the barcode claim is negative), `no_assembly` (reads
  were recruited but nothing assembled), `fail` (too little coverage;
  assembly not attempted), `invalid_input` (the uploaded file is bad;
  fix and re-upload). Highlight the current sample's status.
- **Figure:** yes, static. A left-to-right ladder of the four decision
  points (input check → coverage gate → assembly → barcode extraction)
  with the status that results from stopping at each, and
  `low_coverage` shown as a pass that carries a flag. This is a status
  diagram, not the whole-pipeline overview, which is out of scope (§7).
- **Sources:** CONSTITUTION principle 7, spec §2.1.3, §6a.4,
  `STATUS_LABELS` in `bin/report/report.py`.
- **Run report.** If this partial needs nothing from the per-sample
  context beyond an optional "current status", also include it in
  `templates/run_index.html` with a modal badge on "Status breakdown".
  If that needs more than a few lines of template, leave it out and say
  so in Outcomes.

### 4.2 `doc-coverage-gate` — recruitment and the coverage gate

- **Trigger:** the "Recruitment & coverage gate" heading (Validation).
  Not rendered for `invalid_input`, where that section is absent.
- **Cover:** reads are kept only if they align to the reference panel
  for the declared organelle (positive recruitment, principle 5); how
  coverage is estimated and what "estimate basis" means, including why
  counting only aligned bases stops a long nuclear read with a short
  organelle-like stretch counting in full; sibling-organelle reads and
  why they are left out of the estimate (only where
  `sibling_panels_scored`); the three thresholds and the four outcomes
  (fail, low coverage, pass, subsample); why very deep samples are
  randomly subsampled, and that the seed is recorded; that the
  "Assembled" bar is the assembler's own depth and need not match the
  estimate.
- **Figure:** yes. (a) Static: a funnel, raw → clean → recruited →
  target versus sibling. (b) Templated: a coverage scale showing the
  four zones with this target's fail / warn / max values from the
  context and a marker at the sample's estimate. If (b) only repeats
  the coverage chart already on the page, drop it and refer to the
  chart instead.
- **Sources:** spec §2.1 to §2.1.5, `COVERAGE_BASIS_TEXT`.
- **Also:** this modal absorbs the proposed subsampling documentation.
  `#subsamplingModal` keeps its data table and plain tooltips.

### 4.3 `doc-annotation-crosscheck` — two annotators compared

- **Trigger:** the "Annotation cross-checks" heading (Validation).
  Render only where a second annotator exists for the target (today
  `animal_mt`). For other targets the section keeps a one-line
  statement and a tooltip-only badge.
- **Cover:** two independent methods annotate the genome (protein
  alignment with miniprot; MITOS2, which also finds tRNA and rRNA);
  what "agreed", "miniprot only", "MITOS2 only" and "coordinate
  conflict" mean; that MITOS2-only calls are held back rather than
  merged, with the reasons in `ANNOTATOR_ONLY_REASONS`; why
  disagreement can point to an assembly problem; what the two
  genetic-code rows are and what it means if they differ.
- **Figure:** yes, static. Two tracks (one per annotator) along a
  stretch of genome, showing one gene of each category.
- **Also:** the section's current intro paragraph and numbered list
  move into the modal, leaving one sentence on the page. Fix the
  "independant" typo and the bracketed placeholder for plant samples
  while there.
- **Sources:** spec §2.2 (annotation components), §6a.2 Validation row,
  `_crosscheck_view()` in `bin/report/report.py`.

### 4.4 `doc-homology` — the BLAST check

- **Trigger:** the "Homology" heading (Validation), which has no badge
  today. Not rendered on terminal reports.
- **Cover:** each assembled target contig is compared against a
  database of reference organelle genomes for the declared kingdom;
  the table shows the best match per contig; what identity and coverage
  mean here; what the "below species threshold" flag means, with the
  threshold from the context; that this confirms the assembly is the
  expected kind of organelle and flags unusual samples, and is not an
  identification.
- **Figure:** none.
- **Sources:** spec §6a.2 Validation row, §6a.3, §4.2.

### 4.5 `doc-assembly-graph` — reading the assembly graph

- **Trigger:** the "Assembly graph" heading (Assembly), whenever the
  graph is shown.
- **Cover:** what a line and a connection are; the colour key (target,
  secondary, off-target, mixed, unknown); what a clean result looks
  like for this organelle and what tangles or many fragments suggest;
  that the layout differs between runs and only the structure matters.
- **Figure:** yes, by organelle. `pt`: the existing
  `plastid-graph-annotated.svg`. `mt`: a new small static figure
  contrasting a single closed loop with a fragmented or tangled graph.
- **Also:** this replaces `#plastidGraphGuideModal` and its "Info:
  reading a chloroplast graph" button; remove both. The long paragraph
  inside the fullscreen `#graphModal` shrinks to the hover instructions
  and colour key, since the explanation now lives here.
- **Sources:** spec §6a.2 Assembly row, `todo.md` note on BandageNG
  layout (task 47).

### 4.6 `doc-plastid-structure` — quadripartite structure (`pt` only)

- **Trigger:** the "Plastid quadripartite structure" heading
  (Assembly); same render condition as that section.
- **Cover:** a plastome is a circle of four regions (LSC, SSC and two
  inverted repeat copies); the assembler usually collapses the two
  repeat copies into one graph edge, so the pipeline rebuilds the full
  circle; the two possible isoforms and how one is chosen; what the
  LSC / IR / SSC edge rows are; the conventional start and orientation
  the reported sequence is rotated to; what the two possible notices
  ("substituted", "no taxonomic support") mean.
- **Figure:** yes, static. The circle with its four regions labelled
  and the conventional start marked, beside the three-edge graph form
  it is rebuilt from. If this overlaps heavily with the figure in §4.5,
  reuse one figure in both.
- **Sources:** `spec/plastid-canonicalisation.md`,
  `docs/plastome_orientation.md`, task 81.

### 4.7 `doc-annotation` — genome annotation and the map

- **Trigger:** the "Genome annotation" heading (Assembly).
- **Cover:** how genes are found (protein alignment against a reference
  protein panel; plus MITOS2 for tRNA and rRNA on animal
  mitochondria); how to read the map (position, strand, which genes
  are labelled and why a label is not a claim that the barcode was
  recovered); where coordinates start (the rotation notes); what a
  duplicate is and why only the best hit is annotated; what "known
  limitations" lists.
- **Figure:** only if the map's own legend leaves strand or label
  styling unexplained; then a small static key. Otherwise none.
- **Sources:** spec §6a.2 Assembly row, tasks 76, 78 and 81.

### 4.8 `doc-annotation-confidence` — the annotation statistics table

- **Trigger:** on the main page, beside the "Annotation statistics"
  button (the table itself is inside `#confidenceModal`). Renders when
  that button does.
- **Cover:** each gene is compared with reference proteins for the same
  gene; identity and coverage are two separate questions; the
  Completeness icon comes from coverage and the Reference icon from
  identity; low identity with high coverage is a complete gene from a
  poorly represented group and is not a failure; "unscored" means no
  reference match, not zero confidence. Thresholds from the context.
- **Figure:** yes, templated. A 2×2 grid of identity against coverage,
  each cell showing its label from `confidence.LABELS` and the icon
  pair it produces, plus the "unscored" case below.
- **Sources:** `bin/report/confidence.py`, spec §6a.2, task 46 §7.

### 4.9 `doc-barcodes` — how barcodes are extracted and checked

- **Trigger:** the "Recovered barcodes" heading (Barcodes). Not
  rendered on terminal reports.
- **Cover:** the panel is a configured list of barcode genes for the
  target; each is taken from the annotated gene on the assembly;
  checks applied (whole number of codons, no internal stop under the
  trialled genetic codes, identity to the reference protein above a
  floor); the three outcomes (recovered, partial, not recovered); what
  the `partial` and `frame` badges mean; the genetic-code column; the
  four not-recovered reasons; that the next step, identification,
  happens outside this workflow.
- **Figure:** yes, static. A short decision flow from "annotated gene"
  through the checks to recovered / partial / not recovered.
- **Sources:** spec §6a.2 Barcodes row, principle 9,
  `BARCODE_DROPOUT_REASONS` and the two explanation constants in
  `bin/report/report.py`. If task 87 (the `trnH-psbA` spacer) has
  merged, cover non-coding loci too.

### 4.10 `doc-read-depth` — read depth along the target

- **Trigger:** the "Read depth along the target" heading (Validation,
  added by task 83); same render condition as its content.
- **Cover:** reads are mapped back to the finished assembly and counted
  at each position; even depth supports the assembly; what a near-zero
  stretch and a roughly doubled stretch each suggest; how to read the
  per-contig badges; how this differs from the coverage-gate estimate
  (measured on the assembly after the fact, not estimated beforehand).
- **Figure:** yes, static. One schematic depth trace annotated with an
  even stretch, a dip and a doubled stretch.
- **Also:** the heading's long tooltip is replaced by the modal. The
  per-contig badge tooltips come from Python and stay plain text.
- **Sources:** the task 83 brief, `depth_view()` in
  `bin/report/report.py`.

## 5. Writing guidelines

- A modal answers three questions, in this order: what was done, what
  the values mean, what good and bad look like. Use those as short
  sub-headings or a consistent paragraph order across all of them.
- 100 to 200 words per modal, excluding the figure. Plain language for
  a bioinformatics graduate. Name each tool once; no flags, config keys,
  process names in capitals or task numbers.
- Use the report's own labels exactly as they appear on the page, in
  bold on first use, so the reader can match text to component.
- A figure replaces a paragraph; it does not decorate one. If a figure
  needs more than a line of caption to be understood, redraw it.
- No modal should need scrolling at `modal-lg` on a 1080p screen. If it
  does, cut text first.
- Draw content from spec §2 and §6a so the report and spec agree. Where
  the spec is wrong or silent, fix the spec (§8).

### 5.1 Tooltip edits

Reformat these as rich tooltips (bold term, one line each):

- **Status** (coverage gate): the three outcomes as a list.
- **Read recruitment** chart: Raw / Clean / Recruited.
- **Estimated coverage** chart: Recruited / Subsampled / Assembled, and
  what the dashed lines are.

Shorten **Estimate basis** to one line, since the coverage-gate modal now
carries the detail.

Replace the tooltip badge with a modal badge: **Assembly graph**,
**Genome annotation**, **Read depth along the target**. Anything the old
tooltip said that is worth keeping goes in the modal.

Add a modal badge where there is no badge today:
Key findings, Homology, Recovered barcodes, Annotation cross-checks,
Plastid quadripartite structure, Annotation statistics.

Leave every other info-badge text as it is.

## 6. Testing

### 6.1 Unit tests (`scripts/tests/test_report.py`)

Follow that module's existing pattern: real templates, a real render,
`base_metadata()` and the two fixture files
`scripts/tests/fixtures/INT-ANIMAL-01.metadata.json` and
`INT-PLANT-01-pt.metadata.json`.

Macro behaviour:

- A plain-string badge renders its text as the tooltip.
- A block-form badge renders its markup attribute-escaped in the page
  source, and unescaping the attribute gives back the authored HTML.
- Text containing `"`, `<` and `&` does not terminate the attribute or
  inject an element, in both forms.
- A badge with `modal=` renders as a button with the modal trigger
  attributes, an `aria-label` and the `text-primary` class, and no tooltip; a
  badge without it renders none of the modal attributes.

Wiring, for each of: `animal_mt` ok, `plant_pt` ok, `low_coverage`,
`no_barcode`, and the terminal statuses `fail`, `no_assembly`,
`invalid_input`:

- Every `data-bs-target="#doc-…"` in the page has exactly one element
  with that ID (no dead triggers).
- Every `id="doc-…"` modal has at least one trigger (no orphan modals).
- No `doc-` modal ID is defined twice.
- No documentation modal is nested inside another `.modal`, and no
  modal trigger badge sits inside a `.modal`.

Conditions:

- `doc-plastid-structure` renders for the `pt` fixture and not the `mt`
  one; `doc-annotation-crosscheck` the reverse.
- `doc-status` renders for all statuses and marks the current one.
- Terminal reports carry `doc-status` (and `doc-coverage-gate` for
  `fail` and `no_assembly`) and none of the Assembly or Barcodes
  modals.
- `#plastidGraphGuideModal` and its button are gone.

Content accuracy:

- The thresholds shown in `doc-homology` and
  `doc-annotation-confidence` equal the Python constants (patch a
  constant in the test and assert the rendered value follows).
- The coverage floors shown in `doc-coverage-gate` equal the fixture's.
- The new context dict is covered to 100% branch coverage.

Existing guarantees:

- `TestRenderSelfContainment` still passes unchanged: no new external
  `src`, `href` or `url(`.
- Element IDs are unique across the whole rendered page for both
  fixtures (this catches colliding SVG IDs).
- `TestRenderFailureFallback` still passes.

Update, do not delete, existing tests that assert the old tooltip text
or the plastid guide modal (`TestSubsamplingModal`,
`TestAnnotationDetailsModal` and any that match on tooltip strings).

Run with `scripts/pytest.sh scripts/tests/test_report.py`, then the
full suite, then flake8 on `bin/report/*.py` and
`scripts/tests/test_report.py`.

### 6.2 Manual browser checks

Render `animal_mt` and `plant_pt` reports from real run output (so the
graph and map SVGs are present), plus one terminal-status report.
`bin/render_report.py` renders from a `metadata.json` without running
the pipeline. Check, and record the results in Outcomes:

- Each modal opens by mouse, by Tab then Enter, and by Tab then Space;
  Escape closes it; focus returns to the badge. Hovering a modal badge
  shows no tooltip.
- Rich tooltips show their formatting, stay inside the window at the
  right-hand edge and at a narrow width, and appear above
  `#subsamplingModal`.
- No modal scrolls at `modal-lg` on a 1080p screen.
- Figures are legible and their colours match the page.
- The fullscreen graph and map modals still open, move their SVG in and
  back, and show node tooltips.
- With the network disabled, the report loads and every modal works.
- "Save as read-only" produces a copy in which tooltips and
  documentation modals still work.
- Firefox and a Chromium browser.

Record the size of each rendered report before and after.

### 6.3 Integration

No workflow step, container or fixture changes, so no integration run
is required. `COLLATE`'s stub does not render a report, so `-stub-run`
does not cover this work; the unit tests and manual checks do.

## 7. Decisions (2026-12-31)

1. **Components:** the ten modals in §4. The executor may merge two
   where their content overlaps heavily, and records any merge, drop or
   addition in Outcomes.
2. **Badge style:** same icon, Bootstrap primary blue; info blue was too
   pale as text (§3.3).
3. **Tooltips:** rich HTML, Bootstrap's own tooltip first (§3.2).
4. **Whole-pipeline overview:** a single "How this report was produced"
   modal is out of scope; it is recorded in `tasks/todo.md`.
5. **Client review:** not required before merge.

## 8. Spec updates

- spec §6a.1: add a "self-documenting" design element. Grey info badges
  give a hover tooltip, which may hold simple formatted HTML (list what is
  allowed); blue ones open a documentation modal instead; the rule for
  tooltip versus modal; documentation is inlined, and its numbers come
  from the render context.
- spec §6a.2: in each tab's row, name the components that carry a
  documentation modal. Replace the mention of the chloroplast graph
  guide button.
- spec §6a.4: if the status modal is reused in the run report, say so.
- spec §6a.5: add `templates/docs/` and the `doc-<topic>.svg` figure
  convention to the implementation notes.
- Correct any spec passage found to disagree with the code while
  writing a modal, and list each correction in Outcomes.

## 9. Suggested order of work

1. Macro, tooltip initialisation and CSS (§3.1, §3.2), with the macro
   unit tests. Reformat the three tooltips in §5.1 and review them in a
   browser before going further.
2. Modal shell, `doc-modals.html`, wiring tests, and one complete modal
   end to end. `doc-annotation-confidence` is a good first: no static
   SVG, and it needs the new context values.
3. Render that state and give the report path to the user, so the
   badge style and the level of detail can be corrected once rather
   than ten times.
4. The remaining modals and figures.
5. Remove the plastid guide modal, trim the superseded text, update
   the spec, run the manual checks.

## 10. Acceptance criteria

- Info-badge tooltips render formatted HTML; the tooltips in §5.1 are
  reformatted or shortened as listed.
- The modals in §4 (or the recorded variation on them) open on click
  and by keyboard from a blue badge, each from a single partial under
  `templates/docs/`.
- A reader of each modal could explain how that component's result was
  produced and how to interpret it, without reading the spec.
- No number in a modal or tooltip is typed into a template.
- `#plastidGraphGuideModal` is gone and its figure is served through
  the new mechanism.
- The report remains one self-contained offline file, within the size
  budget in §1.
- All unit tests in §6.1 pass with 100% branch coverage on touched
  Python; flake8 is clean; the manual checks in §6.2 are recorded.
- Spec §6a is updated.
- Freshly rendered `animal_mt` and `plant_pt` reports are given to the
  user to inspect.

## Outcomes

**Complete (2026-12-31).** All ten modals in §4 are in place, with none
merged or dropped.

- **Tooltip component:** Bootstrap's own. The 5.0.2 sanitiser already
  allows every tag in §3.2, and tooltips draw above modals.
- **HTML only for block-form badges.** The macro sets `data-bs-html` on
  those alone, rather than `html` being on for every info badge (§3.2).
  Plain-string badges stay plain text, so a `<` or a sample value in one
  can never become markup.
- **Modal badge style:** the same "ⓘ" as the other badges in Bootstrap's
  `text-primary`, with no background (user decision at the checkpoint
  review).
- **Annotation statistics badge** sits in the title of the statistics
  modal, not beside its button, at the user's request. This is an exception
  to "No modal badges inside modals" (§3.3) and its test (§6): the
  documentation modal opens over the statistics, which stay open behind it.
  `info-badge-lg` had no other use and was removed.
- **Added macro argument:** `about=` supplies the badge's `aria-label`.
- **Estimated coverage tooltip** also covers "Mapped (median)", a bar
  that task 83 added and §5.1 does not list.
- **Per-contig coverage tooltip** is also a bullet list now, at the user's
  request; §5.1 does not list it.
- **Low coverage rarely means a truncated gene.** `qcovhsp` is the share
  of the annotated gene (not of the reference) in the single best
  aligned stretch, so a frame-shifting indel splits the match and lowers
  it on a full-length gene. Over 9 animal samples from earlier runs, 9 of
  14 genes whose length is not a multiple of 3 scored below the
  threshold, against 15 of 79 in-frame genes. The modal says this.
  With the user's approval, the label "Truncated fragment, well-referenced
  clade" and its icon tooltip became "Broken or partial match", an
  exception to §3.2.
- **Corrections to the brief, from the code:** a barcode whose length is
  not a multiple of 3 is flagged `frame`, not rejected (§4.9). "MITOS2
  only" lists only the calls held back; usable ones are added to the
  annotation (§4.3). A line in the assembly graph is a segment, not a
  contig (§4.5).
- **Report bug fixed:** `plant_mt` reports said MITOS2 had been run. The
  text now follows the assembly target, not the organelle name.
- **Task 87 merged during this task**, so `doc-barcodes` covers
  primer-defined barcodes when the sample's panel has any.
- **Badges follow their content:** the assembly graph and read depth badges
  appear only when there is a graph or a depth track.
- **`doc-assembly-graph` is `modal-xl` on `plant_pt`.** The existing
  chloroplast figure is unreadable at `modal-lg`. It is 945 px tall, so it
  scrolls when the browser's own toolbars take up part of a 1080p screen.
- **`doc-annotation`** has no figure: the map's legend covers strand.
- **Run report:** "Status breakdown" opens the same outcome modal, with
  `error` added.
- **Spec:** §6a.1, §6a.2, §6a.4 and §6a.5 updated. §6a.2 corrected where it
  called a low-coverage gene a truncated fragment.
- **Checked in headless Chrome, network blocked,** on `animal_mt`,
  `plant_pt` and `plant_mt` integration output, a `fail` report made by
  editing real metadata, and a run report. Every modal opens on click,
  closes on Escape, returns focus and does not scroll at 1920 x 1080. Enter
  and Space, tooltips at 1920 and 500 px, tooltips above
  `#subsamplingModal`, the graph and map modals, and a cloned DOM (as "Save
  as read-only" makes) were checked on `doc-annotation-confidence`.
- **Firefox:** badge rendering and two modals opened by script. Keyboard
  use and tooltips were not checked there.
- **Size:** about 32 to 37 kB more per report (budget 60 kB).
