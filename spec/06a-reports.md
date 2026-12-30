## 6a. Report design (per-sample `report.html`)

**Design reference: `bin/report/` (task 43a_report_scaffold.md §2).**
`mock-report.html` has never existed in this repository, and every
`../wf-report-boilerplate/` path below is stale — that module moved to
`bin/report/` (Python package) + `scripts/report/templates/` +
`scripts/report/static/` (task 43a §5.1). The boilerplate module *is*
the design reference: it is trimmed from a prior Nextflow workflow
specifically to preserve the paradigms this project extends, so wf5's
report stays structured like the other workflows in the family.
§6a.3's list still applies as a **negative constraint** — those
elements must not appear — even without a mock to point at.

### 6a.1 Design elements to adopt

- **Bootstrap-based single-file HTML** — self-contained, no external asset fetch, viewable offline.
- **Organelle-specific H1 title**, derived at render time rather than hard-coded: `organelle: "mt"` → *Mitochondrial genome assembly*, `organelle: "pt"` → *Chloroplast genome assembly*. A report that calls itself "Organelle assembly + barcode recovery" makes the reader work out which organelle they are looking at from the body; the title should tell them. The mapping lives in the renderer as a constant, not in a template.
- **Everything below the heading block lives in a tab.** The heading block — H1 title, sample ID, DAFF logo, subtitle — is the only always-visible content. *Key findings* is the top of the **Overview** tab, not a separate header row above the strip.
- **Four reader-perspective tabs, not one tab per pipeline stage:** *Overview*, *Validation*, *Assembly*, *Barcodes*. The pipeline's stage boundaries are an implementation detail; a biosecurity officer asks "did it work, should I trust it, what did I get, which barcodes can I use" — the tabs answer those questions in that order (task 46_report_enhancement.md §4: trustworthiness precedes content, and on a soft-failed sample Validation is already the terminal tab, so it sits where the reader arrives next after Overview). Several stages therefore share a tab, and one stage's output (the coverage gate) is deliberately filed under the question it answers rather than the stage that produced it.
- **Overview is tab 1 and opens by default**, so the first thing a reader sees is *Key findings*. It also mirrors every warning raised on any other tab, via a `warnings` list in the render context — so a caveat is never visible only behind a tab a reader might not open.
- **Modal dialogs for detail views** — e.g. full parameter dump, tool versions with commit/build hashes. Keeps the main flow terse; detail one click away.
- **Interactive charts** where a plot beats a table — filter yield (Overview), per-contig mean coverage (Assembly), barcode recovery (Barcodes). All bar charts. Plotly is the mock's choice; keep unless it turns out to bloat the file substantially at multi-sample scale. Read-length and Q-score distributions are **not** re-rendered from NanoPlot's standalone Plotly HTML — scraping trace JSON out of them is fragile against every NanoPlot release ([rule 19](../CONSTITUTION.md)); link out to NanoPlot's own embedded report instead.
- **Inline SVG for the annotated organelle map** — clickable/hoverable gene features with tooltip metadata (name, strand, coordinates, source, confidence score).
- **"Negative clarity" front-and-centre** ([brief.md §3.8](brief.md)) — when no organelle is assembled or no locus is extractable, the *Key findings* block says so explicitly at the top of the default tab, not buried behind a tab the reader must choose to open. `no_assembly` and `no_barcode` must never read as the same outcome, and `low_coverage` must never read as a failure (task 43a §7).

### 6a.2 Tab outline (our pipeline's content)

The heading block (H1 organelle-specific title per §6a.1, sample ID,
logo, subtitle) sits above the strip. Everything else is in one of four
tabs.

| Tab | Content source | Notes |
|---|---|---|
| **1. Overview** (default) | Derived summary + `samples.csv` (§0) + `NANOPLOT_RAW`/`NANOPLOT_CLEAN` + run provenance | Four blocks, in this order. **(a) Input params and run context** — a compact, visually subordinate strip: sample_id, kingdom, organelle, and any submitter-supplied optional columns from `samples.csv`; the "view all parameters" and "view tool versions" modals; the facility / analyst / analysis-started / analysis-completed / wall-time panel; and the run provenance lines (pipeline commit, reference-bundle version and build date). Kept compact and above Key findings so it orients the reader without pushing Key findings below the fold (task 46_report_enhancement.md §3.1). **(b) Key findings** — sits beside the warnings mirror in one row (8/4 columns, stacking below `md`, Key findings first), a table whose severity is shown with a small round badge to the left of each value (coloured and iconed by severity, never a row tint) rather than drowning the figures in a coloured row — `low_coverage` carries the informational badge, never a warning/danger one (task 54_report_ui_enhancements.md §3). The table opens with an "Input file size" row: the total on-disk size of the submitted read files, from `metadata.json`'s `intake`, with a neutral badge and the file count when there is more than one file (task 74_key_findings_input_file_size.md). On terminal pages (`invalid_input`, `fail`, `no_assembly`) it follows the Outcome row. The "Assembly size (all contigs)" row is the whole metaFlye assembly; beside it an **Organelle target length** row shows the binned target's summed length against the expected range (`5,340 bp (expected 15–20 kb)`; `≥ 200 kb` for `plant_mt`), with an `info` badge when short and `success` otherwise. For an `ok` sample with `recovery.completeness` `partial` the Outcome is an `info` badge naming the short target and/or the panel loci not found, and says the result is incomplete, not failed ("Clean recovery." never renders); `low_coverage` + partial appends the same sentence, and `unknown` renders a `secondary` "could not be assessed" Outcome. Partial reasons are mirrored to the warnings list as `info`, tagged Assembly (length) or Validation (missing loci) (task 69_partial_recovery_flag.md). The top BLAST hit's value renders in a smaller font, since the subject title can be long. This is the negative-clarity surface of §6a.1's last bullet and it remains the first thing the eye lands on. **(c) The warnings mirror** — every warning raised on any other tab, each labelled with the tab that owns it. **(d) Sequencing data quality** — pre/post read stats and the filter-yield summary from CHOPPER + FILTLONG, from `metadata.json`'s `read_qc`, laid out as a table and a vertical filter-yield bar chart side by side (task 54 §3.4). Read QC is an *input* property, not a result, which is why it sits here rather than with the analysis tabs: it tells the reader what they submitted and how much of it survived filtering. Link out to NanoPlot's own full report rather than re-rendering its distribution plots. |
| **2. Validation** | `RECRUIT` + `COVERAGE_GATE` + `BLAST_VALIDATE` + `annotation.cds_crosscheck` | "Should I trust it." Everything bearing on the result's trustworthiness, gathered in one place regardless of which stage produced it. **Recruitment + coverage gate:** a short Status / Subsampling / Warnings table opens the section — the gate decision (pass / pass-with-warning / soft-fail) as a badge with a one-line meaning; subsampling as a "Details" button opening a modal (fraction, seed, pre/post-subsample coverage) when it ran, or "Below threshold — not performed" when it did not; and any gate warnings, or "None" (task 54 §4.1 and follow-ups). An **Estimate basis** row states what the deciding estimate counted ([§2.1.2](02-stages.md#212-estimation-formula)); where it is aligned bases and counting whole reads would read at least 1.2× higher, both figures are shown ("Estimated 24.56× from bases aligned to the target reference panel; 76.36× counting whole reads."). A `total_recruited` basis carries a warning that the estimate may over-state depth, and says so when it is the fallback from a failed panel mapping. Beside it, two bar charts. **Bases (Mb):** Raw → Clean → Recruited, from NanoPlot raw, NanoPlot clean (post CHOPPER + FILTLONG) and `total_recruited_bases` — each stage a true subset of the one before, so each drop is attributable to exactly one pipeline stage (QC, then recruitment). **Estimated coverage** (log scale): the estimate the gate evaluates (labelled "Recruited", on the basis the row above states), the post-subsample estimate when subsampling ran, and Flye's own mean depth per selected target contig (labelled "Assembled" for one contig, by contig ID for several), with the HARD MIN / WARN / MAX floors (§2.1) as labelled dashed lines. Bars are named by their x-tick labels and exact figures show on hover — a deliberate exception to [rule 18](../CONSTITUTION.md)'s visible-without-hovering default for these charts. A missing figure leaves its bar out rather than drawing a zero-height bar. On a **pass with warning** (`low_coverage`, [§2.1.3](02-stages.md#213-decision-matrix)) this tab carries a prominent warning that the assembly was produced under the warn floor and that missing genes and fragmented contigs are expected — the reader must not read incompleteness as a negative finding. On plant targets, also the sibling-organelle split of the recruited pool from `sample_status.json` — `target_assigned_bases` vs `sibling_assigned_bases` and the resulting `sibling_organelle_fraction` ([§2.1.5](02-stages.md#215-sibling-organelle-carry-over-in-the-estimate)). Where `coverage_basis` is `total_recruited`, say so: the sibling split was unavailable and the estimate may over-state target depth. **Homology:** top hits per target contig against the kingdom-appropriate RefSeq organelle DB (§4.2) — identity, coverage, subject accession. Explicit note when top-hit identity is below species-threshold — flags novel/underrepresented taxa without pretending to *assign* them (assignment is Taxodactyl's job — see [brief.md §2](brief.md) boundary). **Annotation cross-checks:** where `annotation_summary.json` records `cds_crosscheck` disagreements between miniprot and MITOS2, surface them — two independent methods disagreeing on a gene is a real QC signal — along with `genetic_code_agreement: false`; the genetic-code table used by each annotator is shown by name (e.g. "Invertebrate mitochondrial"), never a bare NCBI table ID, with the raw table number kept reachable in a tooltip. When a sample soft-failed, **this tab is the terminal content** — no assembly was attempted, and the Assembly and Barcodes tabs must say so rather than render empty tables. |
| **3. Assembly** | `METAFLYE` + `BANDAGE_NG` + `BIN_TARGET` + `ROTATE_TARGET` + `ANNOTATE` → `JOIN_ANNOTATION_SCORES` | "What did I get." **Rotation (task 76):** shown under *Genome annotation*, below its button row, since it explains the map's and GFF's coordinates — one line per circular target contig from `rotation.json` — "Rotated to start at COX1 (reverse-complemented).", "Rotated to start at COX2 — COX1 not found.", "Not rotated: no anchor gene found; coordinates follow Flye's arbitrary origin." (warning styling, mirrored to Overview), or "Not rotated: contig is linear."; nothing for targets with no configured anchors. **Plastome frame (task 81):** a canonical `plant_pt` target shows nothing here when its orientation was set; the convention is explained in [docs/plastome_orientation.md](../docs/plastome_orientation.md) and the choices are in `rotation.json`. It shows a warning, mirrored to Overview, when no LSC anchor gene was found, and another when the assembly graph's links do not support the region junctions. **Tandem collapse (task 75):** in the same block, a `collapsed` contig adds an info line ("Flye assembled this contig as 2 tandem copies of the genome (33,905 bp). One copy was kept (16,951 bp), starting at COX1."); an `unresolved` one adds a warning, mirrored to Overview ("This contig repeats itself (period 16,951 bp, 77 % of 31-mers) but the repeat does not tile the circle, so it was not collapsed. Length, gene order and barcodes may count some genes twice."); `single` and `not_tested` add nothing. Assembly statistics (contigs, N50, total bp) sit alongside the per-contig mean coverage chart (target and secondary contigs get one bar each; all off-target contigs collapse into a single summary bar showing their length-weighted mean, min–max whiskers and the contig count in its label, with per-contig figures kept in the modal — task 59_collapse_offtarget_coverage_bars.md) and the assembly graph, all three in one row (task 54 §5.2) — the graph is about how the assembly was put together, not genome annotation, so it moved out from under that heading. **The assembled target organelle FASTA can be copied to the clipboard or downloaded from here** (task 54 §5.1) — labelled as the target contig(s) only, not the whole metaFlye assembly, which may carry secondary/off-target contigs too. The per-contig breakdown (length, coverage, circularised y/n) lives in a modal. Polishing is Flye's built-in single-iteration pass — no separate polish section until MEDAKA is un-deferred (§7 Q6). Binning classification (target / secondary / off-target). **The graph is an inline, node-labelled SVG** ([§2 stage 10](02-stages.md#2-stage-detail)), injected into the DOM rather than shown via `<img>` so its per-node tooltips bind — the same treatment the organelle map gets, and the reason stage 10 emits SVG instead of PNG. Hovering a node names the GFA segment (`edge_3`), lists the contig(s) whose `graph_path` traverses it, and — since stage 10 now runs after `BIN_TARGET` (task 52) — names the binning bucket(s) those contigs fall into. It stays a **diagnostic**, but is no longer colour-blind to binning: node colour matches the per-contig table/coverage chart's palette (target/secondary/off-target), a segment traversed by contigs from more than one bucket is shown in an explicit **mixed** colour rather than resolved to one, and a segment with no classified traversing contig keeps a distinct neutral colour. A static colour key under the graph explains all five states. Carries the plastid QC signals of [§3.6](03-organelles.md#36-plastid-quadripartite-canonicalisation): the edge-count reading, the "canonical structure, no taxonomic support" warning when the `path1` substitution was withheld, and `target_source` provenance when it was applied. **No BUSCO** — mock includes it, our spec does not (kingdom-agnostic organelle BUSCO sets are patchy; revisit if needed). **The annotated organelle map lives under *Genome annotation*, now at full section width** with the graph gone from beside it: inline SVG, clickable/hoverable gene features, Bootstrap-styled tooltips (task 54 §5.5; the standalone `<id>.map.svg` keeps its native `<title>` tooltip). **Exon blocks (task 66):** a multi-exon CDS is one hoverable feature drawn as one wedge per exon joined by a thin line across each intron, with the exon count and coordinates in its tooltip; single-exon features are drawn as one wedge. **Plastid segment ring (task 66):** on `plant_pt`, when canonicalisation substituted `path1` and the recorded segment lengths sum to the genome length, each panel carries an inner ring of four labelled, hoverable segments (LSC, IRb, SSC, IRa; both IRs share a colour) with tooltips giving name, coordinates and length, and the legend gains the segment colours; on the path2 panel the SSC is labelled inverted. Otherwise no ring is drawn. Only barcode-panel genes are labelled; every other gene is tooltip-only on every target. **"Show duplicates (n)" switch (task 78):** on a single-copy target the map also carries the summary's `secondary_loci` (weaker hits for genes already annotated elsewhere, [§3.9](03-organelles.md#39-single-copy-genes-on-animal-mitogenomes)) in a hidden group, drawn with a dashed outline and muted fill on a thin track beside each strand's ring (one wedge per exon, joined by a thin line that does not take the pointer; secondaries whose exons overlap step onto further lanes away from the ring, so each keeps its own hover target; barcode labels move out by one lane per extra + strand lane so they stay clear), never labelled as barcodes, each with a tooltip naming the gene, its identity and the annotated primary. A Bootstrap form switch, off by default and in one row with the "Annotation statistics" and GFF buttons above the map, reveals them by toggling a CSS class; an info badge beside it says what a duplicate is. The switch is hidden when `secondary_loci` is `[]` or `null` (or absent, on an older summary). Shown state is per view, not persisted. The standalone `<id>.map.svg` has no script, so it shows primaries only; `annotation_summary.json` is where a standalone reader finds the secondaries. The "Annotation statistics" modal lists the same secondaries in a **Duplicates (not annotated)** table under the confidence table — gene, contig, start, end, strand, miniprot identity, reference protein and the annotated primary's coordinates — shown only when there are any. **Annotated barcode panel loci are named on the map**, outside the feature ring with a short leader line, by matching each drawn CDS feature's gene symbol against the target's barcode panel (the same case-insensitive match `EXTRACT_BARCODES` uses) — a label means "this panel locus was annotated", **not** "this barcode was recovered"; pass/partial/dropped is the Barcodes tab's job, and the map has no access to that outcome (task 54 §5.4). tRNA/rRNA features come from MITOS2 on `animal_mt` and barrnap on `plant_pt`; `plant_mt` is CDS-only pending [§8 item 3](07-open-questions.md#8-remaining-open-questions) and **must say so** rather than leaving the absence to be inferred ([principle 7](../CONSTITUTION.md)). When the summary's `non_cds_known_gaps` is non-empty (`plant_pt`), the Genome annotation section shows a "Known limitations of this annotation" list in `info` style — gaps of the method, never a warning or danger badge, since they are not problems with the sample (task 65). Confidence detail — `pident`/`qcovhsp`/`bitscore` from `annotation_summary.json`'s `cds_scores` (task 40) — lives behind an "Annotation details" modal, read as two independent axes rendered as separate Completeness/Reference icons: high identity + low coverage is a truncated fragment of a well-referenced gene (Completeness: warning), low identity + high coverage is a complete gene in an under-referenced clade (Reference: an informational marker, **never** a failure/danger icon — task 46 §3.2). A feature with a `null` triplet (no blastp hit against its own gene's panel) renders as an explicit unscored marker on both axes, not as zero confidence. The report may sort or style features by score — that is the only consequence a score is permitted to have (task 40 §5); it never changes which features appear or a sample's status. `status: "annotator_failed"` (task 41) must render distinctly from `ok_cds_only`: both ship a CDS-only annotation, but `ok_cds_only` is the honest provisional state of a target with no annotator configured, while `annotator_failed` is a configured annotator that ran and returned nothing — the `reason` field names the tool and exit code and must be shown, not just the CDS-only feature set. A reader must never mistake a tool failure for a provisional-by-design state. The annotation GFF downloads from here (§7). |
| **4. Barcodes** | `EXTRACT_BARCODES` + `barcodes.fasta` | "Which barcodes can I use." Per-locus: extracted length, ORF status, genetic code used (shown by name, as in tab 2), coordinates, protein-identity to the miniprot reference. A `partial` locus (task 51 — a strongly-supported locus trimmed to its longest stop-free stretch rather than dropped) is listed **alongside the passes**, never under dropped loci, with a visible badge/warning styling and both lengths shown ("1,417 / 1,522 nt, trimmed at internal stop") — a partial is a real, incomplete result, not a failure ([principle 7](../CONSTITUTION.md)). Panel loci genuinely **not** recovered are listed separately with the reason (`not_found` / `invalid_length` / `identity_below_floor` / `internal_stop_codon`) — an absent locus rendered as a blank row is the "output indistinguishable from a confident negative" principle 7 forbids. This not-recovered section renders only when there is something to show — a sample with every panel locus passed or partial (no drops) does not get an empty "nothing was dropped" table (task 54 §6). **The recovered barcodes (pass and partial alike) download as FASTA from this tab**, embedded as a `data:` URI so the download survives the report being emailed on its own; individual sequences are viewable in-page via the boilerplate's sequence-display modal. The loci here are drawn from the same miniprot CDS features the Assembly tab's map renders, so a `pass` locus shown on the map and a locus shipped in `barcodes.fasta` are **the same object**; a `partial` is a trimmed sub-span of that same feature, not a second one — say so, rather than leaving a reader to guess whether they are two views of one thing or two independent analyses. |

### 6a.2a Intake failure and "QC unavailable"

- **`invalid_input` per-sample page.** Terminal status, same style as the
  coverage-gate failure page. Key findings carries one danger row with
  `sample_status_reason` (e.g. "barcode17.fastq.gz is corrupt: the gzip
  stream breaks after read 454,438. Re-export or re-upload the file.").
  The Validation tab shows a per-file table from `metadata.json`'s `intake`
  block instead of the recruitment/coverage section; Assembly and Barcodes
  say no analysis was attempted.
- **QC unavailable.** When a NanoPlot report is missing, `read_qc` carries
  `unavailable_reason`. The Overview shows it as a warning in place of the
  QC table (both reports missing), and mirrors it in Warnings (either
  missing). No empty table is rendered.

- **Assembly graph or organelle map unavailable.** When `diagnostics`
  records a reason (see [§2.1.4](02-stages.md#214-cross-sample-failure-isolation)),
  the Assembly tab shows it as an `info` notice where the picture would
  be, and the Overview mirrors it in Warnings as `info`. `sample_status`
  is unaffected. `not_applicable` shows nothing.

### 6a.2b Deduplicated input (task 71)

- **Per-sample notice.** When `metadata.json`'s `intake.deduplication.ran`
  is true, the Overview's Sequencing data quality section opens with a
  warning-style notice, e.g. "37,003 duplicate reads (every read appeared
  twice) were removed before analysis. Raw QC below describes the file as
  submitted." Never shown when no duplicates were found. `sample_status`
  is unaffected.
- **Run level.** `run_manifest.json` samples carry `deduplicated`, and the
  run report marks those samples with a "deduplicated input" badge.

### 6a.3 Elements to leave in the mock

- **SPAdes references / SPAdes-specific stats.** We use metaFlye — swap all assembler mentions.
- **BUSCO section.** Not in our spec. Do not add.
- **`core_nt` / their specific BLAST subject DB.** We validate against kingdom-partitioned RefSeq organelle DBs (§4.2).
- **Their proposed-taxonomy panel.** Downstream of our boundary — Taxodactyl produces taxonomy; our report reports homology hits only.
- **Their fixed gene panel details.** Loci come from Taxodactyl's accepted-loci config at runtime ([brief.md §3.7](brief.md)).

### 6a.4 Run-level `run-report.html`

Uses the same visual language as the per-sample report but content is a
cross-sample overview:

- Sample count + status breakdown: `ok` / `low_coverage` (assembled below the warn floor — results are real but incomplete, [§2.1.3](02-stages.md#213-decision-matrix)) / `no_assembly` (recruited but nothing assembled) / `no_barcode` (assembled but no locus extractable) / `fail` (soft-failed at COVERAGE_GATE, no assembly attempted) / `invalid_input` (the uploaded reads failed the intake integrity check, task 61 — the operator action is to fix and re-upload the file) / `error` (unexpected tool crash). This is the vocabulary of [CONSTITUTION principle 7](../CONSTITUTION.md), read from each sample's `metadata.json` `sample_status` field; `error` is the one value C7 derives itself, since a sample that crashed never produced a `metadata.json`. **`no_assembly` and `no_barcode` are separate states** and must not be merged into a single "no recovery" bucket: the first means nothing was assembled, the second means an organelle *was* assembled and is shipped as a real standalone output — only the barcode claim is negative. **`invalid_input` is neither `fail` nor `error`**: it names a bad upload, not a coverage decision and not a pipeline bug, and its reason names the file, the error kind and the read number. **`fail` and `error` are likewise not the same event**: `fail` is a coverage decision the pipeline made deliberately about the sample, `error` is the pipeline breaking. Label them so an operator can tell "this sample was too shallow" from "this run has a bug".
- Per-sample summary table — one row per sample_id, columns: kingdom, gate status, assembly outcome, coverage, top BLAST hit, panel recovery count. Each row links into `<sample_id>/report.html`. `low_coverage` rows are visually distinct from `ok` rows — a batch skim must not let a warned partial recovery read as a clean one. The panel recovery column shows a `partial` barcode (task 51) distinctly from a full pass — e.g. `5/6 (+1 partial)` — rather than folding it into the passed count. An `ok` / `low_coverage` row whose `recovery.completeness` is `partial` (task 69_partial_recovery_flag.md) carries an extra `partial` pill beside its status, and the status breakdown shows a sub-count such as `ok: 3 (1 partial)`; the status counts themselves are unchanged. A row with a missing assembly graph or organelle map carries a `diagnostic missing` pill in the same place, with the reason as its tooltip (`diagnostics_unavailable` in `run_manifest.json`).
- Run-level provenance panel: reference bundle version (§4.4 `manifest.json`), pipeline commit, samplesheet path + hash, invocation timestamp.

### 6a.5 Report implementation boilerplate

The renderer (task 43a_report_scaffold.md) is the boilerplate module,
extended rather than redesigned, split across three locations:

- **`bin/report/`** — the Python package. `report.py` exposes a single
  `render()` entry point, called in-process by `collate.py` (C6);
  `render_report.py` at `bin/`'s top level is the standalone CLI
  wrapper task 45_run_report.md (C7) reuses. Wrapped in a try/except at
  the call site — a rendering defect yields a minimal fallback report
  naming the sample, never a crash that takes the whole sample's
  bundle down (task 43a §5.2).
- **`scripts/report/templates/` + `scripts/report/static/`** — Jinja
  templates and the vendored Bootstrap 5 / Plotly / DataTables assets,
  staged into `COLLATE` (and `RUN_REPORT`) as explicit `path` inputs
  from a value channel in `main.nf`, not via `bin/`'s auto-staging —
  `bin/` is staged onto *every* process, and the 1.6 MB of vendored JS
  is only needed by the two report-emitting stages.
- **Self-contained single-file HTML** — all CSS, JS, and images inlined
  at render time. No external asset fetch; report is viewable offline
  and archivable as-is.
- **`metadata.json` is the only JSON input** (task 43a §3) — the prior
  glob-based `Config` result-file discovery, keyed off a per-sample
  `RESULT_DIR`, is retired. Task 42 already inlines every diagnostic
  payload into `metadata.json`; re-deriving values by globbing the work
  directory would give the report a second, unvalidated path to the
  same numbers (rule 18).
- **Class-based result objects** (`results.py`): `AbstractDataRow` for
  single-row typed structs and `AbstractResultRows` for tabular results
  driven by a CSV schema in `schema/`. Kept from the boilerplate for
  task 43b_report_stage_tabs.md's tabular stage content; `metadata.json`
  fields go straight into the render context, so no concrete
  `AbstractDataRow` subclass exists yet.
- **Tabbed layout (`content-tabs.html`)**, with a reusable
  analyst-comment macro (`subjective.html`) and a save-as-read-only
  workflow (`save-modal.html` + `save-report.js`). The strip carries
  §6a.2's four reader-perspective tabs — Overview (default), Assembly,
  Validation, Barcodes — **not** one tab per pipeline stage. Task 43a
  fixed the strip's shape against the earlier eight-stage layout; task
  43b_report_stage_tabs.md restructures it to the above and fills the
  panes.
- **Renderer inputs beyond `metadata.json`.** The file-shaped artefacts
  are passed as separate arguments and inlined at render time: the
  organelle map SVG and the Bandage assembly-graph SVG (both injected
  into the DOM, not via `<img>`, so per-feature and per-node tooltips
  bind), the annotation GFF (base64 `data:` URI), the two NanoPlot HTML
  reports,
  `barcodes.fasta` for §6a.2 tab 4's FASTA download, and the assembled
  target organelle FASTA (`organelle_assembly.fasta`, base64 `data:`
  URI) for §6a.2 tab 3's copy/download buttons (task 54 §5.1) — the
  same file `COLLATE` already copies into the sample bundle, reused
  rather than inlined twice. Wall-time
  reporting additionally needs the workflow start timestamp passed
  through `COLLATE`, since `metadata.json` carries no timing data.
- **`params.facility` and `params.analyst_name`** supply the submitting
  lab and analyst for the Overview tab's run-context panel. Both
  default to null and render as `-` when unset — an unset field must
  read as "not supplied", never as an empty row that looks like a
  missing result.


### 7 Specific feature requests

- Annotation GFF file should be available for download
