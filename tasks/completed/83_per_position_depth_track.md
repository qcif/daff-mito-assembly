# Task 83 — Per-position read depth along the target

**Phase:** P4 (report content), with a new pipeline stage. Adds a
stage after `ROTATE_TARGET`, a new custom-logic component (C14,
`bin/target_depth.py`), a COLLATE input, a report chart, and updates
specs §1, §2 and §6a.2.

**Status:** complete (2026-12-31). **Preconditions:** task
80_optional_diagnostic_joins.md (this output joins COLLATE as an
optional diagnostic) and preferably task
81_plant_pt_conventional_frame.md (so the track is drawn in the final
`plant_pt` frame). Task 79_coverage_gate_aligned_bases.md is not a
precondition, but §2.4's comparison is most useful once it has landed.

## Overview

The report shows one coverage number per contig, taken from Flye's
`assembly_info.txt`. That is an average, and an average hides the
things a reviewer most wants to see: a stretch with almost no reads
(where the assembly may be wrong or joined across a gap), a stretch at
double depth (a collapsed repeat, or a nuclear copy pulling in extra
reads), or depth that falls away towards one end of a linear contig.
Spec §6a.2 asked for a per-contig coverage plot; task 43b drew Flye's
averages instead because nothing in the pipeline computed depth per
position.

This task adds that measurement. After the target contig is final
(binned, rotated, de-duplicated), map the reads that went into the
assembly back onto it and count how many cover each position. The
result is a depth track per target contig: a line chart on the
Assembly tab, and a few summary numbers in `metadata.json`.

It also answers two open questions as a side effect. Task 75 noted that
the coverage shown for a tandem-collapsed contig is Flye's figure for
the doubled contig (follow-up (d)); a re-mapped depth is correct for
the collapsed sequence. And task 79 needs a per-sample "true depth" to
judge the coverage gate's estimate against. This stage provides it on
every run, not just in hand measurements.

Source: former tasks/todo.md item, "Per-sample report — per-position coverage depth
track".

## 1. Constraints

- **Data, never a gate (principle 7, spec §3.7.3).** Depth never
  changes `sample_status`, binning or barcodes. Low-depth regions are
  reported, not acted on.
- **Diagnostic, optional join (task 80).** If the stage fails, the
  sample still completes with the depth track recorded as unavailable.
- **Containers (rules 11, 12, 19).** No new image. The
  `daff-wf5-coverage-gate` image already has Python 3.12 and minimap2
  2.31. Compute depth in Python from minimap2's PAF output. Don't add
  samtools or mosdepth unless PAF turns out to be inadequate, and if it
  is, record why in Outcomes.
- **Rule 14.** The depth computation lives in `bin/target_depth.py`
  with a pytest module, at 100 % branch coverage. The `.nf` script block
  stays a thin call.
- **Rule 13.** Reads and target arrive as `path` inputs from channels.
- **Thresholds are config (principle 9).** The low-depth threshold and
  window count are `params.depth_track.*`, provisional, with a comment
  saying so.

## 2. Definitions

### 2.1 Which reads, which sequence

- **Reads:** the gated FASTQ, i.e. exactly what METAFLYE assembled
  (post-subsample where the gate subsampled). Record the subsample
  fraction alongside so the figure can be scaled back to the recruited
  pool.
- **Target:** `ROTATE_TARGET`'s output, so positions match the
  annotation GFF, the organelle map and `organelle_assembly.fasta`.
- **Alignments:** primary alignments only, all MAPQ values (MAPQ 0 is
  expected in repeats). Minimum alignment length and identity filters
  as config, defaulting to task 68's hand method (≥ 1 kb or most of the
  read; ≥ 80 % identity), so nuclear repeat reads with short hits do not
  inflate the track.

### 2.2 Circular contigs

A read that spans the origin of a circular contig cannot align across
it to a linear reference, so naive depth dips at both ends. For
contigs `bin_metadata.json` marks circular, map against the sequence
with its first few kb appended to its end, then fold positions beyond
the length back to the start (pseudocode: `pos % length`). Linear
contigs are mapped as they are; real end effects stay visible.

### 2.3 Repeats

- **Plastid inverted repeat:** reads from the IR align equally well to
  both copies. A primary alignment picks one, so each copy gets about
  half of the IR reads and the track stays roughly level across the
  IR. That is expected and should be stated in the chart's caption, not
  "fixed".
- **Plant mitochondria** carry large repeats too; same behaviour.

### 2.4 Summary figures

Per target contig, in `metadata.json` under the assembly section
(pseudocode):

```
depth:
  per_contig:
    - contig, length, median, mean, p5, p95,
      low_depth_fraction   # fraction of positions below threshold
      zero_depth_runs      # [start, end] of any uncovered stretches
  sample_median            # length-weighted over target contigs
  gate_estimate_ratio      # coverage gate estimate / sample_median,
                           # both on the gated (post-subsample) basis
  filters: {min_aligned_bp, min_identity, primary_only: true}
```

`gate_estimate_ratio` is recorded for calibration (spec §9 item 2), not
used for anything.

### 2.5 Track output

`depth.json` (diagnostic), per contig: the window size and the mean
depth per window. Window count is config (on the order of 1–2 thousand
points per contig), so a 400 kb `plant_mt` contig and a 16 kb
mitogenome both draw at a sensible resolution and the report stays
small.

## 3. Scope

### 3.1 Process (`modules/local/target_depth.nf`)

- `TARGET_DEPTH`, label `process_low`, coverage-gate image (add to
  `conf/containers.config`).
- Inputs: `ROTATE_TARGET.out.binned` target FASTA joined with the
  gated reads from `ch_gated.ok`, and `BIN_TARGET.out.metadata` for
  circularity. Output `depth.json`. Stub writes a minimal valid JSON.
- Skips cleanly (writes an empty-but-valid JSON) when the target FASTA
  is empty.

### 3.2 C14 (`bin/target_depth.py`)

- Runs minimap2 (`map-ont`, PAF with `-c` only if needed for identity),
  checks the return code (spec §1a pipefail rule), applies the filters,
  builds per-position depth with a difference array per contig, folds
  circular overhangs, writes windows and summaries.
- Main parts are pure functions over parsed PAF records, so tests don't
  need minimap2.

### 3.3 Wiring and COLLATE

- Join `depth.json` into COLLATE using task 80's optional-diagnostic
  pattern.
- C6 copies `depth.json` to `diagnostics/` and lifts §2.4 into
  `metadata.json`.
- Schema update.

### 3.4 Report (Assembly tab)

- A Plotly line chart per target contig (depth vs position), in the
  report's existing Plotly style, with the low-depth threshold as a
  dashed line and zero-depth runs shaded. On `plant_pt` with recorded
  segment lengths, shade LSC / IR / SSC bands to match the map's
  segment ring. Caption explains §2.3.
- Keep Flye's per-contig mean coverage bar chart. Add the median from
  this stage beside it, labelled so the two sources are clear.
- Validation tab: the "Estimated coverage" chart gains a "Mapped
  (median)" bar from this stage.
- Missing `depth.json` shows task 80's unavailable notice.

## 4. Testing

### 4.1 Unit tests (`scripts/tests/test_target_depth.py`)

At 100 % branch coverage:

- Depth from a handful of synthetic PAF records, checked base by base.
- Filters: short hit dropped, low identity dropped, secondary dropped,
  MAPQ 0 kept.
- Circular fold: a read spanning the origin counts at both ends; linear
  contig untouched.
- Windowing: exact window means; contig shorter than the window count.
- Summaries: median, percentiles, low-depth fraction, zero-depth runs
  (none, one, at an end).
- Empty target; no alignments; minimap2 failure exits non-zero.
- `gate_estimate_ratio` with and without a gate estimate.

Report tests (`test_report.py`): chart rendered, plant_pt bands,
unavailable notice, older metadata without `depth`.

### 4.2 Stub run

Wiring passes; stub JSON reaches COLLATE.

### 4.3 Integration

For each assembling fixture:

- `diagnostics/depth.json` exists and `metadata.json` has `depth`.
- `sample_median` is within a broad ratio of Flye's mean depth for the
  target contig (e.g. 0.5–2×). A ratio, not absolute bounds, so it
  survives assembly variation (rule 19).
- `INT-ANIMAL-01` (circular): depth in the first and last 500 bp is not
  far below the contig median, which checks the circular fold.
- Record each fixture's `gate_estimate_ratio` in Outcomes as input for
  spec §9 item 2.

Add a new `expected/*/depth_bounds.json` only if the ratio checks need
per-fixture values.

## 5. Spec updates

- spec §1 flow diagram: new stage after 9a (numbering per the existing
  scheme, e.g. "9b `TARGET_DEPTH`").
- spec §2 stage table and §2.2 custom-logic list: C14.
- spec §6a.2: replace the per-contig coverage wording with the depth
  track plus Flye's averages; the Validation chart's new bar.
- spec §1 output layout: `diagnostics/depth.json`.

## 6. Out of scope

- A depth ring on the organelle map. Worth considering once the chart
  exists; add to tasks/todo.md if wanted.
- Acting on depth (masking, re-binning, gating).
- Depth on non-target contigs.

## 7. Acceptance criteria

- Every assembling sample has a depth track and summary; a failure of
  the stage leaves the sample otherwise intact.
- Circular contigs show no artificial end dip.
- flake8 clean; C14 at 100 % branch coverage; stub and integration
  runs pass; a re-rendered report checked by eye for one fixture per
  target.
- tasks/todo.md: nothing to remove; the items this task covers were
  removed when the brief was written (2026-12-16).

## Outcomes

Completed 2026-12-31. `TARGET_DEPTH` runs after `ROTATE_TARGET` and
only `COLLATE` reads it. PAF was adequate, so no samtools or mosdepth.

**Fixture figures** (gate estimate is after subsampling)

| Fixture | mapped median | Flye mean | gate estimate | gate / mapped |
|---|---|---|---|---|
| `INT-ANIMAL-01` | 61x | 67x | 77.16x | 1.27 |
| `INT-PLANT-01-pt` | 140x | 153x | 254.13x | 1.82 |
| `INT-PLANT-01-mt` | 5x | 5.8x | 28.48x | 5.70 |

The plant ratios are high because those targets still count whole reads
(tasks/todo.md, "Plant floors on an aligned basis").

**Choices the brief left open**

- **A rebuilt plastome counts as circular.** It is named `path1` and has
  no entry in `bin_metadata.json`'s contig list, so C14 uses
  `substitution_applied`.
- **Overhang is 10 kb.** On the animal fixture the last 500 bp read 58x
  with no overhang, 75x with 3 kb, 84x with 10 kb and no more with 20 kb.
- **Each read base is counted once.** A read longer than the overhang can
  give two primary alignments that share read bases, which would inflate
  the start of the contig. The shorter one is clipped.
- **`gate_estimate_ratio` is computed in C14**, so the process also takes
  `coverage.json`.
- **Low-depth threshold is 10x**, provisional.
- **Flye chart.** The mapped median is a diamond on the contig's row. A
  rebuilt plastome gets its own row, since Flye never reported it.
- **The depth charts are in the Validation tab**, not the Assembly tab as
  §3.4 says (approved deviation). Validation holds everything that bears
  on trust. They come last because plant mitochondria get one chart per
  contig. The Assembly tab's coverage chart points to them.
- **Each chart's statistics are coloured badges** (requested on review).
  The median uses the coverage gate's floors. The other cutoffs are
  provisional and have only the three fixtures behind them.
- **Logging follows task 88_script_logging**, which merged while this
  task was open. The log gives the alignments kept, a line per contig and
  the reason if minimap2 fails.

**What the tracks show**

- Plastid IR copies sit level at about 120-150x. On an assembly made
  before task 81 fixed the region junctions they were lopsided (51x
  against 214x at the ends), so the track does expose a wrong junction.
- `INT-PLANT-01-mt` `contig_5` has 10.4 kb with no counted reads. That
  sequence is a rough second copy (about 84 % identical) of parts of
  `contig_3`, built from about one read. The other reads fit `contig_3`
  better.
- The five narrow 100-360x peaks on the `plant_mt` contigs all match the
  same plant's plastome (90-99 % identity). The caption says so.

**Verification**

- 1,325 unit tests pass, `bin/` at 100 % branch coverage; flake8 clean.
- Plain stub run and all five failure-injection cases pass. The
  diagnostic case now also fails `TARGET_DEPTH`.
- Full integration run on Nextflow 25.04.0; all assertions pass. It was
  repeated after merging task 88, and the assemblies, barcodes,
  annotations, metadata and depth figures were identical.
- Moving the charts came after that run. The three reports were rendered
  again from its results, checked by eye, and pass the assertions.

**Noticed, not changed**

- "Analysis completed" is in the container's time zone (UTC) and
  "Analysis started" in the launcher's, so wall time can read 00:00:00.
  Added to tasks/todo.md.
