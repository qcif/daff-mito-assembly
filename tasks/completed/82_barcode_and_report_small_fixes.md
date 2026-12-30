# Task 82 — Small fixes: barcode checks, size finding, run-report markers

**Phase:** Out-of-phase (polish). Five small, independent fixes
collected from tasks/todo.md. Touches C5 (`bin/validate_barcodes.py`),
`modules/local/extract_barcodes.nf`, `nextflow.config`, C6
(`bin/collate.py`), the run report (`bin/run_report.py`,
`bin/report/run_report.py`), the metadata schema and specs §2, §6a.

**Status:** complete (2026-12-30). **Precondition:** none. Each part can be a
separate commit; land them in one branch.

## Overview

These are loose ends left by earlier tasks. None changes what the
pipeline assembles or which barcodes it ships. They make the output
more honest about what it contains, and the run report easier to act
on.

1. **Barcodes with a broken reading frame pass validation.** A
   protein-coding barcode should be a whole number of codons. Nanopore
   assemblies sometimes keep a one-base insertion or deletion, which
   shifts the reading frame. C5 already steps over these indels when it
   translates (so it can still check for stop codons), which means a
   barcode whose length is not a multiple of 3 can still be marked
   `pass`. On `INT-PLANT-01-pt`, `rbcL` (1,451 nt), `matK` (1,522) and
   `rpoB` (3,205) all do. The sequence is still useful to Taxodactyl,
   but the reader should be told it carries an uncorrected indel.
2. **The barcode identity floor is hard-coded.** `--min-identity 60`
   is written into the EXTRACT_BARCODES script block instead of the
   config, against principle 9.
3. **An over-long target is never flagged.** Task 69 flags a target
   that is shorter than expected (`partial` recovery), but the
   configured maximum length (`expected_target_size.max_bp`) is
   collected and never used. A target well over the expected size may
   be a chimera, an uncollapsed duplicate or a real expansion. Any of
   those is worth a reader's attention.
4. **The run report doesn't show collapsed samples.** When C13 collapses
   a doubled `animal_mt` contig (task 75), the per-sample report says
   so but the batch view does not.
5. **`error` rows in the run report don't point at the logs.** Since
   task 73 the failed task's logs are copied to
   `errors/<PROCESS>/<sample_id>.{out,err,log}`, but an operator
   reading the run report has to know that convention.

## 1. Constraints

- **Status vocabulary unchanged (principle 7).** None of these fixes
  adds a `sample_status` value or changes which samples are `ok`.
- **Barcode coherence (task 30, spec §2 stage 13).** Fix 1 adds a flag.
  It never changes coordinates or the emitted sequence, and never turns
  a `pass` into `fail`.
- **Completeness meaning unchanged (task 69).** `recovery.completeness`
  means "is something missing". An over-long target is a separate
  finding, not a `partial` reason.
- **Config, not code (principle 9).** Fix 2's value moves to config
  with the current value (60) unchanged. Retuning it needs the benchmark
  set (spec §5.1).

## 2. Scope

### 2.1 Frame warning (C5)

- `validation.tsv` gains a column, e.g. `frame_ok` (`true` /
  `false`), true when `length_nt % 3 == 0`, and a `frame_warning` reason
  constant when false. Apply to `pass` and `partial` rows.
- `coords.gff` carries the same flag as an attribute.
- Report Barcodes tab: a `pass` with a frame warning shows an
  info/warning marker and a tooltip ("length is not a whole number of
  codons; the assembly likely carries an uncorrected indel in this
  gene"). The run-report recovery count is unchanged.
- Record in Outcomes how many fixture barcodes carry the flag.

### 2.2 Identity floor to config

- `params.barcode_min_identity` keyed by target (all 60 for now), with a
  comment pointing at the to-do item that discusses whether identity is
  the right gate. Pass it through the module; no other change.
- Add it to the bare-params lint's expectations if that lint lists
  params.

### 2.3 Over-long target finding (C6)

- When `expected_target_size.<target>.max_bp` is set and the target is
  longer, record a finding in `metadata.json` (e.g.
  `recovery.size_findings: ["target_long"]` with the length and the
  bound). `plant_mt` has `max_bp: null`: not tested, recorded as such.
- Report: an info-style line on the Overview and Assembly tab. If the
  sample was also tandem-collapsed, say so in the same line so the two
  read together.
- Run report: a `long` pill beside the status, as the `partial` pill.

### 2.4 Collapsed-sample marker (run report)

- Read `rotation` from `metadata.json`; a sample whose target was
  `collapsed` gets a `collapsed` pill, `unresolved` gets a warning-style
  pill. Tooltip names the copy count and lengths, from the same fields
  the per-sample report uses.

### 2.5 Error rows link to logs (run report)

- For an `error` row, add a link to the run's `errors/` folder and the
  file-name pattern for that sample (`errors/<PROCESS>/<sample_id>.err`).
  RUN_REPORT cannot reliably list which processes failed: the logs are
  written by the launcher, outside any channel (rule 13). So link to the
  folder and name the pattern, rather than inventing per-process links
  that may not exist.
- Relative links only, so they work in a downloaded copy of an Azure
  output folder.

## 3. Testing

### 3.1 Unit tests

- `test_validate_barcodes.py`: lengths divisible and not divisible by 3,
  on `pass` and `partial`; flag in TSV and GFF; emitted sequence and
  coordinates identical to before.
- `test_collate.py`: over-long, within bounds, `max_bp` null, absent
  target.
- `test_run_report.py`: `long`, `collapsed`, `unresolved` pills; `error`
  row link; an older `metadata.json` without the new fields renders.
- C5 and C6 stay at 100 % branch coverage.

### 3.2 Stub run

Passes with the new param.

### 3.3 Integration

- `assertions.sh`: `validation.tsv` has the new column for every
  assembling fixture. Do not assert a specific count of frame warnings:
  it depends on Flye's consensus and would drift (rule 19).
- No fixture bounds change.

## 4. Spec updates

- spec §2 stage 13: the frame flag, and that the identity floor is
  config.
- spec §6a.2 Barcodes tab: the frame marker.
- spec §6a.4: the `long` / `collapsed` pills and the error-row link.
- spec §1 output notes / task 69 wording in spec §0: the size finding
  sits beside completeness and does not change it.
- `assets/sample_metadata.schema.json`.

## 5. Out of scope

- Correcting the indel (polishing; shelved task 17_medaka.md).
- Whether the identity floor should gate on query coverage instead
  (stays in tasks/todo.md for the benchmark set).
- Choosing which tandem copy to keep, or a consensus of copies (task 75
  follow-up (b), stays in tasks/todo.md).

## 6. Acceptance criteria

- All five fixes in, with tests, spec and schema updates.
- flake8 clean; stub and one integration run pass.
- tasks/todo.md: remove the sentence saying `--min-identity` is
  hard-coded in `modules/local/extract_barcodes.nf`, inside the barcode
  identity-floor item. The other items this task covers were removed
  when the brief was written (2026-12-16).

## Outcomes

All five fixes are in. No change to any status, coordinate or barcode
sequence.

### Decisions

- **Frame flag:** two columns, `frame_ok` and `frame_warning`
  (`length_not_multiple_of_3`), at the end of `validation.tsv`. The warning
  has its own column because `reason` is already used on `partial` rows. In
  `coords.gff`, `frame_ok` is on `pass` rows and on the derived row of a
  `partial`; a `partial`'s source row stays verbatim. The report badge is
  info style and shows on `partial` rows too.
- **Size finding:** `recovery.size_findings` plus `recovery.max_size_tested`
  (`false` for `plant_mt`). The length and bound were already in `recovery`.
  `recovery` is null for `no_barcode`, so an over-long target there gets no
  finding. The Outcome line still reads "Clean recovery" for a complete but
  over-long target, because completeness is unchanged.
- **Run manifest:** each sample row now carries `rotation` verbatim, as it
  does `recovery`, to supply the tandem pills.
- **Bare-params lint:** no change needed. The new param is read in a `def`,
  which the lint does not check.

### Follow-up requests after review

- Badges with a tooltip (`frame`, `partial` and the gene cross-check badges)
  now use the Bootstrap tooltip, set in the shared `render_badge` macro.
- The Barcodes tab shows the genetic code as a badge with the NCBI table
  number, and the full name in its tooltip. The Validation tab still shows
  the name.

### Fixture barcodes carrying the frame flag

16 of 18 recovered barcodes:

| Fixture | Flagged | Not flagged |
|---|---|---|
| `INT-ANIMAL-01` | 6 of 6 | - |
| `INT-PLANT-01-pt` | 6 of 6 | - |
| `INT-PLANT-01-mt` | 4 of 6 | `cob`, one `nad1` copy |

All 16 have frameshifts in their miniprot alignment, so the flags are real.
The test misses indels that cancel out: `cob` has six frameshifts but a
length divisible by 3. Follow-up added to tasks/todo.md.

### Testing

- 1,143 unit tests pass at 100 % branch coverage; flake8 clean.
- Stub run passes, and so does the run with an injected `FILTLONG` failure,
  whose `error` row shows the log link.
- Integration: 84 tasks, none failed. 162 assertions pass. The four schema
  assertions could not run on the host (no `jsonschema`); the same files
  validate in the `daff-wf5-scripts:test` container.
- No fixture is over-long or tandem-collapsed, so the `long`, `collapsed`
  and `unresolved` pills are covered by unit tests only.
