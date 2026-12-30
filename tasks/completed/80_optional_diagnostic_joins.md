# Task 80 — A failed graph or map render must not fail the sample

**Phase:** Out-of-phase (robustness). Touches `main.nf` (COLLATE
wiring), `bin/collate.py` (C6), the per-sample report, the metadata
schema, a new stub failure-injection test and spec §2.1.4.

**Status:** complete (2026-12-30). **Precondition:** none. Lands before task
83_per_position_depth_track.md, whose new depth track is a diagnostic
and should use the join pattern this task sets up.

## Overview

Every sample that assembles produces two pictures for the report: the
assembly graph (BandageNG, then the node-labelling step) and the
annotated organelle map. Neither is a deliverable. The deliverables
are the assembly FASTA, the annotation GFF, the barcodes and the
metadata, and none of them depend on the pictures.

But in `main.nf` both pictures are joined into COLLATE the same way the
deliverables are: an ordinary `join`, which drops a sample if one side
is missing. Every process runs with `errorStrategy 'ignore'`, so if
BandageNG crashes on an awkward graph, or the map renderer hits a GFF
shape it doesn't expect, that task emits nothing, the join drops the
sample, and the run report shows it as `error`. A good assembly with
good barcodes is reported as a pipeline crash, and the barcodes never
reach the output folder.

The map renderer became more complex in task 66 (plastid segment ring,
exon blocks, isoform panels), so the chance of an edge case is higher
than it was. The NanoPlot reports already solve this problem: they
join with `remainder: true`, and a missing report is recorded in
`metadata.json` as `read_qc.unavailable_reason` and stated in the
report. This task applies the same pattern to the two diagnostics.

Source: former tasks/todo.md item, "From task 61 — Wider optional joins into
COLLATE".

## 1. Constraints

- **Principle 8.** A diagnostic failure degrades the bundle to "full
  bundle, one diagnostic missing". It never changes `sample_status`.
- **Principle 7 / rule 18.** The absence is stated, not silent: in
  `metadata.json`, on the report tab where the picture would have been,
  and on the run report. "Missing because the stage failed" must read
  differently from "not applicable" (e.g. a minimal bundle, which never
  had a graph).
- **Essential stays essential.** Only stages whose output nothing else
  consumes are made optional. Everything on the path to the
  deliverables (`ROTATE_TARGET`, `BLAST_VALIDATE`, `MINIPROT_CDS`,
  `EXTRACT_BARCODES`, `ANNOTATION_SCORING`, `BIN_TARGET`'s metadata)
  stays an essential join. A crash there is a real `error`.
- **No right-only leaks.** A `remainder: true` join also emits items
  that exist only on the right-hand side. If an essential join earlier
  in the chain dropped a sample, its diagnostic output would arrive
  alone and must be filtered out, as the NanoPlot joins do.

## 2. Scope

### 2.1 Which joins become optional

| Output | Producing chain | Consumers |
|---|---|---|
| `graph.svg` | `ALLOCATE_GRAPH_SENTINELS` → `BANDAGE_NG` → `ANNOTATE_GRAPH_SVG` | COLLATE only |
| `organelle_map.svg` | `ORGANELLE_MAP` | COLLATE only |

Confirm during implementation that nothing else reads either output. If
something does, stop and record it in Outcomes before going further.

### 2.2 Wiring (`main.nf`)

- Move the two diagnostic joins to the end of the `ch_ok_inputs` chain,
  after every essential join, each with `remainder: true` followed by a
  filter on the left-hand slot (the existing NanoPlot pattern). Putting
  them last means the filter only removes samples that were already
  dropped by an essential join.
- Map a missing diagnostic to `[]` as the NanoPlot slots do; the COLLATE
  module's `optArg` already omits empty arguments.
- Keep the `BIN_TARGET.out.isoforms` remainder join as it is.

### 2.3 C6 (`bin/collate.py`) and metadata

- Add a `diagnostics` section to `metadata.json` (pseudocode):

  ```
  diagnostics:
    graph_svg:        {present: bool, unavailable_reason: str | null}
    organelle_map_svg:{present: bool, unavailable_reason: str | null}
  ```

  `unavailable_reason` is null when present; when a full-bundle sample
  lacks it, a fixed sentence naming the stage and pointing at
  `errors/<PROCESS>/<sample_id>.err`; on a minimal bundle the section
  records `not_applicable` instead of a reason.
- Mirror the existing `read_qc.unavailable_reason` wording and constant
  style.
- Update `assets/sample_metadata.schema.json`.

### 2.4 Reports

- Per-sample report: where the graph or map would render, show an
  `info`-style notice with the reason. Not a warning badge on the sample
  status: the result itself is unaffected.
- Run report: a sample with any missing diagnostic shows a small marker
  in its row (as the `partial` pill does), so an operator skimming the
  batch knows to look.

## 3. Testing

### 3.1 Unit tests

`scripts/tests/test_collate.py`, `test_report.py`, `test_run_report.py`:

- Full bundle with both diagnostics: section says present, no notice.
- Full bundle missing the graph, the map, and both: reasons recorded,
  status unchanged, deliverables still copied.
- Minimal bundle: `not_applicable`, no notice.
- Report renders the notice; run-report row shows the marker.
- An older `metadata.json` without the `diagnostics` key renders without
  error.

C6 stays at 100 % branch coverage.

### 3.2 Stub failure injection

Add `tests/stub/inject_diagnostic_failure.config` following
`inject_nanoplot_failure.config`: fail `BANDAGE_NG` for one stub sample
and `ORGANELLE_MAP` for another. Add a CI step beside the existing
injection steps in `.github/workflows/tests.yml` that asserts:

- Both samples reach COLLATE with their original `sample_status` (not
  `error`).
- Their bundles contain `barcodes.fasta` and the other deliverables.
- `metadata.json` records the right diagnostic as unavailable.
- `errors/BANDAGE_NG/<sample>.err` and
  `errors/ORGANELLE_MAP/<sample>.err` exist.
- No other sample is affected and no sample appears twice.

### 3.3 Integration

No fixture change. The normal integration run must still show both
diagnostics present for every assembling fixture. Add an assertion that
`diagnostics.*.present` is true for those fixtures, so a quiet
regression in either renderer shows up as a test failure rather than a
missing picture nobody notices.

## 4. Spec updates

- spec §2.1.4: the list of remainder joins ("Only the NanoPlot reports
  and the plant_pt isoforms are remainder joins") gains the graph and
  map, with the rule: a join is remainder only if nothing downstream
  consumes it.
- spec §6a.2 (Assembly tab) and §6a.4 (run report): the notice and the
  marker.
- spec §1 output layout comment: diagnostics may be absent on a full
  bundle, with the reason in `metadata.json`.

## 5. Out of scope

- Fixing whatever makes a renderer fail. This task only contains the
  damage.
- BandageNG layout determinism (separate to-do item).

## 6. Acceptance criteria

- A failed `BANDAGE_NG`, `ANNOTATE_GRAPH_SVG` or `ORGANELLE_MAP` leaves
  the sample's status and deliverables unchanged, with the absence
  recorded and shown.
- Stub injection step passes in CI; integration assertion added.
- flake8 clean, C6 at 100 % branch coverage, stub run passes.
- tasks/todo.md: nothing to remove; the items this task covers were
  removed when the brief was written (2026-12-16).

## Outcomes

Completed 2026-12-30. Neither picture is read by anything but `COLLATE`,
so both joins were made optional as planned.

**Choices the brief left open**

- **Renderers now fail normally** (approved by the user, 2026-12-30).
  `organelle_map.py` and `annotate_graph_svg.py annotate` caught their
  own errors and exited 0, so their logs never reached `errors/`. The
  graph script also passed on BandageNG's unlabelled SVG, which was
  recorded as present. Both now exit non-zero with a traceback, which is
  safe because the joins are optional.
- **Two reasons, not one.** A missing file is recorded as "stage failed"
  with the log path. An empty file means there was nothing to draw and
  is recorded as "ran but drew nothing", with no log path.
- **The graph reason names all three stages** in its chain. `COLLATE`
  only sees that the SVG is absent, not which stage failed.
- **`not_applicable`** is stored as the value of `unavailable_reason`.
- **A minimal bundle that has a graph** (`no_assembly`) records it as
  present. If the graph stage fails on a `no_assembly` sample the record
  is `not_applicable`, as §2.3 specifies, even though a graph was
  attempted. The Assembly tab is not shown for that status.
- **The notice is mirrored to the Overview warnings** as `info`, since
  spec §6a.1 requires every caveat on another tab to appear there.
- **`run_manifest.json`** samples gained `diagnostics_unavailable`, which
  feeds the run-report marker.

**Isoforms join.** The join is unchanged, but its comment was wrong: a
plant_pt sample dropped by an essential join could leak its isoforms
right-only. The filters after the two new joins now remove these.
The isoforms come from `ROTATE_TARGET` since task 81; the order is the same.

**Failure injection.** `beforeScript` fails before Nextflow creates
`.command.err`, so no log is copied to `errors/`. The new config uses an
`ext.stub_failure` hook in the two stubs instead. The `COLLATE` stub now
creates the three deliverables when a target was assembled.

**End-of-run warning.** It said every affected sample has status `error`
or `invalid_input`, which is wrong for a failed picture or NanoPlot
report. The wording now covers both.

**Verification**

- Unit tests pass, `bin/` at 100 % branch coverage; flake8 clean.
- Plain stub run and all four `check_injection.py` cases pass on
  Nextflow 25.04.0, the CI version.
- Local check, not in CI: with `EXTRACT_BARCODES` failing for STUB-02
  while its graph and map succeed, STUB-02 is `error` and never reaches
  `COLLATE`.
- Local check, not in CI: malformed bin metadata through the real
  `ORGANELLE_MAP` process leaves its traceback in
  `errors/ORGANELLE_MAP/<sample_id>.err`.
- The new integration assertion was exercised on saved integration
  bundles with one picture removed. **The full integration run was not
  done.**

**Noticed, not changed**

- Nextflow 26.04 rejects the repo's config (`Unexpected input: 'if'`, the
  `WF5_AZURE_POOL` block). Use `NXF_VER=25.04.0` locally.
