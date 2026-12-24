# Task 79 — Coverage gate: estimate `animal_mt` depth from aligned bases

**Phase:** Out-of-phase (polish). Touches C2 (`bin/coverage_gate.py`),
`nextflow.config`, the per-sample report's Validation tab, the
integration fixture bounds and spec §2.1.

**Status:** not started. **Precondition:** none. Should land before task
83_per_position_depth_track.md, which gives this task's acceptance check
a per-sample ground truth to compare against.

## Overview

Before assembling, the pipeline guesses how deep the recruited reads
cover the organelle and uses the guess to decide what to do: below 10×
it gives up (`fail`), below 30× it assembles but warns
(`low_coverage`), above a ceiling it subsamples. The guess is simple:
total recruited bases divided by a nominal genome size (17 kb for an
animal mitogenome).

The weakness is "total recruited bases". A read is recruited if any
part of it aligns to the mitochondrial reference panel, and then all of
it is counted. A 10 kb nuclear read that carries a 200 bp
microsatellite or a short NUMT counts as 10 kb of mitochondrial
sequence. Task 68 masked the worst repeats in the `animal_mt` panel,
which removed most of the problem reads, but the counting rule is still
wrong. On client sample R3-barcode20 the gate reads **76×** (`ok`)
while the real mitochondrial depth, measured by mapping reads back to
the assembly, is about **23×**, which should be `low_coverage`. The
sample is told it is a confident full-depth result when it is not,
which is the failure principle 7 exists to prevent.

The fix is to count only the bases that actually align to the panel:
the merged aligned length of each read (the same "merged interval"
metric BIN_TARGET and the plant sibling split already use, spec §3.7.2),
summed over the reads assigned to the target. Plant targets already map
every recruited read against their panels for the sibling split, so the
number is computed there already
(`target_merged_aligned_bases` in `sample_status.json`) and simply not
used for the decision. `animal_mt` has no sibling panel, so C2 skips the
mapping today and needs to run it against the declared panel alone.

Changing what the number measures changes what the thresholds mean, so
this task is mainly a measurement and re-baselining job with a small
code change at its centre.

## 1. Constraints

- **Principle 7 / rule 18.** The gate must not report a sample as
  full-depth when its target depth is below the warn floor. A changed
  estimate that moves a sample from `ok` to `low_coverage` is the
  intended effect, not a regression.
- **Principle 8.** If mapping fails or the index is missing, C2 must
  still decide, using the current whole-read basis, with a warning and
  `coverage_basis: "total_recruited"` recorded — the same fallback the
  plant sibling split already has (spec §2.1.5).
- **Principle 9 / rule 18.** The basis is per-target config, not a
  hard-coded branch on `animal_mt`:
  `params.coverage_limits.<target>.basis` (pseudocode values:
  `aligned` | `read`). `animal_mt` defaults to `aligned`. The plant
  targets keep their current basis (`read`, target-assigned whole reads)
  unless §3.2 shows switching them is safe; if not switched, record why
  in Outcomes.
- **No threshold tuning on fixtures (spec §5.1).** The floors (10×/30×)
  and ceilings stay where they are. This task changes the measurement,
  not the cut-offs. If the new basis systematically reads lower than
  true depth (§2.2), say so in spec §2.1.6 rather than nudging floors to
  compensate.
- **Auditability (rule 16).** Both figures are always written to
  `sample_status.json`, whichever one decided, so an auditor can see
  what changed and by how much.

## 2. Definitions

### 2.1 The new estimate

```
aligned_target_bases = sum over target-assigned reads of
                       merged aligned length against the declared panel
estimated_cov        = aligned_target_bases / nominal_organelle_size
```

"Target-assigned" is unchanged: on plant targets it is the sibling
split of spec §2.1.5; on `animal_mt` (no sibling) every read with any
alignment to the declared panel is target-assigned.

### 2.2 Known bias of the new estimate

Aligned bases under-count real depth where the sample's genome does not
align to the panel: the AT-rich control region, and genes too divergent
from every panel representative. On an under-referenced taxon a correct
17 kb mitogenome might only align over 12–14 kb. The old basis was
biased up; the new one is biased slightly down, and by less (task 68's
clean samples read 1.2–6.5× above self-mapped depth on the old basis).
A downward bias is the safer direction for a biosecurity gate (rule 18),
but it must be measured (§3.2) and written into spec §2.1.6.

## 3. Scope

### 3.1 C2 (`bin/coverage_gate.py`)

- When the target's basis is `aligned`, map the recruited reads against
  the declared panel even if the target has no sibling panel, reusing
  `map_to_panel` and the existing merged-interval logic. A target with
  siblings already has the mapping; take `target_merged_aligned_bases`
  from the split.
- Decide on `aligned_target_bases` for `aligned`, on
  `target_assigned_bases` (plant) or `total_recruited_bases` for
  `read`, exactly as today.
- `coverage_basis` gains a value for the new basis (e.g.
  `target_aligned`). Keep the existing values unchanged so old
  `metadata.json` files still read correctly.
- Always record `total_recruited_bases`, `target_assigned_bases` (where
  computed) and `target_merged_aligned_bases`, plus the estimate each
  would give, so the report can show the old figure beside the new one.
- Subsampling: `frac = max_cov / estimated_cov` still applies, and
  `seqtk sample` still draws uniformly from the whole pool. Check that
  the post-subsample estimate is recomputed on the same basis.
- CLI gains a `--basis` argument fed from config (no defaults hidden in
  the script).

### 3.2 Measurement (record in Outcomes, before changing fixtures)

Run C2 standalone on the recruited reads of every sample task 68
measured (R2-INSECT barcode05, 06, 08, 13, 14; R3-barcode20) and on the
three integration fixtures. For each, tabulate: old estimate, new
estimate, self-mapped depth on the selected target contig (task 68's
method: alignments ≥ 1 kb or covering most of the read, ≥ 80 % identity,
median per base), old status, new status.

Acceptance (judgement, recorded in Outcomes, not a hard gate):

- R3-barcode20 moves to `low_coverage`.
- Clean samples' new estimate / self-mapped depth ratio sits nearer 1
  than the old ratio, and no clean sample changes status for the worse
  without an explanation.
- The plant fixtures: compare `target_assigned` (current) against
  `target_aligned`. Switch the plant default only if the change is small
  and in the expected direction; otherwise leave plant on `read` and
  record the numbers for spec §9.

### 3.3 Config and wiring

- `nextflow.config`: add `basis` to each `coverage_limits` entry, with a
  comment explaining both values and pointing at spec §2.1.2.
- `modules/local/coverage_gate.nf`: pass `--basis`.
- The `--coverage_limits.<target>.basis` override works from the
  command line like the other keys.

### 3.4 Report

The Validation tab's coverage section already names the basis when it
is `total_recruited`. Extend it: state which basis decided, and where
the whole-read figure differs materially from the decision figure, show
both (e.g. "estimated 23× from aligned bases; 76× counting whole
reads"). Keep the existing chart; its "recruited pool" bar becomes the
decision figure.

## 4. Testing

### 4.1 Unit tests (`scripts/tests/test_coverage_gate.py`)

Mock minimap2 at the tool boundary as the existing tests do (task 27).
Cover, at 100 % branch coverage for C2:

- `aligned` basis on a target with no sibling: mapping runs, decision
  uses aligned bases.
- A read with a short hit and a long unaligned tail contributes only
  its aligned length (the barcode20 case, in miniature).
- `aligned` basis on a target with a sibling reuses the split's
  `target_merged_aligned_bases`, no second mapping.
- `read` basis: unchanged behaviour on both target kinds (regression).
- Fallback when the index is missing or minimap2 fails: warns, decides
  on whole reads, records `total_recruited`.
- All three figures written to `sample_status.json` in every branch.
- Subsample branch: post-subsample estimate on the decision basis.

### 4.2 Stub run

`-stub-run` passes with the new argument wired.

### 4.3 Integration (`tests/integration/`)

- Re-baseline `expected/*/coverage_bounds.json` from a real
  integration run, with a `_comment` naming the basis and the run date.
  Update `coverage_basis` in each to the new value where the default
  changed.
- **Check the `animal_mt` bounds first.** Task 68's Outcomes record
  `INT-ANIMAL-01` at 294.1× "inside the [200, 500] bound", but the same
  commit set `coverage_bounds.json` to [350, 800]. Confirm which is
  current against the latest nightly before re-baselining, and note the
  answer in Outcomes.
- `INT-ANIMAL-01` sits close to its 300× ceiling on the old basis. On
  the new basis it will very likely fall well below it, which means the
  subsample branch stops firing on this fixture. Related to-do item:
  **"the real `seqtk sample | gzip` subsample branch in C2 is exercised
  by no test surface"** — fold it in here: assert
  `coverage.json .subsampled` (and `pre_subsample_cov` when true) for
  every fixture in `assertions.sh`, so the branch taken is pinned, and
  if no fixture subsamples any more, add an integration-profile override
  that forces one fixture over its ceiling.

## 5. Spec updates

- spec §2.1.2: the formula, both bases, and that the basis is per-target
  config.
- spec §2.1.5: note that the sibling split's aligned-bases total is now
  the decision figure where the basis is `aligned`.
- spec §2.1.6: replace "the estimate is optimistic near the floor" with
  the measured bias of the new basis (§2.2, §3.2).
- spec §6a.2 (Validation tab): the basis line and the two-figure display.
- `assets/sample_metadata.schema.json`: the new `coverage_basis` value
  and fields.

## 6. Out of scope

- Changing the 10×/30× floors or the ceilings (spec §9 item 2, needs
  benchmark data).
- Changing RECRUIT's read selection (spec §9 item 1).

## 7. Acceptance criteria

- `animal_mt` decides on aligned bases by default; both figures are in
  `sample_status.json` and `metadata.json`.
- R3-barcode20 reports `low_coverage` (§3.2 table in Outcomes).
- Fallback path tested and documented.
- Fixture bounds re-baselined; every fixture's subsample branch is
  asserted.
- flake8 clean; C2 at 100 % branch coverage; stub run and one real
  integration run pass.
- tasks/todo.md: nothing to remove; the items this task covers were
  removed when the brief was written (2026-12-16).

## Outcomes

_(fill in on completion)_
