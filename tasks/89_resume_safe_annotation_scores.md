# Task 89 — Stop a resumed run from changing the annotation

**Phase:** Out-of-phase (bug fix). Touches `ANNOTATE`,
`JOIN_ANNOTATION_SCORES`, `COLLATE` (stage 15) and the stub test. No new
stage, tool or container.

**Status:** not started. **Precondition:** none. Independent of tasks
83–87. Best done before anyone relies on `-resume` for a real batch.

## Overview

When a run is interrupted, Nextflow's `-resume` option continues it by
reusing the results of the steps that already finished. This only works if
a finished step's files are never changed afterwards.

One step breaks that rule. `ANNOTATE` writes the gene annotation, and a
later step, `JOIN_ANNOTATION_SCORES`, adds a similarity score to each gene.
Nextflow does not copy input files between steps on a local machine: it
places a link to the original. The scoring step's output has the same file
name as its input, so writing the output follows the link and overwrites
`ANNOTATE`'s own result.

In a normal run the published annotation is still correct. In a resumed run,
the scoring step receives a file that has already been scored and scores it
again. Each protein-coding gene in `organelle_annotation.gff` then lists its
scores twice, and three times after another resume. A GFF3 attribute should
appear once per feature, so other tools may reject or misread the file.

This task makes every step leave its inputs alone, and adds a quick
automatic check that a resumed run repeats no work.

## 1. Evidence

Found during task 88_script_logging.md, whose integration run was resumed.

- `organelle_annotation.gff` for INT-ANIMAL-01 and INT-PLANT-01-pt had
  `pident`, `qcovhsp` and `bitscore` twice on each scored `mRNA` row.
  Example ending: `...;pident=97.368;qcovhsp=45.0;bitscore=453.0;`
  `pident=97.368;qcovhsp=45.0;bitscore=453.0`.
- With the repeats removed, both files matched an uninterrupted run
  exactly. `metadata.json` and `barcodes.fasta` were unaffected.
- A stub run that is resumed twice with no changes shows the same fault.
  Each time, `TRANSLATE_ANNOTATION_CDS`, `SCORE_ANNOTATION_BLASTP`,
  `JOIN_ANNOTATION_SCORES`, `ORGANELLE_MAP`, `COLLATE` and `RUN_REPORT` run
  again, for both samples. Everything else is reused.

On Azure Batch inputs are downloaded to the node rather than linked, so the
overwrite is probably limited to local runs. This has not been tested.

## 2. Scope

### 2.1 Give `ANNOTATE`'s outputs their own names

Name them as what they are, the unscored intermediate:

| Process | Output today | Output after |
|---|---|---|
| `ANNOTATE` | `<sample_id>.gff` | `<sample_id>.unscored.gff` |
| `ANNOTATE` | `annotation_summary.json` | `annotation_summary.unscored.json` |
| `JOIN_ANNOTATION_SCORES` | `<sample_id>.gff`, `annotation_summary.json` | unchanged |

Rename at `ANNOTATE` rather than staging the inputs under other names in
`JOIN_ANNOTATION_SCORES`. Both processes publish to
`<outdir>/<sample_id>/annotation/` under the same names when
`params.publish_intermediates` is set. Today that is hidden because the
overwrite makes the two files identical. If only the staging changed, the
scored and unscored files would compete for one published path, and either
could win.

Update the stub blocks to match. Everything downstream takes
`JOIN_ANNOTATION_SCORES`' output, whose names stay the same, so
`ORGANELLE_MAP`, `COLLATE`, the report and the integration assertions need
no change.

### 2.2 `COLLATE` and `barcodes.fasta`

`COLLATE` stages `barcodes.fasta` from `EXTRACT_BARCODES` and writes an
output of the same name. It writes back the same bytes, so the content is
right, but the write goes through the link: it changes the file's
modification time and would be destructive if interrupted. Stage the input
under another name (for example in a subfolder, with `stageAs`), so that
the published `barcodes.fasta` is a real file made by `COLLATE`.

Check that the minimal bundle still works: on that path the input is an
empty list, and no `barcodes.fasta` may be created.

### 2.3 Refuse to overwrite an input

`bin/annotation_scores.py` should fail with a clear error if an output path
is the same file as one of its inputs, comparing resolved paths so that a
link counts. This turns a repeat of the mistake into a visible failure
rather than a quietly wrong file (principle 18). Pseudocode:

```
for each output in (out_gff, out_summary):
    if output exists and is the same file as any input:
        stop with an error naming both
```

Do this check before writing anything. Do not make the script detect and
replace existing scores: that would hide the cause.

### 2.4 Check the other modules

On a reading of all modules' declared inputs and outputs, the two above are
the only name clashes. Confirm this when executing, including files that a
script writes without declaring them. Processes that pass an input straight
through as an output (`ALLOCATE_GRAPH_SENTINELS`, `BANDAGE_NG`, `MEDAKA`,
`BLAST_VALIDATE`, `ROTATE_TARGET`) are fine as long as they never write to
it.

### 2.5 Related: MITOS2 file listing in `ANNOTATE`

From tasks/todo.md, "From task 88", in the same module. After MITOS2 runs,
`ANNOTATE` lists the `result.gff` files it produced in `mitos.log`, using
`find -printf`. The MITOS2 image has BusyBox `find`, which lacks that
option, so the list is never written and a page of usage text goes to the
task's stderr. Use a form BusyBox supports and confirm the output in the
pinned container.

### 2.6 Out of scope

- Reusing cached results after an edit to `bin/`, and resuming on Azure
  from a clean checkout. Both are separate items in tasks/todo.md.
- Repairing files from past resumed runs. A repeated score is easy to spot
  (`pident=` twice on one row), and rerunning without `-resume` corrects it.
- Avoiding the rerun of steps that are given the workflow start time
  (§3.2).

## 3. Testing

### 3.1 Unit tests

In `scripts/tests/test_annotation_scores.py`, keeping `bin/` at 100% branch
coverage:

- the output GFF is a link to the input GFF: the script fails, names the
  file, and leaves the input unchanged;
- the same for the summary JSON;
- existing outputs that are unrelated files are overwritten as before.

### 3.2 Stub run

Extend the CI job `nextflow-test`, which is the cheapest place this fault
shows (constitution rule 15, no new framework):

- Run the stub pipeline, then run it again with `-resume` and no changes.
- Assert that no task ran again, apart from a named allow-list.
- The list should hold at most `RUN_REPORT`, whose script contains the
  workflow start time and so always differs. Real `COLLATE` runs contain it
  too, but the stub does not.
- Confirm that the check fails before the fix and passes after it.

It must run straight after the main stub run, before the failure
injections add other runs to the history. A stub run takes about 40
seconds.

### 3.3 Integration

No new fixtures. In `tests/integration/assertions.sh`, for each sample that
assembles, assert that no row of `organelle_annotation.gff` has the same
attribute name twice. This is a format rule, not a count of biology.

For acceptance, run the integration profile, resume it, and compare
`organelle_annotation.gff` from the two. They must be identical. Use a clean
run first, as in task 88_script_logging.md.

## 4. Spec updates

- spec/01-pipeline-flow.md §1a (engineering constraints): a process must
  never write to a staged input, and an output must not share a name with
  one, because inputs are links and a write reaches the earlier task's
  cached result.
- spec/02-stages.md, stage 13a rows and the C8 and C11 entries: the
  unscored file names, and that C11 refuses to overwrite its input.

## 5. Acceptance criteria

- Resuming a finished stub run repeats only the allow-listed tasks, checked
  in CI.
- A resumed integration run gives the same `organelle_annotation.gff` as
  the uninterrupted one.
- `ANNOTATE`'s files in the work directory are unchanged after
  `JOIN_ANNOTATION_SCORES` has run.
- With `publish_intermediates` on, `annotation/` holds both the unscored
  and the scored files.
- `mitos.log` lists the `result.gff` files and `ANNOTATE`'s stderr has no
  `find` usage text.
- flake8 clean; unit, stub and integration checks pass.
- The two "From task 88" items are deleted from tasks/todo.md.

## Outcomes

_(fill in on completion)_
