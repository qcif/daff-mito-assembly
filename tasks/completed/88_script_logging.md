# Task 88 — Useful, consistent logs from the Python scripts

**Phase:** Out-of-phase (robustness). Adds `bin/src/logs.py`; touches the
15 `bin/*.py` scripts run by the workflow, their shared parsers, the
modules that call them, `conf/base.config`, the stub and integration
checks, and spec §2.1.4 and §2.2.

**Status:** not started. **Precondition:** none.

## Overview

When a sample gives an odd result, the first question is "what did each
step see, and what did it decide?". Nextflow saves whatever each program
prints, so the answer should be in the task logs. For our own Python
scripts it mostly isn't:

- **They say very little.** Only `recruit_filter.py` prints a routine
  summary. If a script is killed for using too much memory, its log is
  usually empty and does not show how far it got.
- **Some problems are never mentioned.** A malformed line in an
  annotation file can remove an exon, or a whole gene, from what the
  later steps see, with no message.
- **Warnings are lost when the task succeeds.** Only failed tasks have
  their logs copied to `<outdir>/errors/`. A warning from a successful
  task stays in the Nextflow work directory, which on Azure is deleted
  after 14 days.
- **Messages have no common format.** There are several prefix styles,
  no timestamps, and most messages don't name the sample.

This task gives every script one logging format and a minimum set of
messages, makes the silent cases visible, and publishes the logs with the
results. It does not change any scientific result.

## 1. Constraints

- **Rule 18 (auditability).** Every skipped record and every fallback is
  logged. Nothing is dropped silently.
- **Principle 8 (isolation).** Logging must not change whether a task
  passes or fails. Conditions that are tolerated today stay tolerated;
  conditions that crash today still exit non-zero.
- **spec §2.1.4.** `annotate_graph_svg.py` and `organelle_map.py` must not
  catch their own errors. An uncaught exception is logged and still fails
  the task.
- **Rules 12 and 19.** Python standard library only (`logging`). No image
  rebuild.
- **Rule 17.** Logs leave the task as declared Nextflow outputs, so they
  work the same locally and on Azure Batch.
- **JSON outputs stay the record of decisions.** The log explains a run
  to a person; no stage may parse it.

## 2. Scope

### 2.1 Shared module: `bin/src/logs.py`

Add `bin/src/__init__.py` and `bin/src/logs.py`, imported as
`from src import logs`. This follows the existing `bin/report/` package.
Existing shared modules (`intervals.py`, `annotation_gff.py`,
`contig_bucket.py`) stay where they are.

One line per message, in UTC:

```
2026-12-30T10:15:02Z WARNING bin_target [INT-ANIMAL-01] sibling panel ...
```

Run-level scripts, which have no sample, show `[-]`.

Pseudocode for the interface:

```
add_arguments(parser)      # --log-file, plus --sample-id if not defined
configure(script, sample_id, log_file)
    # stderr always; also the file when log_file is given
    # uncaught exceptions: log at ERROR with traceback, still exit non-zero
SkippedRecords(source, limit)
    # .add(line_no, reason): WARNING for the first `limit`
    # .finish(): one WARNING giving the total, if any were skipped
```

Requirements:

- Only an entry script's `main()` calls `configure()`. Shared modules
  only get a logger, so importing them has no side effects.
- Logs go to stderr, never stdout: `recruit_filter.py --out -` writes
  data to stdout.
- `configure()` can be called repeatedly in one process without
  duplicating lines, and uses the current `sys.stderr`, so pytest's
  `capsys` works.
- `--log-file` is optional. Without it a script writes no log file.
- Log-line format, timestamp format and skip limit are constants.

### 2.2 Minimum messages per script

| Level | What |
|---|---|
| INFO | Start: key inputs and the thresholds in force. Before each slow step (external tool, whole-file read). Main counts and decisions, with the reason. Finish. |
| WARNING | Anything skipped, treated as absent, or replaced by a fallback. Name the file, the line where there is one, and the consequence. |
| ERROR | The task is failing, or a deliverable could not be produced. Include the traceback for an exception. |

Do not log per read or per alignment. Do not log submitter free text
(`sample_info`, `storage_location`).

Apply this to all 15 scripts, replacing their `print(..., file=stderr)`
calls. The decisions to log are:

| Script | Decisions and counts |
|---|---|
| `parse_samplesheet.py` | rows accepted; each warning and error |
| `intake_reads.py` | records per file; verdict and reason; duplicates |
| `recruit_filter.py` | reads aligned and recruited; thresholds |
| `coverage_gate.py` | estimate on each basis; basis used; gate status; subsampling |
| `bin_target.py` | contigs per classification; selected contigs; plastid branch and any withheld substitution |
| `rotate_target.py` | status per contig; anchor used; plastome frame |
| `select_genetic_code.py` | score per table; winner |
| `validate_barcodes.py` | status and reason per locus; totals |
| `annotate_summary.py` | CDS and non-CDS counts; annotator exit code; rescued genes |
| `translate_annotation_cds.py` | proteins written; why none, on an early return |
| `annotation_scores.py` | features scored and unscored |
| `annotate_graph_svg.py` | segments coloured; unmatched sentinels |
| `organelle_map.py` | features drawn; why the map is empty, if it is |
| `collate.py` | sample status and reason; bundle kind; absent inputs |
| `run_report.py` | samples per status; samples with no bundle |

`render_report.py` and the command line of `plastid_canonicalise.py` are
developer tools. Leave them alone.

### 2.3 Make the silent cases visible

| Where | Today | Required |
|---|---|---|
| `annotation_gff.py`, `parse_annotation_gff` | Malformed mRNA and CDS rows are dropped | WARNING with file and line, saying that a gene or exon was lost |
| `organelle_map.py`, JSON loaders and non-CDS rows | Corrupt JSON is treated as empty; bad rows are dropped | WARNING naming the file and what the map will lack |
| `contig_bucket.py`, `load_bin_metadata` | Corrupt JSON is treated as empty | WARNING |
| `rotate_target.py`, `parse_hits` | Hits with non-numeric fields are dropped | WARNING |
| `annotate_graph_svg.py`, graph-path and sentinel parsing | Unparseable entries are dropped | WARNING |
| `coverage_gate.py`, `map_to_panel` | minimap2's stderr is discarded | Capture it; on failure include its last lines in the WARNING |
| `intake_reads.py` | An invalid file is recorded only in `intake.json` | Also WARNING, with file, record and reason |

Notes:

- An input that is absent or empty by design is INFO, not WARNING.
  Otherwise minimal bundles fill with false alarms.
- `organelle_map.py` parses the same GFF twice. Report each bad line
  once.
- A failed report render in `collate.py` or `run_report.py` becomes ERROR
  instead of `WARNING`. The fallback page and exit code stay the same.
- Search `bin/` for any other `except ...: continue` or `return {}` and
  treat it the same way. List what was found in Outcomes.

### 2.4 Publish logs from successful tasks

- Each module that runs one of the 15 scripts passes
  `--log-file logs/<PROCESS>.log`, using the process name because
  `annotate_graph_svg.py` serves two processes. It also passes
  `--sample-id`, except for the two run-level processes.
- Declare the log as a separate output (`emit: log`), so existing tuples
  and joins are untouched. Stub blocks create it too.
- Publish it regardless of `params.publish_intermediates`, to:
  - `<outdir>/<sample_id>/logs/<PROCESS>.log`
  - `<outdir>/logs/<PROCESS>.log` for `VALIDATE_SAMPLESHEET` and
    `RUN_REPORT`
- A module's existing `publishDir` must not publish a second copy.
- Nextflow does not publish outputs of a failed task. That case is
  already covered: the same lines are in stderr, which is copied to
  `errors/`.
- `VALIDATE_SAMPLESHEET` and `RUN_REPORT` override that closure with
  `'terminate'`, so their failure logs are not copied. Extend the closure
  in `conf/base.config` to cover them, still returning `'terminate'`, and
  word the console message to match. This closes the tasks/todo.md item
  under "From task 73"; delete it.

### 2.5 Reserve the run-level folder names

`<outdir>/logs/` and `<outdir>/errors/` sit beside the sample folders, so
a sample with either name would share a folder with run-level logs.
`parse_samplesheet.py` rejects `logs` and `errors` as a `sample_id`,
ignoring case, with an error that names the row and says the name is
reserved. Keep the reserved names in one constant.

### 2.6 Out of scope

- Changing what happens to malformed input. This task reports it. If a
  dropped exon should instead fail the sample, that is a separate
  decision.
- Logs from third-party tools and from shell-only modules.
- Showing warnings, or a count of them, in the reports.
- Adding the new `logs/` folders to the Cloudgene error bundle
  (`deploy/cloudgene/collect_errors.sh`).
- `scripts/refdata/`.

## 3. Testing

### 3.1 Unit tests (pytest)

New `scripts/tests/test_logs.py`, with 100% branch coverage of
`bin/src/logs.py`:

- line format, with and without a sample;
- stderr only, and stderr plus file;
- nothing on stdout;
- repeated `configure()` gives no duplicate lines;
- an uncaught exception is logged with its traceback and the process
  exits non-zero (run as a subprocess);
- skipped records: none, below the limit, above the limit.

Existing script tests:

- One test per case in §2.3: the warning appears and the returned data is
  the same as before.
- `parse_samplesheet.py` rejects each reserved `sample_id` in any case,
  and accepts names that only contain one (e.g. `logs-01`).
- One parametrised test over the 15 scripts, using each script's smallest
  valid input: a start and a finish line exist, and every log line matches
  the format.
- Existing assertions on stderr text need updating only where the wording
  changes. A test asserting that no `WARNING` appears must still pass.

All of `bin/` stays at 100% branch coverage, as CI requires.

### 3.2 Stub run

- Each stub sample has the expected `logs/*.log` files, and
  `<outdir>/logs/` has both run-level logs, with
  `publish_intermediates` off.
- The existing failure injections still pass.
- Add a case where `VALIDATE_SAMPLESHEET` fails: the run aborts and
  `errors/VALIDATE_SAMPLESHEET/` holds its logs. The task has no tag, so
  choose a sensible file name instead of `null.err`.

### 3.3 Integration

No new fixtures. In `tests/integration/assertions.sh`, for each sample
that assembles, check that the expected logs exist, are not empty and
contain no `ERROR`. Don't assert on message wording or counts (rule 19).

Compare `metadata.json`, `barcodes.fasta` and `organelle_annotation.gff`
from integration runs before and after the change. They must match, apart
from timestamps, the pipeline commit and similar run details.

tasks/todo.md notes that `-resume` may reuse results after an edit to
`bin/`. Use a clean run for these checks.

## 4. Spec updates

- spec §2.2: the logging convention (format, levels, minimum messages)
  and `bin/src/logs.py` as the shared module.
- spec §2.1.4: where logs of successful and failed tasks go, including
  the two run-level processes.
- spec §2.2, C1 entry: the reserved `sample_id` values.
- `bin/README.md`: `src/` and how a new script sets up logging.
- `README.md`: `logs/` and `errors/`, wherever outputs are described, and the
  reserved `sample_id` values, wherever the samplesheet is described.

## 5. Suggested order

1. `bin/src/logs.py` and its tests.
2. The silent cases (§2.3), with the scripts they affect.
3. The remaining scripts.
4. Module outputs, publishing and `conf/base.config`.
5. Stub and integration checks, then spec.

## 6. Acceptance criteria

- All 15 scripts log through `bin/src/logs.py`, with no direct
  `print` to stderr left in them or their shared modules.
- Every case in §2.3 produces a warning, shown by a unit test.
- Logs of successful tasks are in `<outdir>` after a default run.
- A failed `VALIDATE_SAMPLESHEET` or `RUN_REPORT` leaves its logs in
  `errors/`.
- `logs` and `errors` are rejected as a `sample_id`.
- Scientific outputs are unchanged on the integration fixtures.
- flake8 clean; unit, stub and integration checks pass.

## Outcomes

All 15 scripts log through `bin/src/logs.py`; every case in §2.3 gives a
warning and has a unit test. No deviations from the brief's scope.

**Other silent cases found in `bin/`** (§2.3, last note), now reported too:

| Where | What was dropped or replaced |
|---|---|
| `plastid_canonicalise.py` | unreadable edge depth became 0; bad `L` rows |
| `collate.py` | bad rows in `assembly_info.txt`, the BLAST table and NanoStats |
| `annotate_graph_svg.py` | bad sentinel CSV rows; `S` rows with no name |
| `annotate_summary.py`, `validate_barcodes.py` | CDS rows with no parent; mRNAs with no CDS |
| `annotate_summary.py` | MITOS2 exon rows with no parent |
| `run_report.py` | bundles with no `sample_id`; unknown statuses |

Left alone, because they only affect how a value is displayed:
`report/results.py` `_cast` and the genetic-code and wall-time fallbacks in
the report. Samplesheet rows with no `sample_id` are also still ignored by
`run_report.py`, since `VALIDATE_SAMPLESHEET` has already rejected them.

**Details worth knowing**

- A schema-validation warning names the field and the rule but not the
  value, because `metadata.json` holds submitter free text.
- `run_annotate()` in `annotate_graph_svg.py` lost its unused `sample_id`
  parameter.
- A failure injected with `beforeScript` leaves no `.command.err`, so the
  new `VALIDATE_SAMPLESHEET` case uses the `ext.stub_failure` hook.
- Tests that called a function and read stderr for `WARNING` only passed if
  an earlier test had set up logging. They now use `assertLogs`.

**Verification**

- Unit tests pass with `bin/` at 100% branch coverage; flake8 clean.
- Stub runs on Nextflow 25.04.0: script logs in place with
  `publish_intermediates` on and off; all existing failure injections pass;
  a failed `VALIDATE_SAMPLESHEET` aborts the run and leaves its logs in
  `errors/`. A failed `RUN_REPORT` does the same (local check, not in CI).
- Integration: all assertions pass on the new code. On the old code only
  the 29 new log checks fail.
- `metadata.json`, `barcodes.fasta` and `organelle_annotation.gff` are
  identical before and after for every sample that has them. As a stricter
  check, every script task of the baseline run was repeated on its own
  inputs with the new code: all outputs match except a timestamp in
  `report.html`.
- The integration run was **not one uninterrupted run**. It was stopped
  during the last Flye assembly (INT-PLANT-01-mt) and continued with
  `-resume`, with no code change in between. The other samples' files were
  compared before the last resume, because resuming then repeated
  attributes in two GFFs through an older bug, now in tasks/todo.md.

**Follow-ups** are in tasks/todo.md under "From task 88".
