# Task 84 — Tidy tasks/todo.md

**Phase:** Housekeeping. Edits tasks/todo.md only, plus a short
experiment for one item (§2.4). No workflow code changes.

**Status:** not started. **Precondition:** none. Can run at any time,
independent of tasks 79–83.

## Overview

tasks/todo.md has grown by accretion: each task appended what it found,
and later tasks added dated notes under earlier items instead of
rewriting them. Several items now argue from numbers that later work
replaced, point at tasks that have since been archived, or describe
problems that are already solved. Someone picking an item up has to
read its whole history to find out whether it is still true.

This task rewrites the list so each item states its current position
in a few lines, removes what is resolved, and gives the file a layout
that separates "ready to schedule" from "blocked on data" from "open
design question". It does not decide any of the open questions. Where
an item's status is unclear, check the code or the task's Outcomes
rather than guessing, and record the check.

Items covered by tasks 79–83 were already removed from the file when
those briefs were written.

## 1. Constraints

- **Don't lose information.** History that still matters moves into a
  one-line "Context:" pointer to the completed task that holds it (by
  plain file name, no markdown link). Only delete detail that a
  completed task's Outcomes already records.
- **No decisions by tidying.** If rewriting an item would change what it
  asks for, leave the question open and say what changed.
- **File references** follow the project convention: plain paths
  relative to the project root, no markdown links to local files, no
  line anchors.

## 2. Known stale or resolved items

Check each against the code and task Outcomes, then act as listed.

### 2.1 Barcode identity floor (Barcode extraction section)

The item still argues from "1/6" then "2/6 loci clear the 60 % floor".
Task 48's Outcomes record all 6 `animal_mt` loci on `INT-ANIMAL-01`
clearing it after the stratified panel. The item's own note said that
case makes it "less urgent". Rewrite as: current measured identities
(from task 48), the remaining question (should the floor gate on query
coverage instead, for under-referenced taxa), and that it needs the
benchmark set. Drop the superseded 2026-08-15 and 2026-09-01 notes; they
are recorded in tasks 38 and 48. If task 82 has landed, drop the
"hard-coded in the module" sentence.

### 2.2 `codon_blocks()` intron item

Says "`INT-PLANT-01-mt` never reaches `EXTRACT_BARCODES`". Since task 35
it does. Check the fixture's `validation.tsv` for `nad1` and record what
actually happens to it now (found, multi-exon, dropped). Rewrite the
item around that.

### 2.3 `INT-PLANT-01-mt` replacement fixture

Refers to task 36 and task 26 as upcoming; both are in
tasks/shelved/archived/. Rewrite: the fixture still needs replacing with
one that clears the 30× warn floor on mitochondrial depth; it is
blocked on data (merge with the benchmark-data item, which asks for the
same thing); `plant_mt` blocks in `assertions.sh` are not asserted.
Point at the archived task files by name for history.

### 2.4 `-resume` and `bin/` scripts

"`nextflow -resume` didn't re-run `BIN_TARGET` after an in-place edit
to `bin/plastid_canonicalise.py`". Settle it: on the pinned Nextflow
version, run a stub with `-resume`, edit a `bin/` script used by one
process, run again, and see whether that task re-runs. Record the
result in this task's Outcomes. If edits are not picked up, document
it in docs (the developer guide that covers `-resume`, or CLAUDE.md's
"Running Nextflow" section) and delete the item; if they are, delete
the item.

### 2.5 Annotation: miniprot over-extension

Sub-item (a) is recorded as addressed by task 40. Keep only (b),
trimming over-extended spans, in two or three lines.

### 2.6 Task 75 follow-up (f): duplicate locus guard in C5

On `animal_mt`, task 78's single-copy rule means C5 only sees each
gene's primary locus, so one locus cannot be emitted twice. On plant
targets more than one locus per gene is deliberate (inverted repeat).
Already removed from tasks/todo.md. Confirm against
`bin/validate_barcodes.py` and record the result in Outcomes; if the
guard is in fact missing for some case, put the item back.

### 2.7 Open design questions

- "Extract all barcodes or just one?" EXTRACT_BARCODES extracts every
  panel locus. Remove, or restate if a real question remains (e.g. a
  preferred barcode per target for Taxodactyl).
- "Switch Flye to `--nano-corr`": spec §9 item 5 owns it. Replace with a
  pointer.
- "Examine hard-coded script config": list what remains after task 82
  moved the barcode identity floor, or remove if nothing notable does.
- "`genome_size` as a samplesheet column": keep, one line.

### 2.8 Test + CI backlog

- "Flake8 all Python scripts with new 79 line length": CI runs flake8
  on `bin/` and `scripts/` at the default 79 columns with no override.
  Confirm and remove.
- The other items stay, trimmed.

## 3. Restructure

Reorganise into these sections (suggested; adjust if the content
argues otherwise):

1. **Ready to schedule.** Clear scope, no external blocker.
2. **Blocked on benchmark data.** Everything tied to spec §5.1 / §9:
   threshold sweeps, recruit thresholds, identity floor sweep, deeper
   `plant_mt` fixture, fuller NUPT mask, fixture provenance.
3. **Open design questions.**
4. **Test and CI backlog.**
5. **Operations (Azure, reference data, fixtures storage).**

Fix the heading levels while doing so (the task 64 section is `##`
where its siblings are `###`). Move the task 76 and task 75 follow-ups
out of "Recruitment", where they don't belong. Rewrite the file's
opening paragraph to describe the new layout.

## 4. Testing

None beyond §2.4's experiment. Proof-read the result; check every
referenced task file name exists.

## 5. Acceptance criteria

- Every item in tasks/todo.md is current, says what is left to do, and
  sits in one of the §3 sections.
- §2's items handled as listed, with checks recorded in Outcomes.
- No markdown links to local files.

## Outcomes

_(fill in on completion)_
