# Task 81 — Put `plant_pt` assemblies in the conventional plastome frame

**Phase:** P4b (assembly post-processing). Touches C13
(`bin/rotate_target.py`), possibly C4 (`bin/plastid_canonicalise.py`),
`ROTATE_ANCHORS` / `ROTATE_TARGET` wiring, COLLATE's isoform input,
`ORGANELLE_MAP`'s path2 panel, the report's rotation line and specs
§3.6, §3.8 and spec/plastid-canonicalisation.md.

**Status:** complete (2026-12-30). **Precondition:** none. Independent of tasks
79 and 80. Best landed before task 83_per_position_depth_track.md, so
the depth track is drawn in the final frame from the start.

## Overview

A chloroplast genome is a circle with four parts: a large single-copy
region (LSC), an inverted repeat (IRb), a small single-copy region
(SSC) and a second, reversed copy of the repeat (IRa). By long-standing
convention, published plastomes are written out starting at the
beginning of the LSC (next to `trnH-GUG` and `psbA`) and running
LSC → IRb → SSC → IRa. Two orientation choices are hidden inside that
convention: which way round the LSC is read, and which of the two
naturally occurring SSC orientations is written.

C4 already builds the circle in LSC → IR → SSC → IR order (its
`path1`), so the region order is right. But both orientation choices
are left to whatever Flye happened to write: the LSC can come out
reversed, and the SSC orientation is whichever Flye stored. So two runs
on the same sample, or two related samples, can produce sequences that
are reverse complements of each other along the LSC, and the gene map
looks mirrored. Comparing our output with a GenBank record, or with
last month's run, means first working out how it was flipped.

The animal arm solved the same problem in task 76 by finding a known
gene (COX1) with miniprot and turning the circle to start there. This
task does the equivalent for `plant_pt`, using anchor genes to fix the
two orientations. The region boundaries are already known exactly from
C4's segment lengths, so no rotation search is needed, only orientation
choices.

There is also a correctness question to settle first. C4 ignores the
link lines in Flye's graph (spec/plastid-canonicalisation.md §3.5:
"Link topology is ignored entirely"). It joins the three edges in the
orientation Flye stored them. Nothing checks that the LSC's end is
really joined to the start of the IR as written. If Flye stored the
LSC in the other orientation, the LSC–IR junctions in `path1` would not
be real sequence. Step 3.0 checks this before any frame work starts.

Source: former tasks/todo.md item, "(task 76) Follow-ups from animal_mt rotation",
item (b).

## 1. Constraints

- **Both SSC orientations are real** (spec §3.6). Choosing the
  conventional one as the primary target is a presentation convention,
  not a biological claim. The other orientation is still emitted as the
  alternative isoform, and the report says which was chosen and why.
- **Anchors from genes that were found, not from position** (spec §3.8
  rationale). The frame comes from miniprot hits on configured anchor
  genes. If no anchor is found, the sequence is left as C4 built it,
  and the report says so (`no_anchor`, warning style), exactly as on
  `animal_mt`.
- **Principle 9.** Anchors are config:
  `params.rotation_anchors.plant_pt`, with separate lists for the two
  decisions (LSC orientation and SSC orientation). Suggested defaults:
  LSC `psbA` (first gene of the LSC, minus strand by convention) with a
  fallback such as `rps19`/`rpl2` at the LSC's other end; SSC `ndhF`
  (near the IRb end of the SSC) with `ycf1`/`ccsA` as fallbacks. Some
  lineages have lost `ndh` genes (orchids, parasitic plants), so the
  fallback matters. Verify each anchor's conventional strand and region
  against several RefSeq plastomes during implementation; do not take
  this brief's suggestions on trust.
- **Runs before annotation** (spec §3.8 "Why before annotation"). The
  reoriented `path1` is what `BLAST_VALIDATE`, `MINIPROT_CDS` and every
  later stage see, and what ships as `organelle_assembly.fasta`.
- **Isoforms stay consistent.** `path2` and the segment lengths in
  `bin_metadata.json` must describe the reoriented `path1`. The map's
  path2 panel and segment ring (task 66) must still draw correctly.
- **Never fails a sample** over orientation. A configured anchor with no
  panel file fails loudly, as on `animal_mt`.
- **Non-canonical and 1-edge branches** (spec §3.6 step 2) pass through
  unchanged with a recorded status: there are no segment boundaries to
  orient against.

## 2. Definitions

### 2.1 The two decisions

Given C4's `path1 = LSC + IR + SSC + rc(IR)` with known segment lengths:

```
LSC decision:
  find LSC anchor hit (first configured anchor with a hit inside the LSC)
  if its position/strand matches convention: keep
  else: reverse-complement the whole circle and re-rotate so the LSC
        comes first again
        # rc(LSC + IR + SSC + rc(IR)), rotated, is
        # rc(LSC) + IR + rc(SSC) + rc(IR): same layout, same lengths

SSC decision (after the LSC decision):
  find SSC anchor hit inside the SSC
  if it is at the conventional end/strand: keep
  else: swap to the other isoform (reverse-complement the SSC only)
```

Segment lengths and order are unchanged by either step, so the
`lsc_len`/`ir_len`/`ssc_len` values in `bin_metadata.json` stay valid.
`path2` is rebuilt from the reoriented `path1` and the lengths.

### 2.2 Statuses

Recorded per target in `rotation.json` (pseudocode):

```
plant_pt_frame:
  lsc: oriented | reversed | no_anchor
  ssc: oriented | swapped  | no_anchor
  lsc_anchor, ssc_anchor: gene used, or null
  junctions: link_consistent | link_inconsistent | not_checked
status: not_canonical | single_edge | no_target   (pass-through cases)
```

## 3. Scope

### 3.0 Junction check (do first, record in Outcomes)

For the `INT-PLANT-01-pt` fixture and any client `plant_pt` assemblies
to hand, compare `path1`'s three junctions against the GFA `L` lines.
Record whether each junction matches a link in the orientation used.

- If every junction is link-consistent on every sample, record that and
  add a check (status `junctions` above) so a future inconsistent case
  is visible.
- If any junction is inconsistent, C4 must choose edge orientations from
  the links. That is an algorithm change: extend
  spec/plastid-canonicalisation.md first (its §11 says the spec, not
  another implementation, is the reference), then C4 and its tests,
  then continue with this task.

### 3.1 Anchors (`ROTATE_ANCHORS`)

Already generic: it builds an anchor panel from
`params.rotation_anchors[target]` and runs miniprot under each
configured table. Extend config to carry the two `plant_pt` anchor
lists and have the module include both. No container change.

### 3.2 C13 (`bin/rotate_target.py`)

Add a `plant_pt` mode, chosen from config rather than a target-name
branch, that:

- takes `bin_metadata.json`'s canonicalisation branch and segment
  lengths, and runs only on the canonical 3-edge branch with
  `substitution_applied: true`;
- applies §2.1 and writes the reoriented `target.fasta`;
- writes a new `plastid_isoforms/{path1,path2}.fasta` built from the
  reoriented `path1`;
- records §2.2 in `rotation.json`.

The existing `animal_mt` path and the tandem collapse are untouched.

### 3.3 Wiring

- `ROTATE_TARGET` gains a `plastid_isoforms` output (empty `.keep`
  directory when not applicable — spec §1a "Directory outputs are never
  empty").
- COLLATE takes isoforms from `ROTATE_TARGET` instead of `BIN_TARGET`.
  Keep the remainder-join behaviour.
- `ORGANELLE_MAP` is unchanged if lengths are unchanged; confirm the
  path2 panel draws correctly after an SSC swap.

### 3.4 Report

Under Genome annotation, beside the existing rotation lines, add one
line for `plant_pt`, e.g. "Oriented to the conventional plastome frame
(LSC starts at psbA; SSC orientation set by ndhF)." or "LSC reversed to
match convention." / "SSC orientation not set: no anchor gene found;
both isoforms are equally valid." Use warning style only for
`no_anchor` on the LSC, since that is the case where coordinates still
follow Flye's arbitrary choice.

## 4. Testing

### 4.1 Unit tests (`scripts/tests/test_rotate_target.py`)

Synthetic quadripartite sequences with known anchors, at 100 % branch
coverage for the new mode:

- Already conventional: unchanged.
- LSC reversed: whole-circle reverse-complement, LSC first again,
  lengths unchanged, path2 rebuilt.
- SSC swapped only.
- Both.
- No LSC anchor; no SSC anchor; first anchor missing but fallback found.
- Non-canonical / 1-edge / withheld substitution: pass-through status.
- Invariant check: the reoriented `path1` is the same circle as the
  input, or its reverse complement (compare canonical rotations).
- Junction check: consistent and inconsistent synthetic GFAs.

If §3.0 changes C4, its own test matrix (spec/plastid-canonicalisation.md
§9) gains the orientation cases.

### 4.2 Stub run

Stub outputs for the new isoform directory; `-stub-run` passes.

### 4.3 Integration

`INT-PLANT-01-pt`:

- Assert `rotation.json` records `lsc` and `ssc` as `oriented`,
  `reversed` or `swapped` with a named anchor (not `no_anchor`).
- Assert `psbA` lies in the first few kb of `organelle_assembly.fasta`
  on the conventional strand, read from the annotation GFF. Use a
  position window, not an exact coordinate, so Flye variation does not
  break it (rule 19).
- Existing barcode and annotation assertions must still pass unchanged:
  reorientation changes coordinates, never content.

### 4.4 Real-data acceptance

Align the oriented fixture assembly to its RefSeq reference (and to one
or two unrelated RefSeq plastomes) with a dot plot or minimap2 and
confirm a single forward diagonal along the LSC. Record in Outcomes.

## 5. Spec updates

- spec §3.6: the frame convention and the reorientation step; the
  junction check result.
- spec §3.8: `plant_pt` is no longer "configured with no anchors";
  describe the two-decision mode.
- spec §2 stage 9a row: `plant_pt` now reoriented; isoforms output.
- spec/plastid-canonicalisation.md: §3.5 and §6 if §3.0 changes C4.
- spec §6a.2 (Assembly tab): the new rotation line.

## 6. Out of scope

- `plant_mt` (no single circle, no conserved order).
- A circular-aware annotation crosscheck (task 76 follow-up (a)). The
  plastid LSC start is intergenic, so no gene should straddle position
  1, but keep that follow-up in tasks/todo.md.

## 7. Acceptance criteria

- `INT-PLANT-01-pt` ships in the conventional frame with both decisions
  recorded and shown.
- Junction check done and recorded; C4 changed only if needed, spec
  first.
- flake8 clean; C13 (and C4 if touched) at 100 % branch coverage; stub
  and integration runs pass.
- tasks/todo.md: nothing to remove; the items this task covers were
  removed when the brief was written (2026-12-16).

## Outcomes

Completed 2026-12-30.

### Junction check (§3.0): C4 was wrong, and is fixed

There are four junctions, not three: the circle also closes IRa → LSC.
On `INT-PLANT-01-pt` none of them matched a GFA link. Flye had stored the
IR edge reading SSC → LSC, and C4 wrote it as if it read LSC → SSC, so
both IR copies were backwards. The only 3-edge graphs on disk are from
this fixture (two distinct Flye outputs, same links). No client
`plant_pt` assembly was available to check.

Evidence that does not use the links:

| Check | Before | After |
|---|---|---|
| Reads (of 3,000) spanning each junction by 500 bp a side | 0, 0, 0, 0 | 130, 135, 129, 128 |
| Alignment to *Datura stramonium* NC_018117.1 | 71.6 % identity, broken | one forward block, 13–155,276, 99.6 % |

C4 now orients the IR from the links (spec/plastid-canonicalisation.md
§6.2, cases 11–15) and records `ir_reversed`, `junctions` and
`junctions_supported`. **Canonical `plant_pt` assemblies made before this
task may have the same fault.**

### Anchors (§1): changed from the suggestions

Measured on the 82 plastomes of the `plant_pt` recruitment panel written
LSC–IRb–SSC–IRa; figures are in spec §3.6.

- LSC: `psbA` −, `matK` −, `rps3` −. `rpl2` is usually in the IR and
  `rps19` often is, so neither is used.
- SSC: `ndhF` −, `ccsA` +, `psaC` −. `ycf1` is not used because its best
  hit often falls in the IR. RefSeq holds both SSC orientations; `ndhF`
  is on − in 45 of 59, so the convention is a majority.

### Choices the brief left open

- `status` is `framed` when the frame was applied, or `no_anchor` when no
  LSC anchor was found. The SSC decision is still made in that case.
- `rotation.json` is now `wf5/rotation/v3` (adds `plant_pt_frame`).
- `ROTATE_TARGET` also takes C4's isoforms, so that a withheld
  substitution still ships them as diagnostics (spec §3.6 step 5).
- COLLATE copies only `*.fasta` from the isoform directory, so `.keep`
  does not reach the bundle.
- Graph links that do not support the junctions give a report warning; the
  sample is not failed.
- The report's orientation line (§3.4) was removed at the user's request
  after review. The explanation is in docs/plastome_orientation.md. Only
  the two warnings remain: no LSC anchor, and unsupported junctions.
- Region lengths that do not match the sequence raise an error.

### Results

- `INT-PLANT-01-pt`: LSC `oriented` (`psbA`), SSC `swapped` (`ndhF`),
  `link_consistent`; `psbA` at 507–1567 on −. All six barcodes pass with
  the same identity and length as before; only `ndhF` moved, with the SSC.
- Other plastomes: single forward diagonal along the LSC against
  *Nicotiana tabacum* (NC_001879.2, one block at 96.2 %) and *Panax
  ginseng* (NC_006290.1).
- Integration: all 166 assertions pass. Stub, mixed-branch and all-fail
  stub runs pass.
- 1,147 unit tests pass; C4, C13, `collate.py` and `report.py` are at
  100 % branch coverage; flake8 clean.
- Both map panels draw correctly. `ycf1` crosses the SSC/IRa boundary, so
  it is absent from the path2 panel, as spec §3.6 describes.
