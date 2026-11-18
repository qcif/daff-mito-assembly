# Task 78 — Animal mitogenomes: one locus per gene, secondaries kept and shown on demand

**Phase:** P4b (annotation) and P4 (report content).

**Status:** complete (2026-11-18). **Precondition:** task
77_canonical_gene_names_in_clustering.md (one name per gene). Touches
`bin/organelle_map.py`, as task 66_plastid_map_structure.md does. The
two are independent, but whichever lands second rebases onto the other.

## Overview

An animal mitochondrial genome carries one copy of each of its 13
protein-coding genes. The annotation step, though, publishes every
locus where miniprot aligned a reference protein, as long as it does not
overlap a better hit for the same gene. The `animal_mt` reference panel
spans all of Metazoa, so it finds weak, distant alignments in the wrong
place as well as the real gene.

On `INT-ANIMAL-01` (bundle `v2026.10_1`, after task 77's naming fix)
four genes have a second locus:

| Gene | Real locus (identity) | Second locus (identity) |
|---|---|---|
| `ATP8` | − 12,736–12,892 (0.62) | + 3,716–3,832 (0.33) |
| `ND2` | − 15,486–16,455 (0.71) | + 6,595–8,541 (0.27) |
| `ND4L` | + 5,590–5,881 (0.82) | + 5,950–6,144 (0.31) |
| `ND6` | − 4,976–5,465 (0.66) | + 5,593–6,954 (0.24) |

None overlaps its real gene, so task 63's clustering keeps them as
separate loci. They are what was left open when task 63 closed (its
§8 Outcomes, and the `ND6` item in tasks/todo.md).

An identity cutoff can't fix this safely. Real `animal_mt` hits score
only 0.4–0.8, because the panel is phylogenetically broad, so any
cutoff would sit close to real genes and would be tuned on one fixture
(spec §5.1). Biology gives a rule instead: **on a single-copy genome,
a gene has one locus.** Keep the best locus as the annotation, and
record the others as **secondary loci**. They are not deleted.

A secondary is sometimes real: a gene split across two contigs, or a
taxon with a genuine duplication. So the secondaries are stored in the
summary and shown on the organelle map behind a **"Show duplicates"**
toggle, off by default. Nothing is hidden from a reader who looks
(principle 7, rule 18).

Plant genomes are out of scope. Plastid inverted repeats, plant-mt
repeats and trans-spliced `nad1` give real multi-copy genes.

## 1. Constraints

- **No thresholds.** The rule is per target, from biology, with no
  identity or coverage floor (spec §5.1).
- **Barcode coherence (task 63 §3).** The rule lives in
  `bin/annotation_gff.py` and is applied for both C5 and C8. A
  secondary is never a barcode: C5 validates primaries only, so a
  shipped barcode is always the annotated primary feature.
- **Principle 9.** "Single-copy" is target config, not hardcoded:
  `params.annotate.<target>.single_copy` (true for `animal_mt`, false
  for the plant targets), passed to C5 and C8 as an argument.
- **Principle 7 / rule 18.** Secondaries are recorded with their
  coordinates, identity and the primary they lost to, never dropped
  silently.
- **Principle 8.** The map and report must render with zero, one or
  many secondaries, and with an older summary that has no
  `secondary_loci` key.
- **Completeness** counts primaries only. A secondary must never make
  a gene count as "found".

## 2. Scope

### 2.1 The rule (shared)

After `cluster_loci` (canonical names, task 77), when the target is
single-copy and a gene has more than one locus winner:

- The best winner by `_winner_key` is the **primary**.
- Every other winner is **secondary**, recorded with
  `reason: "single_copy_gene"` and the primary's ID.

This applies across contigs too. A gene split across two contigs is
the known cost: one fragment becomes secondary but stays visible. Say
so in the spec.

Return primaries and secondaries separately, for example as a second
return value or a small wrapper. Don't change the shape of what plant
targets receive.

### 2.2 C8 output

- The GFF holds primaries only.
- `annotation_summary.json` gains `secondary_loci`: a list of `{gene,
  seqid, strand, start, end, exons, identity, mrna_id, raw_label,
  primary_mrna_id, reason}`. It is `[]` when there are none and `null`
  for a target that is not single-copy, so "none found" and "rule not
  applied" stay distinct.
- Bump `$schema` following the C8/C11 versioning already in place.
- C5's `validation.tsv` is unchanged (it never saw the secondaries).
- C10/C11 score primaries only. Secondaries show identity, not a
  blastp score.

### 2.3 The map

`ORGANELLE_MAP` already reads `annotation_summary.json` for
`cds_scores`. It also reads `secondary_loci` and draws them:

- in a separate group, for example `<g class="secondary-loci">`, hidden
  by default
- with a visibly different style from primaries (outline or hatched,
  muted), so a duplicate can't be mistaken for a gene
- with a tooltip naming the gene, its identity, and the primary it lost
  to. Example: "Secondary hit for ND6, identity 0.24. The annotated ND6
  is at 4,976–5,465 (identity 0.66). Animal mitochondrial genes are
  single-copy, so only the best locus is annotated."
- never with a barcode label

The standalone `<id>.map.svg` has no script, so it stays primaries-only.
Say so in the spec. The summary JSON is where a standalone reader finds
the secondaries.

### 2.4 The report toggle

On the *Genome annotation* section, above the map:

- A Bootstrap form switch labelled **"Show duplicates (n)"**, off by
  default. The report already uses Bootstrap and inline scripts, so no
  new dependency is needed.
- It toggles the secondary group's visibility through a CSS class.
- Hide the switch when `n` is 0 or `secondary_loci` is `null`.
- A one-line note under the switch says what a duplicate is. Wording
  for the executor to settle, along the lines of the tooltip above.

Shown state is per view only, not persisted.

### 2.5 Duplicates table in the statistics modal

Added at review. The "Annotation statistics" modal lists the
secondaries in a **Duplicates (not annotated)** table under the
confidence table: gene, contig, start, end, strand, miniprot identity,
reference protein, and the coordinates of the annotated primary. The
table is shown only when `secondary_loci` is non-empty.

## 3. Testing

### 3.1 Unit tests

Keep 100 % branch coverage on `bin/`; flake8 clean.

- `test_annotation_gff.py`:
  - Single-copy: two loci of one gene give one primary and one
    secondary, the better one primary, independent of input order.
  - Two loci on different contigs: one secondary.
  - Not single-copy: unchanged (IR-copy and `rpl2` tests still pass).
  - The C5/C8 agreement test covers a single-copy case.
- `test_annotate_summary.py`:
  - `secondary_loci` shape.
  - `[]` versus `null`.
  - A gene with a primary and a secondary counts once in completeness.
- `test_validate_barcodes.py`: a weaker second `COX1` locus is not
  validated or emitted.
- `test_organelle_map.py`:
  - The secondary group is present and hidden by default.
  - It has a distinct class, no barcode label, and the expected tooltip.
  - A summary with no key, `null` or `[]` renders with no group.
- Report test (`scripts/tests/` report tests): the switch renders with
  the right count, and is absent at 0 or `null`.

### 3.2 Stub run

The new param reaches `ANNOTATE` and `EXTRACT_BARCODES`. Update the
stubs if their outputs change shape. `-profile stub` passes.

### 3.3 Integration

Run `-profile integration` before and after:

- **`INT-ANIMAL-01`:** 13 CDS features, and 4 `secondary_loci`
  (`ATP8`, `ND2`, `ND4L`, `ND6`) matching the Overview table.
  Barcodes unchanged.
- **Plant fixtures:** annotation, summary and barcodes unchanged, apart
  from `secondary_loci: null`.
- Add `single_copy: true` to `tests/integration/expected/animal_mt/`
  (create an `annotation_bounds.json` in the plant_pt shape if none
  exists). Assert in `assertions.sh` that each canonical gene has at
  most one CDS feature.
- Render the report and give the user its path. Check the switch by
  eye: off by default, count 4, the duplicates visibly different.

## 4. Spec updates

- spec/02-stages.md C5 and C8 rows: the single-copy rule, its config,
  `secondary_loci`, and that barcodes come from primaries only.
- spec/06a-reports.md *Genome annotation*: the "Show duplicates" switch
  and the standalone SVG being primaries-only.
- spec/03-organelles.md: `animal_mt` is single-copy, plant targets are
  not, and why.
- tasks/todo.md: remove the `INT-ANIMAL-01` `ND6` item (Annotation),
  which this task resolves.

## 5. Out of scope

- Single-copy rules for plant targets, for example a per-gene list of
  plastid single-copy genes. Possible later with this task's machinery.
- Mislabelled reference proteins that produce high-identity phantom
  genes (task 64_protein_panel_label_check.md §7).
- Scoring secondaries with blastp.

## 6. Checklist

- [x] §2.1 shared rule and `single_copy` param
- [x] §2.2 GFF primaries only; `secondary_loci` in summary; schema bumped
- [x] §2.3 map draws hidden, styled secondaries
- [x] §2.4 report "Show duplicates (n)" switch
- [x] §2.5 duplicates table in the statistics modal
- [x] §3.1 unit tests; 100 % branch; flake8 clean
- [x] §3.2 stub passes
- [x] §3.3 integration recorded; assertion added; report path given
- [x] §4 spec and todo updated

## 7. Outcomes

- **Shared rule.** `annotation_gff.split_single_copy(winners_by_gene)`
  runs after `cluster_loci` and returns `(primaries_by_gene,
  secondaries)`, with secondaries as `(gene, secondary, primary)`
  triples. `cluster_loci` and `cluster_cds_by_gene` are unchanged, so
  plant targets get exactly what they got before. C5 applies it inside
  `cluster_by_locus(..., single_copy)`, and C8 applies it in `run()`.
  Both take a `--single-copy` flag, which the modules set from
  `params.annotate.<target>.single_copy` (true for `animal_mt`, false
  for plants).
- **C8 sees primaries only** for the cross-check, rescue,
  completeness and `contigs_annotated`. So a secondary never blocks a
  MITOS2 rescue. This has a unit test; it did not happen on the
  fixture.
- **`secondary_loci`** has exactly the brief's fields. It is `null` on
  `no_assembly` as well as on multi-copy targets (the rule was not
  applied). Schema: C8 `v3` → `v5`, C11 `v4` → `v6` (one new number per
  stage, so the two stages' versions never collide).
- **Map tooltip and the primary.** The summary row carries only
  `primary_mrna_id`, so the map looks the primary up in the GFF by ID.
  `parse_annotation_gff` now also returns `identity` (miniprot's
  `Identity=`, `None` on a rescued feature) for that purpose. The
  tooltip text is generic ("Genes on this genome are single-copy…")
  rather than naming animals, because the rule is driven by config.
- **Map drawing.** Secondaries sit on a thin track (8 px, 3 px gap)
  just outside the + ring and just inside the − ring, so they never
  cover a primary. They are drawn with a dashed grey outline at 15 %
  fill and grouped in `<g class="secondary-loci" display="none">`. The
  report's CSS (`.show-secondary-loci .secondary-loci {display:
  inline}`) overrides that attribute. The switch toggles the class on
  `<html>`, so the group also shows while the map is moved into the
  full-screen modal.
- **Integration** (bundle `v2026.11`, `NXF_VER=25.04.0`, integration
  profile). The before run used `main` (92019d5) in a separate
  worktree. The after run was the same directory on this branch with
  `-resume`; everything up to `MINIPROT_CDS` was cached, so both runs
  share one assembly. Both pass `assertions.sh` (160 OK before, 162
  OK after).

  | `INT-ANIMAL-01` | before | after |
  |---|---|---|
  | CDS features | 17 | 13 |
  | `secondary_loci` | — | 4 |
  | completeness | 1.0 | 1.0 |
  | barcodes.fasta | 6 | identical |

  The fixture has drifted since the brief was written. Task 76's
  COX1 rotation and bundle `v2026.11` moved the coordinates, and the
  duplicated genes are now **`ATP8`, `ND1`, `ND4L`, `ND6`**, not
  `ATP8`, `ND2`, `ND4L`, `ND6`. `ND2` now has one locus, and `ND1`
  has a weak second one. The secondaries and their winners:

  | Gene | Primary (identity) | Secondary (identity) |
  |---|---|---|
  | `ATP8` | + 2,439–2,595 (0.62) | − 11,499–11,615 (0.33) |
  | `ND1` | − 11,554–12,455 (0.85) | − 7,935–8,067 (0.29) |
  | `ND4L` | − 9,450–9,741 (0.82) | − 9,187–9,381 (0.31) |
  | `ND6` | + 9,866–10,355 (0.66) | − 8,377–9,738 (0.24) |

  **`validation.tsv` changed for `INT-ANIMAL-01`**, which the brief
  did not expect. `ND1` is a barcode panel locus, so its 0.29 locus
  used to appear as an `ND1 fail identity_below_floor` row. That row
  is now gone because C5 validates primaries only. `barcodes.fasta`
  is byte-identical. The plant fixtures' GFF, summary (apart from
  `$schema` and `secondary_loci: null`), barcodes and `validation.tsv`
  are all unchanged.
- **Assertion.** `annotation_bounds.json` gains `single_copy: true`.
  `assertions.sh` then checks that no `Name=` appears on more than one
  mRNA, and that `secondary_loci` is a list. It fails on a copy of the
  GFF with a duplicate `ND6` appended.
- **Param reaches the processes:** `--single-copy` appears in the
  `ANNOTATE` and `EXTRACT_BARCODES` `.command.sh` for `INT-ANIMAL-01`
  only. The stub profile passes. Stub outputs keep the same shape.
- **Report:** `Show duplicates (4)` on `INT-ANIMAL-01`; no switch on
  either plant fixture. A screenshot of the map with the group
  revealed confirmed that the dashed muted arcs are distinct from
  genes and carry no labels.
- **Duplicates table (§2.5).** `report.secondary_rows` joins each
  secondary to its primary's coordinates through `cds_scores` by mRNA
  ID, so the report needs no GFF. The table reports miniprot identity
  (a 0–1 fraction), which is a different measure from the confidence
  table's BLAST `pident`, and its heading says so. Re-rendered for
  `INT-ANIMAL-01` with `-resume`.
- **Secondary exons and lanes (found at review).** Secondaries were
  first drawn as one wedge over their whole span. The `ND6` secondary
  (exons 8,377–8,707 and 9,548–9,738) then covered the `ND4L`
  secondary (9,187–9,381) lying in its intron, so hovering either
  showed `ND6`'s tooltip. Each exon is now its own wedge, joined by a
  1 px line with `pointer-events="none"`. Secondaries whose exons
  still overlap are put on separate lanes, stepping away from the
  ring. `remap_to_path2` mirrors `exons` too.
- **Labels clear extra + strand lanes.** A second + strand lane runs
  out past where barcode label text starts, so the labels (and the
  panel margin) move out by one lane step for each + strand lane past
  the first. The first lane already sits under the leader line, so
  INT-ANIMAL-01 is unchanged. Checked on a scratchpad copy of
  INT-ANIMAL-01 edited to give a full exon overlap on each strand:
  each duplicate keeps its own tooltip, and the COX1 label clears
  the + strand lane 1 wedge.
- **Switch layout (found at review).** The switch now sits in one row
  with the "Annotation statistics" and GFF buttons, and its help text
  is behind an info badge rather than a note under it.
