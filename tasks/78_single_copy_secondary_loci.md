# Task 78 — Animal mitogenomes: one locus per gene, secondaries kept and shown on demand

**Phase:** P4b (annotation) and P4 (report content).

**Status:** open. **Precondition:** task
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

- [ ] §2.1 shared rule and `single_copy` param
- [ ] §2.2 GFF primaries only; `secondary_loci` in summary; schema bumped
- [ ] §2.3 map draws hidden, styled secondaries
- [ ] §2.4 report "Show duplicates (n)" switch
- [ ] §3.1 unit tests; 100 % branch; flake8 clean
- [ ] §3.2 stub passes
- [ ] §3.3 integration recorded; assertion added; report path given
- [ ] §4 spec and todo updated
