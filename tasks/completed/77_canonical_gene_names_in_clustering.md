# Task 77 — Cluster CDS loci on canonical gene names

**Phase:** P4b (annotation). Found while closing task
63_cds_locus_clustering.md.

**Status:** complete. **Precondition:** task 63_cds_locus_clustering.md
merged (this task changes its shared `cluster_loci` caller keys).
**Before** task 78_single_copy_secondary_loci.md, which needs one name
per gene to decide what a second copy is.

## Overview

The pipeline finds protein-coding genes by aligning a panel of
reference proteins to the assembly with miniprot (spec §4.3). The panel
is built from RefSeq, and each reference protein keeps the gene name
its RefSeq record gave it. Different records spell the same gene
differently. The `animal_mt` panel file `ND2.faa` holds 1,077 records
named `ND2`, 22 named `nad2` and 1 named `NAD2`. `COX3.faa` mixes
`COX3`, `cox3`, `COIII` and `coiii`. `CYTB.faa` mixes `CYTB`, `cob`,
`CYTb` and `cytb`.

Both callers of the shared locus clustering (task 63) take the gene
name from the miniprot hit's target ID, which carries the raw RefSeq
spelling:

- **C8 (`annotate_summary.py`)** keys on the exact string, so every
  spelling becomes its own "gene". The same locus is published once per
  spelling, at near-identical coordinates:

  ```
  419-1197 cox3 | 419-1197 COX3 | 419-1200 coiii | 419-1200 COIII
  ```

- **C5 (`validate_barcodes.py`)** uppercases, so `COX1` and `cox1`
  merge but `COI` stays separate. `COI` is not a panel name, so a
  `COI`-labelled hit is never a barcode candidate even when it is the
  best hit at the locus.

Measured on the task 64 integration run (bundle `v2026.10_1`), with
task 63's clustering:

| Fixture | CDS features today | With canonical names |
|---|---|---|
| `INT-ANIMAL-01` | 39 | 17 (13 genes plus 4 weak second loci, task 78) |
| `INT-PLANT-01-mt` | 47 | 41 |
| `INT-PLANT-01-pt` | 87 | 87 |

Three things hide the problem today:

- Completeness folds names through the alias table, so it reads 1.0.
- The organelle map collapses overlapping same-strand arcs regardless
  of name, so it draws one arc and lists the other spellings in the
  tooltip (`alt_genes`).
- Confidence scoring (C10/C11) blasts each feature against
  `<gene>.faa`. Only the spelling that matches the panel file name
  finds a file, so the others get a `null` score. That reads as
  "unscored", not as "duplicate".

So the published GFF, the file a user downloads, carries two to four
copies of most animal genes. That is a subtly wrong output (rule 18).

The fix is to cluster on the canonical gene symbol. The project already
has the alias table that does this (`assets/organelle_gene_sets.json`,
`annotate_summary.canonicalise`), but applies it only after clustering.

## 1. Constraints

- **Barcode coherence (task 63 §3).** C5 and C8 must key on the same
  name, through one shared function, so they pick the same winner.
- **No new thresholds.** This is a naming fix. Which hit wins a locus is
  unchanged (`_winner_key`).
- **Never de-duplicate by name alone** (task 31 §4 point 6). The key
  only decides which hits *may* merge. They still need overlapping
  exons on the same contig and strand.
- **Rule 18.** The raw RefSeq label stays visible: `Target=` is left
  untouched, so the reference record used is still auditable.
- **Rule 19.** Move `build_alias_index`, `canonicalise` and
  `normalise_gene_symbol` into `bin/annotation_gff.py` rather than
  copying them into C5.

## 2. Scope

### 2.1 Shared canonical key

- Move the alias-index functions into `bin/annotation_gff.py`. C8 and
  C5 import them from there.
- Both callers pass `cluster_loci` a key that canonicalises the raw
  name through the target's alias index. A name with no alias entry
  falls back to its normalised form (today's `canonicalise` behaviour),
  which also keeps C5's case-insensitivity.
- C5 matches loci in `assets/loci.json` against the canonical name, so
  a `COI`- or `cox1`-labelled hit can win the `COX1` barcode. Check that
  every `loci.json` name is canonical in the gene sets. If one is not,
  stop and report.

### 2.2 C5 needs the gene sets

`EXTRACT_BARCODES` does not receive `assets/organelle_gene_sets.json`
today. Add it as a staged `Path` input (rule 13), as `ANNOTATE`
already does, plus `--gene-sets`/`--assembly-target` arguments, or
whatever matches C8's existing CLI.

### 2.3 Published name

- C8 adds `Name=<canonical>` to each winning miniprot `mRNA` line and
  leaves `Target=` as it is.
- `annotation_gff.gene_symbol` prefers `Name=` when present, so the
  map, C10 and C11 all see the canonical name.
- C10 writes `queries/<canonical>.faa`, which matches the panel file
  name. This should turn today's `null` scores into real ones. Record
  the before/after `null` count.
- Rescued MITOS2 features (task 39) already carry a canonical `Name=`.
  Confirm they are unchanged.

### 2.4 The map

The map's own `cluster_loci` (`organelle_map.py`) collapses overlap
regardless of name. With one name per locus its `alt_genes` list should
become empty for spelling variants and keep only genuinely different
genes. No code change is expected. Verify it.

## 3. Testing

### 3.1 Unit tests

Keep 100 % branch coverage on `bin/`; flake8 clean.

- `test_annotation_gff.py`:
  - Moved alias functions keep their existing tests (move them from
    `test_annotate_summary.py`).
  - `COX3`/`cox3`/`COIII` hits at one locus give one winner.
  - An unknown name falls back to its normalised form.
  - The C5/C8 agreement test gains a mixed-spelling case.
- `test_validate_barcodes.py`:
  - A `COI`-labelled hit with the highest identity at the `COX1`
    locus is the barcode.
  - The barcode ID uses the panel locus name.
- `test_annotate_summary.py`: the winner's mRNA line gains
  `Name=<canonical>`, and `Target=` is unchanged.
- `test_translate_annotation_cds.py`: queries are written under the
  canonical name.

### 3.2 Stub run

`EXTRACT_BARCODES` gains an input. Update its stub block and confirm
`-profile stub` passes.

### 3.3 Integration

Run `-profile integration` on all three fixtures before and after.

- **Barcodes (contractual):** `barcodes.fasta` is identical, or each
  difference is a better-identity hit under another spelling at the
  same locus. Explain every one (spec §4.3 panel-competition rule).
- **CDS feature counts** match the table in the Overview.
- **`null` score count** drops. Record it per fixture.
- Add an invariant to `tests/integration/assertions.sh` for every
  fixture: no two CDS features with the same `Name=` overlap on the same
  contig and strand. This holds for any genome, so it is not a
  fixture-tuned bound.

## 4. Spec updates

- spec/02-stages.md C5 and C8 rows: clustering keys on the canonical
  gene symbol, via the alias table. C5 receives the gene sets. C8
  writes `Name=`.
- spec/04-reference-data.md §4.3: panel FASTA headers keep the raw
  RefSeq label; the runtime canonicalises it.

## 5. Out of scope

- Rewriting panel headers to canonical names at build time. That would
  need a new bundle and would not fix older ones. Record it in Outcomes
  if the runtime approach turns out awkward.
- Weak second loci of the same gene (task 78).
- Alias-table additions. If a spelling is missing from the table, add it
  and record it, but adding aliases is not otherwise this task's work.

## 6. Checklist

- [x] §2.1 shared canonical key in `annotation_gff.py`; C5 and C8 use it
- [x] §2.2 gene sets staged into `EXTRACT_BARCODES`
- [x] §2.3 `Name=` written; C10 queries canonical
- [x] §2.4 map `alt_genes` checked
- [x] §3.1 unit tests; 100 % branch; flake8 clean
- [x] §3.2 stub passes
- [x] §3.3 integration before/after recorded; assertion added
      (offline C5/C8 replay in place of full runs, approved; see Outcomes)
- [x] §4 spec updated


## Outcomes

- **Shared key.** `normalise_gene_symbol`, `build_alias_index` and
  `canonicalise` now live in `bin/annotation_gff.py`; `annotate_summary`
  and `validate_barcodes` import them, and `collate.py` imports from
  `annotation_gff` rather than `annotate_summary`. `cluster_cds_by_gene`
  and `cluster_by_locus` take the alias index as a required argument.
- **`loci.json` names** are all in each target's `protein_coding` list,
  so no stop was needed.
- **C5 inputs.** `EXTRACT_BARCODES` takes `gene_sets` as a third staged
  path and passes `--gene-sets`; `--assembly-target` was already there.
  The stub block touches outputs only, so it is unchanged.
- **`Name=`.** C8 appends `;Name=<canonical>` to each winning miniprot
  mRNA line. `gene_symbol` already preferred `Name=`, so no change
  there. A name with no alias entry gets its normalised (uppercase) form.
- **Map (§2.4).** `organelle_map.cluster_loci` reads the gene through
  `gene_symbol`, so it sees the canonical name. No code change.
- **Verification: offline replay instead of full integration runs
  (approved by the user).** C5 and C8, old (`main`) and new code, were
  run on the saved `cds.gff`/`target.fasta` of the existing integration
  output (bundle `v2026.10_1`, `tests/integration/output/`) in the
  `neoformit/daff-wf5-scripts:test` image, with the pipeline's own
  arguments (`--genetic-codes 2,5`/`1`/`11`, `--partial-min-nt 100`,
  `--min-identity 60`). A first pass used only the selected table and
  `--partial-min-nt 0`; it was redone. The old-code replay reproduces
  the published `barcodes.fasta` byte-for-byte on all three fixtures,
  which validates the harness.

  | Fixture | miniprot features old | new |
  |---|---|---|
  | `INT-ANIMAL-01` | 37 | 15 |
  | `INT-PLANT-01-mt` | 48 | 41 |
  | `INT-PLANT-01-pt` | 91 | 91 |

  The plant_mt drop is 7, not the 6 the task table implies. The seven
  merged spellings are `ccmFc`, `ccmFn`, `mat-r`, `rpL16`, `rpL2`,
  `rpL5` and `orfB`; the last folds into `atp8` through the existing
  `atp8: [orfB]` alias, so it is a correct merge the table missed.
  Remaining same-name pairs (animal `ATP8`, `ND2`; plant_mt `nad1`,
  `rps14`) are at separate loci and belong to task 78.
- **Barcodes.** Identical for plant_mt and plant_pt. For animal_mt one
  differs: `ND1_contig_10_8886_9815` becomes `ND1_contig_10_8915_9815`.
  The old winner was `NC_035311.1_ND1` at identity 0.8173, the new is
  `NC_063091.1_nad1` at 0.8510 at the same locus: a better-identity hit
  under another spelling (spec §4.3 panel-competition rule).
- **`null` scores.** Counted as features whose gene symbol has no
  `proteins/<target>/<gene>.faa` in the bundle. Old code: 22 / 7 / 0
  (animal / plant_mt / plant_pt), exactly the published `null` counts,
  so every published `null` was a spelling miss. New code: 0 / 0 / 0.
  A genuine blastp no-hit can still give `null`; none is expected here.
- **Assertion.** `tests/integration/assertions.sh` has a same-`Name=`
  overlap check over all fixtures with an annotation GFF. Passes on the
  new outputs; fails on a hand-built overlapping GFF.
- **Not exercised: MITOS2 cross-check and rescue.** Raw MITOS2 output
  is not published, so they were not replayed. `agreed` needs any
  overlap with any same-gene winner, and rescue is blocked by overlap
  with any winner; the dropped hits sit at near-identical coordinates
  to the kept winner, so neither outcome should move. The published
  animal cross-check has 13 agreed, 0 conflicts. The next nightly
  integration run settles this.
- **Stub:** passes under `NXF_VER=25.04.0` (CI's version). The default
  local Nextflow 26.04.6 fails to parse `nextflow.config` line 20,
  unrelated to this task.
