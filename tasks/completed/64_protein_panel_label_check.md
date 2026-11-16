# Task 64 — Protein panel: catch mislabelled RefSeq records at build time

**Phase:** P4b (plant annotation arms). The panel check applies to all
three origins. Rolled out of task 32_research_plastid_noncds.md §7.5.

**Status:** reopened 2026-11-16 for the §7 follow-up; §1–§6 done
(bundle `v2026.10_1`). **No preconditions.** Independent of task
63_cds_locus_clustering.md and task 65_plastid_noncds_barrnap.md.
Should land before task 66_plastid_map_structure.md, whose visual
check would otherwise draw the phantom genes described below.

## Overview

The protein panel (`refs/<ver>/proteins/<origin>/<gene>.faa`, spec
§4.3) is what miniprot aligns against the assembly to find every
protein-coding gene. It is built from the CDS translations in RefSeq
organelle GenBank records. Each sequence's gene name is taken as-is
from the record's `/gene` qualifier, and nothing checks it.

Some RefSeq records are mislabelled. Two are confirmed in the current
`plant_pt` panel:

| Panel entry | Labelled as | Actually | Evidence |
|---|---|---|---|
| `NC_034951.1_ycf3` (*Solanum berthaultii*) | `ycf3` | `clpP` | 198 aa (ycf3 is ~168, clpP ~196). Starts `MPIGVPKV…`, the clpP N-terminus, not `MPRSRING…` like every other `ycf3`. Aligns exon-for-exon to the fixture's `clpP` locus. |
| `NC_058879.1_cemA` (*Camellia gigantocarpa*) | `cemA` | `petA` | 320 aa (cemA ~230, petA ~320). Starts `MQTRNTFSWIKEQ…`, matching `petA` (*S. lycopersicum* `MQTRNAFSWLKKQ…`). Calls a second "`cemA`" at the fixture's `petA` locus. |

A mislabelled record puts a **phantom gene** in the annotation: a
second, wrongly named feature on top of a real gene. The CDS merge
clusters by gene name, so it can't notice, and the organelle map
draws both. A mislabel on a barcode gene would be worse: a barcode
called from the wrong locus would go to Taxodactyl under the wrong
name. That is exactly the "subtly wrong answer that ships as result"
that rule 18 forbids.

The fix belongs in the panel build, where the bad data comes in. Each
candidate representative is compared with the others. One that looks
more like a different gene than like the gene it claims to be is
excluded, and the exclusion is recorded. A new reference bundle,
`v2026.10`, ships the cleaned panel.

## 1. Constraints

- **Principle 10.** The bundle is immutable and versioned. The fix is
  a new bundle (`v2026.10`, refs/VERSIONING.md), never an edit to
  `v2026.09_1`. Every exclusion goes in `proteins/provenance.json`
  and from there into `manifest.json`.
- **Rule 18.** Exclusions are recorded, never silent. A gene left
  below the ≥3-candidate floor by exclusions drops out of the panel
  the way thin genes already do (spec §4.3), and that is recorded
  too.
- **Rule 12/19.** The pairwise comparison runs in a container already
  pinned for this project (the BLAST 2.17.0 image used by
  `BLAST_VALIDATE` and `scripts/refdata/build_validate.sh`). No new
  image, and no new Python dependency in `build_proteins.py`, which
  stays stdlib-only and host-side.
- **Deterministic.** The same RefSeq release and arguments give the
  same panel. Representative selection (task 48's breadth-first
  traversal) stays deterministic once flagged accessions are removed
  from the candidate pool.
- **Panel-competition check (spec §4.3).** Any panel change must not
  lose or degrade a barcode locus on any fixture.

## 2. Scope

### 2.1 The label check

Run once per origin, over the **selected** representatives of every
gene. That is ~800 sequences for `plant_pt`, ~400 for `plant_mt`, and
~14,300 for `animal_mt` (task 48: 1,100 per gene × 13).

1. Concatenate the origin's selected representatives, each tagged
   with its labelled gene.
2. Run an all-vs-all `blastp` inside the BLAST image (`-outfmt 6` with
   `bitscore`). Self-hits are ignored.
3. For each representative, find the best bitscore to any *other*
   representative of its **own** gene (`own`) and the best bitscore to
   a representative of any **other** gene (`other`, plus which gene).
4. **Flag** it when `other > own`, or when it has no own-gene hit at
   all and does have an other-gene hit.
5. Remove flagged accessions from that gene's candidate pool and
   **re-run selection**, so the budget is refilled from the next
   candidates in traversal order. Re-check the replacements. Repeat
   until a pass flags nothing. Cap the iterations (3 is plenty) and
   fail the build loudly if the cap is reached.

A representative with no hits at all to its own gene and none to any
other gene is not flagged. That is a divergent but plausible sequence,
not evidence of a mislabel. Count these in provenance.

**Genuine paralogs.** Some organelle genes are homologous to each
other: `psaA`/`psaB`, `psbC`/`psbD`, and `nad`/`ndh` subunits across
targets (cross-target pairs don't matter, since the check runs per
origin). A real `psaA` should still score higher against other `psaA`
than against `psaB`. If the check flags many members of a paralogous
pair rather than isolated outliers, stop and report. Do not loosen
the rule to make the count go away.

### 2.2 Where it runs

`build_proteins.py full` currently selects and writes the panel in one
step (spec §4.3, task 48). Split it so the check fits in between,
without moving BLAST into a stdlib script:

```
build_proteins.py full --emit-selection sel.json   # select, write nothing final
docker run blast ... all-vs-all → hits.tsv          # inside the pinned BLAST image
build_proteins.py label-check sel.json hits.tsv     # flag; if any, write exclusions
    → re-run select excluding flagged; loop until clean
build_proteins.py full --exclude exclusions.json    # final write + provenance
```

That's a sketch. Any shape works that keeps BLAST in the container,
the selection and flagging logic in tested stdlib Python, and the loop
deterministic. Document the exact build sequence in the module
docstring and in spec §4.3, since there is no orchestration script
for this build today (it is run by hand, per task 48).

### 2.3 Provenance

`proteins/provenance.json` gains, per origin, a `label_check` block:

```
"label_check": {
  "method": "all-vs-all blastp 2.17.0 within origin; flag if best other-gene bitscore > best own-gene bitscore",
  "iterations": 2,
  "excluded": [
    {"accession": "NC_034951.1", "labelled_gene": "ycf3",
     "best_other_gene": "clpP", "own_bitscore": 41.2, "other_bitscore": 389.0},
    ...
  ],
  "no_hits": 3
}
```

The bitscore values above are made up. `build_manifest.py` folds the
block into `manifest.json` the same way it folds the existing strata
block.

### 2.4 Bundle `v2026.10`

Follow the procedure task 48 used for `v2026.09_1` (its Outcomes
record each step):

- Rebuild `proteins/` only. Copy `recruit/`, `validate/` and
  `annotate/` from `v2026.09_1` unchanged, and say in the manifest
  that they were carried over.
- Write `scripts/refs-v2026.10.sha256`.
- Bump the bundle version in `conf/integration.config`,
  `.github/workflows/integration.yml`, and the usage examples in
  `deploy/azure/run-wf5-azure.sh` and `scripts/publish_refs_extracted.sh`.
- **Uploading to Azure** (`daffstandard/refdata-wf5/v2026.10/`, spec
  §4a) publishes the bundle. **Confirm with the user before
  uploading.** Then verify with `bash scripts/fetch_refs.sh v2026.10`
  on a clean scratch checkout.
- Do not retire `v2026.09_1` from Azure while any branch references
  it (refs/VERSIONING.md).

## 3. Testing

### 3.1 Unit tests (`scripts/tests/test_build_proteins.py`)

Keep the existing coverage level. Add tests with small hand-written
hit tables. No BLAST in the unit tests: the boundary is the hits file
(task 27).

- A representative whose best hit is another gene is flagged, with
  the other gene and both scores recorded.
- A representative whose own-gene and other-gene scores are equal is
  **not** flagged. The rule is strict `>`. Test it.
- No own-gene hits plus an other-gene hit is flagged. No hits at all
  is counted, not flagged.
- Self-hits are ignored.
- After exclusion, re-selection refills the budget from the next
  candidate. The replacement is the one the traversal would have
  picked next, and the result does not depend on input order.
- A gene pushed below the minimum by exclusions is dropped and
  recorded.
- The loop stops when a pass is clean, and fails at the iteration
  cap.
- The `label_check` provenance block has the expected shape and is
  folded into the manifest (`build_manifest.py` test, if one exists;
  add one if not).

### 3.2 Build-level acceptance

- **Both known mislabels are excluded:** `NC_034951.1` from `ycf3`
  and `NC_058879.1` from `cemA`.
- List every other exclusion, per origin, in Outcomes. For each, give
  the labelled and inferred gene and a one-line sanity check (length,
  N-terminus, or source record). If the list for any origin is longer
  than ~2 % of its representatives, stop and review before shipping.
  That many would point at a flaw in the rule, not at RefSeq.

### 3.3 Integration and panel competition

Run `-profile integration` on `v2026.09_1` and on `v2026.10`. Record:

- **Barcodes (contractual):** per fixture, every barcode locus still
  passes with the same coordinates, or a shift is explained by
  improved identity and coverage (spec §4.3 panel-competition rule).
- **`INT-PLANT-01-pt` annotation:** exactly one `ycf3` and one `cemA`
  feature (today two each). No other gene's copy count changes unless
  explained.
- **`INT-ANIMAL-01`:** annotation unchanged unless exclusions touched
  `animal_mt`. If they did, explain every difference.

Extend `tests/integration/expected/plant_pt/annotation_bounds.json`
(created by task 63. If task 63 hasn't landed, create it in the same
shape) with a `single_copy_genes` list: genes that must appear
**exactly once**, `ycf3` and `cemA`. Assert it in
`tests/integration/assertions.sh`. Both are single-copy LSC genes in
land-plant plastomes, so this is biology, not a fixture-tuned bound.

### 3.4 Stub run

Unaffected (the stub profile does not read the panel). Confirm it
passes.

## 4. Spec updates

- spec/04-reference-data.md §4.3: add a "Label check" bullet after
  "Per-gene curation" with the rule, where it runs, and the recorded
  provenance. Add the label check to the "Version pinning" list.
- spec/04-reference-data.md §4.4 and any bundle-version references:
  `v2026.10`.

## 5. Out of scope

- A runtime guard against two gene names on one locus (see task 63
  §2.4).
- Re-tuning panel breadth or strata (task 48, spec §9 item 11).
- Alias-table changes in `assets/organelle_gene_sets.json`, unless a
  flagged record turns out to be a legitimate alias rather than a
  mislabel. Record it if so.

## 6. Checklist

- [x] §2.1–2.2 label check implemented and loop deterministic
- [x] §2.3 provenance block written and folded into manifest
- [x] §3.1 unit tests; flake8 clean
- [x] §3.2 both known mislabels excluded; full exclusion list reviewed
- [x] §2.4 `v2026.10_1` built, checksummed; versions bumped
- [x] §2.4 upload confirmed with user, uploaded, fetch verified
- [x] §3.3 before/after recorded; no barcode lost or degraded;
      `single_copy_genes` asserted
- [x] §4 spec updated
- [x] Outcomes section written

## 7. Follow-up: records that match nothing, and the task 64 todo items

Added 2026-11-16, after task 63 surveyed duplicate genes across the
fixtures.

### 7.1 Problem: a "no hits" record is not always a divergent gene

§2.1 keeps a representative that has no BLAST hit to any other
representative, own gene or otherwise ("divergent but plausible"). One
such record still puts phantom genes into `INT-PLANT-01-pt` on
`v2026.10_1`:

- **`NC_064985.1_rpl32`** (*Tillandsia cyanea*), 62 aa,
  `MKSFQRFSLTLSVSTNNSKYLDFFRTGPSQIAMIRSTSFYTTLFRKPKDSIVWICKIQDFQS`.
  Every other `rpl32` in the panel starts `MAVPKKR…`, and this record
  has no similarity to them. A `blastp` against the whole `plant_pt`
  panel (`-evalue 1e-3`) hits only itself, so the label check counted
  it in `no_hits` and kept it.
- Miniprot aligns it at **identity 0.97** to both inverted-repeat
  copies: + 97,798–97,972 and − 143,298–143,472 (a secondary
  alignment, `Rank=2`). That is inside the region the `rps12` hit
  covers (97,376–98,196) and next to `rps7`, where no `rpl32` exists.
  It is most likely a translation of non-coding or out-of-frame
  sequence that the source record annotated as `rpl32`.
- The real `rpl32` is a single SSC copy at − 126,608–126,759, identity
  **0.92: lower than the phantoms.** No identity rule could remove the
  phantoms without removing the real gene first. Only the panel can
  fix this.
- The fixture therefore shows three `rpl32` features. Task 64 already
  took this from five to three by removing `NC_040106.1` (really
  `rpl23`).

The `no_hits` counts on `v2026.10_1` are `plant_pt` 4, `plant_mt` 5,
`animal_mt` 100. They are counted but not listed, so nobody can review
them today.

### 7.2 Rule change

1. **List, don't just count.** Record every no-hit representative in
   the `label_check` provenance block with origin, gene, accession,
   length and the gene's median length.
2. **Review before choosing a rule.** Before changing what gets
   flagged, put the full no-hit list in Outcomes, with a one-line
   sanity check per record (length against the median, N-terminus
   against the gene's usual start), and **stop and report to the user.**
   `animal_mt`'s 100 are expected to be mostly real, fast-evolving
   short genes (`ATP8`, `ND6`, `ND4L`), and a blanket rule would
   remove them.
3. **Starting proposal**, to confirm or replace after review: flag a
   representative with **no own-gene hit** when the other
   representatives of its gene *do* hit each other. Then the gene is
   detectable by BLAST in this origin, so a record that matches none of
   its peers is evidence against its label. A gene whose peers also
   fail to hit each other (too short or too divergent) is left alone.
   The §3.2 stop rule still applies: more than ~2 % of an origin's
   representatives flagged means the rule is wrong, not RefSeq.

### 7.3 Items carried from tasks/todo.md ("From task 64")

- **Victims.** §2.1 flags every record whose best hit is another gene
  in a single pass. A real gene (true `petA`) is flagged when a
  mislabelled peer (a `petA` labelled `cemA`) scores higher against it
  than its own peers do. Flag only the worst offender per mutual-best
  pair (lowest own-gene score first), re-check, and repeat, so victims
  survive. Four of `v2026.10_1`'s nine `plant_pt` exclusions were
  victims.
- **Exclude by (accession, translation), not by accession.** One RefSeq
  accession can carry a correct and a mislabelled record for the same
  gene (`NC_034951.1`: `ycf3` 169 aa beside the 198 aa `clpP`).
  Excluding the accession removes the correct one too.
- **Verify `NC_007886.1` `mttB`**, flagged as `atp8`-like in
  `plant_mt` but never independently checked.

### 7.4 Bundle

A new `proteins/` build and bundle, named per refs/VERSIONING.md (the
next free name after `v2026.10_1`), following §2.4. **Confirm with the
user before uploading.**

### 7.5 Tests

- Unit (`scripts/tests/test_build_proteins.py`):
  - No-hit records are listed with the §7.2 fields.
  - The §7.2 rule, as agreed: no own-gene hit and peers that hit each
    other gives a flag; peers with no mutual hits gives no flag.
  - Victims: in a mislabelled/real mutual-best pair only the
    mislabelled record is flagged, and the real one survives the
    re-check.
  - Exclusion by (accession, translation): the correct sibling record
    stays selectable.
- Integration (`v2026.10_1` against the new bundle):
  - Barcodes unchanged on all three fixtures (spec §4.3).
  - `INT-PLANT-01-pt`: `rpl32` 3 → 1, the SSC copy at 126,608–126,759.
  - Add `rpl32` to `single_copy_genes` in
    `tests/integration/expected/plant_pt/annotation_bounds.json`. In
    this plastome it is an SSC gene, between the two IRs, so this is
    biology.
  - The task 64 victims (`NC_020019.1`, `NC_022264.1`, `NC_061388.1`,
    `NC_029371.1`) are back in the candidate pool. Record whether
    they are re-selected.
- Remove the "From task 64" section from tasks/todo.md once these are
  done.

### 7.6 Checklist

- [x] §7.2 no-hit records listed in provenance
- [x] §7.2 no-hit review in Outcomes; rule agreed with user
- [x] §7.2 agreed rule implemented
- [x] §7.3 victims fix; (accession, translation) exclusion; `NC_007886.1` verified
- [x] §7.5 unit tests; flake8 clean
- [x] §7.4 bundle built, checksummed, versions bumped; upload confirmed and verified
- [x] §7.5 integration recorded; `rpl32` single-copy asserted
- [x] spec/04-reference-data.md §4.3 label-check bullet updated; todo section removed

## Outcomes

**Status: complete.**
Work was done in git worktree `../wf5-task64` (branch
`task-64-label-check`) because another session was editing the main
tree (task 76).

### Deviations (approved)

- **Bundle name `v2026.10_1`, not `v2026.10`.** Task 68 had already
  published `v2026.10` (masked `animal_mt` recruit panel). Per
  refs/VERSIONING.md the new bundle is `v2026.10_1`, with `recruit/`,
  `validate/`, `annotate/` carried over from `v2026.10` (not
  `v2026.09_1`), so task 68's masking is kept. Only `proteins/` is
  rebuilt. Version references bumped in `conf/integration.config`,
  `.github/workflows/integration.yml`, `deploy/azure/run-wf5-azure.sh`,
  `scripts/publish_refs_extracted.sh`, `docs/azure/README.md`. Fixture
  version stays `v2026.10`. Checksum: `scripts/refs-v2026.10_1.sha256`.
  The manifest `getorganelle` release field is carried over as `0.0.1`.

### Implementation

- `build_proteins.py full` gains `--emit-selection DIR` and
  `--exclude EXCLUSIONS_JSON`; new `label_check` mode (exit 0 clean,
  2 flagged, 1 at the pass cap). `scripts/refdata/build_proteins_checked.sh`
  runs the loop (BLAST in the pinned 2.17.0 image, `-evalue 1e-3
  -max_target_seqs 500`). Sequence documented in the module docstring
  and spec §4.3.
- Exclusions are keyed on (origin, gene, accession), as the brief says.
- A gene dropped by exclusions is recorded in `dropped_genes`; none
  were dropped in this build. A gene already thin before exclusions
  still fails the build, as before.
- Tests: 11 new in `test_build_proteins.py`, 1 in new
  `test_build_manifest.py`; full suite 100 % branch coverage on `bin/`;
  flake8 clean.

### Build (RefSeq release 237, regenerated from the release gbff)

CDS counts match task 48 (1,309,988 plastid; 25,978 plant_mt; 205,087
animal_mt). Passes to clean: `animal_mt` 2, `plant_mt` 2, `plant_pt` 3.
No-hit representatives (counted, not flagged): animal_mt 100, plant_mt
5, plant_pt 4. Exclusions: plant_pt 9 / 800 (1.1 %), plant_mt 1 / 410,
animal_mt 1 / 14,300 — all under the 2 % review threshold.

| Origin | Accession | Labelled → inferred | Check |
|---|---|---|---|
| plant_pt | NC_034951.1 | ycf3 → clpP | 198 aa `MPIGVPKV…` (known mislabel) |
| plant_pt | NC_058879.1 | cemA → petA | 320 aa `MQTRNTFS…` (known mislabel) |
| plant_pt | NC_058880.1 | cemA → petA | same 320 aa petA-like record, Camellia semiserrata |
| plant_pt | NC_040106.1 | rpl32 → rpl23 | 93 aa `MDGIKYAV…`, identical to NC_029371.1 rpl23 |
| plant_pt | NC_058854.1 | rps19 → rpl2 | 159 aa vs median 92 (the 49 aa record is also present) |
| plant_pt | NC_020019.1, NC_022264.1 | petA → cemA | **false positives, see below** |
| plant_pt | NC_061388.1 | clpP → ycf3 | **false positive, see below** |
| plant_pt | NC_029371.1 | rpl23 → rpl32 | **false positive, see below** |
| plant_mt | NC_007886.1 | mttB → atp8 | not independently verified; phantom `orfB` at contig_6 removed from the INT-PLANT-01-mt annotation |
| animal_mt | NC_070094.1 | ATP8 → COX2 | 74 aa vs median 54; best hit COX2 (bitscore 70.9) |

**Victims.** Four exclusions are real genes flagged only because a
genuinely mislabelled representative scored higher against them than
their own-gene peers did (e.g. true `petA` scores 629 against other
petA but 649 against the mislabelled `cemA`, which is itself a petA).
The rule as specified flags every such record in the same pass, so
the mislabelled record and its victims go together. Cost: a good
representative is swapped for the next candidate in traversal order.
The provenance "excluded" lists therefore overstate mislabels by about
4. No paralog-pair mass flagging occurred (psaA/psaB etc. unflagged).

**Accession-level removal drops the real record too.** NC_034951.1 and
NC_058879.1/NC_058880.1 each carry both a correct and a mislabelled
record for the same gene (ycf3 169 aa + 198 aa; cemA 231 aa + 320 aa).
Removing the accession removes both. Dedup keeps the longest
translation, so the mislabelled one was the one selected. Follow-ups
are in tasks/todo.md.

### Integration, `v2026.10` vs `v2026.10_1` (`NXF_VER=25.04.0`, both 69/69 tasks)

- **Barcodes:** `barcodes.fasta` byte-identical for INT-ANIMAL-01,
  INT-PLANT-01-pt and INT-PLANT-01-mt. No locus lost, no coordinate
  moved.
- **INT-PLANT-01-pt:** `ycf3` 2 → 1, `cemA` 2 → 1. Other changes, all
  explained: `rpl32` 5 → 3 (two phantom copies from NC_040106.1, which
  is really rpl23, removed at 109594–109875 and 131395–131676); the
  surviving ycf3 hit is now NC_035724.1 rather than NC_031207.1 at the
  same 43913–45910 span (identity 0.9762 → 0.9765).
- **INT-ANIMAL-01:** annotation unchanged.
- **INT-PLANT-01-mt:** one `orfB` feature (NC_007886.1, identity 0.748)
  removed.
- `single_copy_genes: ["ycf3", "cemA"]` added to
  `tests/integration/expected/plant_pt/annotation_bounds.json` and
  asserted in `assertions.sh`: passes on `v2026.10_1`, fails on
  `v2026.10`; no other failures on the new output.
- Stub run passes.

### Upload

2026-10-21: user confirmed. `refdata-wf5/v2026.10_1/refs.tar.gz` and
the extracted bundle were published (`publish_refs_extracted.sh`
listing complete against the manifest). `bash scripts/fetch_refs.sh
v2026.10_1` on a clean scratch directory passed the SHA256 check and
manifest completeness check, and the fetched `proteins/` is identical
to the local build. `v2026.09_1` is left on Azure (still referenced
by branches).

## Outcomes — §7 follow-up

Worktree `.claude/worktrees/task-64b`, branch `task-64-no-hit-followup`.
`label_check` now lists each no-hit representative in provenance
(`accession`, `gene`, `length`, `gene_median_length`), not just a count.

### No-hit review (shipped `v2026.10_1` panel, all-vs-all blastp 2.17.0, `-evalue 1e-3`)

Counts reproduce the earlier build: plant_pt 4, plant_mt 5, animal_mt 100.
"Peers hit" = how many of the gene's representatives have at least one
own-gene hit.

| Origin | Gene | Accession | Len | Median | N-term | Peers hit | Check |
|---|---|---|---|---|---|---|---|
| plant_pt | psbJ | NC_081702.1 | 50 | 40.0 | `MEESRVNGRYYW…` |9/10 | Not psbJ: lacks the conserved `MADTTGRIPLW…` start shared by every peer |
| plant_pt | rpl32 | NC_046059.1 | 88 | 56.5 | `MKNLHILYIEKF…` |8/10 | Not rpl32: no `MAVPKKR…` start, 1.6× median length |
| plant_pt | rpl32 | NC_064985.1 | 62 | 56.5 | `MKSFQRFSLTLS…` |8/10 | Not rpl32: the §7.1 phantom |
| plant_pt | rpl36 | NC_043922.1 | 38 | 37.0 | `MSRIGTNHYNSS…` |9/10 | Not rpl36: lacks the `MKIRASVRKICEKC…` Cys motif every peer carries |
| plant_mt | atp4 | NC_041082.1 | 103 | 192.0 | `MSLNLTIYYIIA…` |9/10 | Ulva compressa; atp4 is poorly conserved, half median length. Unclear |
| plant_mt | rpl5 | NC_040163.1 | 218 | 186 | `MQYQKCIDQQIL…` |8/9 | Ulva expansa; no peer motif found. Unclear, possibly divergent algal rpl5 |
| plant_mt | rps10 | NC_040163.1 | 300 | 125.0 | `MLIKKQHNKNDI…` |9/10 | Ulva expansa; **likely real**: C-terminal `VLRSPFVFKKTREQF` matches peers' `VLRSPHIDKKSREQF`; long N-terminal extension |
| plant_mt | rps14 | NC_029182.1 | 120 | 100.0 | `MQDASGMIGRTE…` |9/10 | Brassica nigra; **likely not rps14**: rps14 is a pseudogene in Brassicaceae mt, and the record has no `KLPRNSS` peer motif |
| plant_mt | rps4 | NC_065202.1 | 256 | 338.5 | `MTSNSKKLNNTK…` |9/10 | Ulva meridionalis; no peer motif found. Unclear, possibly divergent algal rps4 |

animal_mt (100): by gene ATP8 63, ND6 12, ND4L 11, atp8 6, nad4L 2, and
one each ATP6, COX3, nad3, nad6, ND3, ND4. The 63 ATP8 records are
overwhelmingly 31–41 aa against a median of 52 and start `MP…` (the
usual ATP8 start), consistent with real short, fast-evolving ATP8. The
full list is regenerated by the build into provenance.

**Rule review.** The user first chose option 2: apply the §7.2 proposal
to `plant_pt` and `plant_mt` only, and leave `animal_mt`
listed but unflagged, because its short, fast-evolving genes (ATP8 1008/1072
peers hit) would lose about 90 real records. A follow-up review found
that all four `plant_pt` no-hits are mislabels. In `plant_mt`, though,
three of the five are divergent *Ulva* (chlorophyte) records, and at
least one (`rps10`) looks real.

**Rule agreed (2026-11-16): option 2 for `plant_pt` only.** `plant_mt`
may not be used, so its no-hits stay listed but unflagged, like
`animal_mt`'s. `--flag-no-hits ORIGIN` turns the rule on per origin, and
`build_proteins_checked.sh` passes `plant_pt`. A gene counts as
detectable when at least two of its *other* representatives have an
own-gene hit.

### §7.3 implementation

- **Victims.** Within one `label_check` pass, suspects are linked
  through their best other-gene hit. Each round flags the lowest
  own-gene scorer of each linked group, then rescores from the same
  hits without the flagged records, until a round finds no suspects.
  No extra BLAST pass is needed. Limitation: if two mislabels from
  *different* genera hit each other more strongly than their victims
  hit their own peers, the victims have the lower own score and are
  flagged instead. That is no worse than the old behaviour. Per-genus
  selection means two copies from the same genus (the Camellia
  `NC_058879.1`/`NC_058880.1` pair) are never selected together, so the
  known case is safe.
- **Exclusion key.** Exclusions are keyed on (accession, translation
  MD5), and each entry records `translation_md5`, `length` and `reason`
  (`other_gene` or `no_hit`). The filter runs before per-accession
  dedup, so a correct sibling record stays selectable.
- **Check against the shipped panel** (`v2026.10_1` hits, new code):
  `plant_pt` flags exactly the four no-hit records above. `plant_mt`
  and `animal_mt` flag nothing. `animal_mt` takes 7 s and peaks at
  about 830 MB.
- **`NC_007886.1` (*Oryza sativa* indica mt) verified: an alias-table
  error, not a RefSeq mislabel.** The record's `/gene` is `orfB`, which
  `assets/organelle_gene_sets.json` maps to `mttB`. In plant
  mitochondria `orfB` is the old name for **`atp8`** (`mttB`'s old names
  are `orfX`/`ymf16`/`tatC`), so the label check was right to call it
  `atp8`-like. **Approved fix:** the alias moves to `"atp8": ["orfB"]`.
  `plant_mt` is carried over in this bundle, so the fix takes effect at
  the next `plant_mt` rebuild. The carried panel has no `orfB` records,
  so there is no runtime change now (`annotate_summary.py` reads the
  same alias table).

### Deviations (approved 2026-11-16)

- **Bundle `v2026.11`, `plant_pt` only rebuilt, on RefSeq 238.**
  Release 237 is no longer served and no local copy existed. Only
  `proteins/plant_pt` was rebuilt. `proteins/animal_mt` and
  `proteins/plant_mt` were copied from `v2026.10_1` with the new
  `build_proteins.py carry_over` mode, which records them in provenance
  under `carried_over` (source bundle, RefSeq 237). `recruit/`,
  `validate/` and `annotate/` were copied unchanged, and the manifest now
  records that in a top-level `carried_over` block
  (`build_manifest.py --carried-over`). `v2026.10_1`'s manifest never
  recorded its carry-over, even though the brief asked for it. The
  plastid gbff gave the same 1,309,988 CDS records as release 237. The
  only content change from 238 is one organism rename (*Tillandsia
  pseudo-floribunda* → *pseudofloribunda* in `ycf1.faa`).
- **Pass cap raised from 3 to 8.** Five *Allium* plastomes carry the
  same mis-annotated 38 aa `rpl36` (`MSRIGTNHYNSS…`); the other 104 carry
  the real 37 aa protein. One-per-genus selection prefers the longest
  translation, so each pass picks the next bad record. The build reached
  the old cap of 3 and was clean at pass 6.

### Build (`v2026.11`, `plant_pt`)

Command: `build_proteins_checked.sh` with `--cds-jsonl plant_pt=…
--refseq-release 238 --min-per-locus 5 --max-per-locus 10`. Clean in 6
passes. 12 exclusions out of 800 representatives (1.5 %, under the 2 %
review threshold). No unflagged no-hits remain, and no genes were dropped.

| Pass | Accession | Labelled → reason / inferred | Note |
|---|---|---|---|
| 1 | NC_034951.1 | ycf3 → clpP | known mislabel; only the 198 aa record is excluded now |
| 1 | NC_058879.1 | cemA → petA | known mislabel |
| 1 | NC_040106.1 | rpl32 → rpl23 | as before |
| 1 | NC_058854.1 | rps19 → rpl2 | as before |
| 1 | NC_064985.1 | rpl32, no hit | §7.1 phantom |
| 1 | NC_046059.1 | rpl32, no hit | not rpl32 (see review) |
| 1 | NC_081702.1 | psbJ, no hit | not psbJ |
| 1 | NC_043922.1 | rpl36, no hit | *Allium* mis-annotation |
| 2 | NC_058880.1 | cemA → petA | second Camellia copy, as before |
| 2–5 | NC_070336.1, NC_080284.1, NC_080285.1, NC_080286.1 | rpl36, no hit | the same *Allium* mis-annotation |

**Victims.** None were flagged. Panel diff against `v2026.10_1`
`plant_pt` (all 80 genes and 800 representatives):

- `petA`: NC_022459.1 → **NC_020019.1** (victim restored)
- `clpP`: NC_062508.1 → **NC_061388.1** (victim restored)
- `rpl23`: NC_030331.1 → **NC_029371.1** (victim restored)
- `psbJ`: NC_081702.1 → NC_065171.1
- `rpl32`: NC_046059.1 → NC_024813.1 (*Allium cepa*, `MAVPKKR…`)
- `rpl36`: NC_043922.1 → NC_024813.1 (*Allium cepa*, real `MKIRASVRK…`)

The fourth victim, NC_022264.1, is a Camellia `petA`. NC_020019.1 (also
Camellia) is selected for that genus slot instead, so it is back in the
pool but not picked. NC_034951.1's correct 169 aa `ycf3` is likewise
selectable again. The *Solanum* slot goes to NC_035724.1, as in
`v2026.10_1`, because selection is per genus and the traversal order
chooses that record.

Checksum: `scripts/refs-v2026.11.sha256`. Version references bumped in
`conf/integration.config`, `.github/workflows/integration.yml`,
`deploy/azure/run-wf5-azure.sh`, `scripts/publish_refs_extracted.sh`
and `docs/azure/README.md`.

### Integration, `v2026.10_1` vs `v2026.11` (`NXF_VER=25.04.0`)

Both runs exited 0, and `tests/integration/assertions.sh` passes on the
`v2026.11` output, including the new `rpl32` single-copy assertion.

- **Barcodes:** `barcodes.fasta` is byte-identical on INT-ANIMAL-01,
  INT-PLANT-01-pt and INT-PLANT-01-mt.
- **INT-ANIMAL-01, INT-PLANT-01-mt:** GFF feature sets are unchanged.
- **INT-PLANT-01-pt:** 101 → 99 CDS. The two spurious `rpl32` copies at
  97,798–97,972 and 143,298–143,472 are gone. Both were frameshifted,
  66 % coverage hits on the NC_064985.1 phantom. The SSC copy at
  126,608–126,759 (NC_039610.1) remains. `ycf3` and `cemA` stay single
  copy. Every other feature differs only in its renumbered mRNA ID.

The stub run (`-profile stub -stub-run`) passes.

### Upload (`v2026.11`)

2026-11-17: the user confirmed. `refdata-wf5/v2026.11/refs.tar.gz` was
uploaded, and `publish_refs_extracted.sh v2026.11` published the
extracted bundle; its listing is complete against the manifest. Running
`bash scripts/fetch_refs.sh v2026.11` in a clean `git archive` checkout
passed the SHA256 and manifest completeness checks. The fetched bundle
is identical to the local build (`diff -r`).
