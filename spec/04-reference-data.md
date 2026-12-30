## 4. Reference data

Target-keyed reference bundle, versioned and configurable via
`params.organelle_refs` (bundle root; per-target `.mmi` indices live
inside):

| Assembly target | Organelle ref (recruit/bin) | Protein panel (miniprot) | Barcode selector |
|---|---|---|---|
| `plant_pt` | GetOrganelleDB `embplant_pt` (plastid) | ~79 plastid PCGs | rbcL, matK, ndhF, atpB, psbA, rpoB |
| `plant_mt` | RefSeq Viridiplantae mitochondrion, plastid-masked ([§4.1a](#41a-plant_mt-a-plastid-masked-refseq-panel)) | ~40 plant mt PCGs | cox1, cob, nad1, atp1, matR |
| `animal_mt` | GetOrganelleDB `animal_mt` (metazoan mitogenome), repeat-masked ([§4.1b](#41b-animal_mt-a-repeat-masked-seed-panel)) | 13 metazoan mt PCGs | COX1, CYTB, COX2, COX3, ND1, ATP6 |

The last two columns are **different things** and [§4.3](#43-protein-panel-and-barcode-selector)
explains why keeping them apart matters: the panel is what miniprot aligns,
the selector is which of those genes count as barcodes. Selector content is
**not authoritative here** — it is parsed at runtime from
[`assets/loci.json`](../assets/loci.json) ([brief.md §3.7](brief.md)); the
table shows representative loci only.

### 4.1 Setup task: source reference panel from GetOrganelle

Decision: bootstrap the per-target organelle references from
[GetOrganelleDB](https://github.com/Kinggerm/GetOrganelleDB) (the reference
library shipped with the GetOrganelle assembler). The libraries are already
target-partitioned and curated for organelle recruitment. We reuse them as
recruitment references without using GetOrganelle as the assembler.

**Mapping from GetOrganelle libraries to our assembly targets:**

| Assembly target | GetOrganelle library | Notes |
|---|---|---|
| `plant_pt` | `embplant_pt` | Plastid. Use `other_pt` in addition if non-embryophyte plant lineages need coverage. |
| `plant_mt` | ~~`embplant_mt`~~ | **Superseded — see [§4.1a](#41a-plant_mt-a-plastid-masked-refseq-panel).** GetOrganelleDB ships exactly one plant-mitochondrion seed, which is too thin for the three jobs we ask a panel to do. |
| `animal_mt` | `animal_mt` | Metazoan mitogenome. Repeat-masked at build time — see [§4.1b](#41b-animal_mt-a-repeat-masked-seed-panel). |

**Setup procedure (one-off, scripted, versioned):**

1. Fetch a pinned [GetOrganelleDB release](https://github.com/Kinggerm/GetOrganelleDB/releases) tarball; record the release tag in `params.organelle_refs.version`.
2. Extract per-library FASTA files.
3. Copy each library FASTA to `<target>.fa` — **no concatenation across targets** ([spec §1a](01-pipeline-flow.md#1a-engineering-constraints)); each `assembly_target` recruits against its own index.
4. Build minimap2 indices: `minimap2 -d <target>.mmi <target>.fa` for each of `plant_pt`, `plant_mt`, `animal_mt`.
5. Stage indices + source manifests under a versioned directory (e.g. `refs/v2026.06/recruit/`); point `params.organelle_refs` at that directory.
6. Record source URLs, release tags, and SHA256 digests in a `manifest.json` alongside the indices. Emit the manifest version into per-run metadata output ([brief.md §5](brief.md)).

**Re-evaluated after P1 — resolved for `plant_mt`, held for the other two.**
The clause above asked whether GetOrganelle library coverage would prove
insufficient. For `plant_mt` it did, decisively, and `plant_mt` now uses the
RefSeq-derived fallback this clause anticipated (§4.1a). `plant_pt` (101
genomes) and `animal_mt` (1853 genomes) remain GetOrganelle seed copies and
have shown no comparable symptom.

### 4.1a `plant_mt`: a plastid-masked RefSeq panel

The `plant_mt` panel is not a GetOrganelle seed copy. GetOrganelleDB ships a
**single** plant-mitochondrion seed (one *Vigna radiata* mitogenome, 398 kb).
GetOrganelle can afford that because its assembler grows outward from the seed
iteratively; we use the panel as a one-shot filter and — since the coverage
split at [§2.1.5](02-stages.md#215-sibling-organelle-carry-over-in-the-estimate)
and the sibling discrimination at
[§3.7.1](03-organelles.md#371-homology-is-measured-against-sibling-panels-too)
— as the reference two decisions are made against. For those jobs one distant
genome is far too thin: genuine *Datura* mitochondrial contigs matched the
*Vigna* seed over only 20–34 % of their length.

**Why not the raw RefSeq set.** Plant mitogenomes contain NUPTs — plastid
sequence copied into the mitochondrial genome over evolutionary time. Across
RefSeq Viridiplantae these are present in most genomes, so a broad,
*unmodified* plant-mitochondrion panel is in part a chloroplast panel: plastid
contigs match the mitochondrial reference as well as they match the chloroplast
one, and the signal that separates the two organelles collapses. Measured on
`INT-PLANT-01-mt`, raw RefSeq drove the plastid sibling margin to ±0.000 and
re-opened a false `ok` at the coverage gate.

**The derivation.** Take the RefSeq Viridiplantae mitochondrion set, align it
against the `plant_pt` panel, merge the aligned query intervals per genome
([§3.7.2](03-organelles.md#372-aligned-fraction-is-merged-across-all-alignment-blocks)),
and replace them with `N`. Masking substitutes, never deletes, so coordinates
are preserved. Genomes measuring majority-plastid by this rule are dropped
rather than emitted as mostly-`N` references.

Masking operates on the **reference**, not on reads, so it is not a
[principle 5](../CONSTITUTION.md) concern: no read is excluded for resembling
anything. We are removing sequence from the bait that was never
mitochondrial-specific, so that "aligns to the plant mitochondrion panel"
means what it claims.

Implemented by [`scripts/refdata/mask_panel.py`](../scripts/refdata/mask_panel.py),
driven from `build_recruit.sh`. The masking parameters (alignment preset,
minimum alignment length, maximum masked fraction per genome) are script
arguments, not constants, and the values actually applied are recorded in
`manifest.json` along with the masked fraction and every skipped genome — see
task 28_plastid_masked_mt_panel.md for the measured evidence and the parameter
rationale.

### 4.1b `animal_mt`: a repeat-masked seed panel

Some `animal_mt` seed records carry microsatellite or minisatellite tails (for
example the tail of *Indri indri* KJ944196.1). Nuclear reads with the same
repeat align to them, so RECRUIT keeps reads that contain no mitochondrial
sequence and the coverage gate (which divides recruited bases by a nominal
organelle size) reads high. On the benchmark set up to 76-98 % of the recruited
bases of affected samples came from short repeat hits.

The panel is therefore the GetOrganelleDB seed with low-complexity regions,
as reported by `dustmasker` (level 30, window 64, linker 1), replaced by `N`.
Length is preserved, so coordinates do not move. A record that would be more
than 60 % masked is dropped rather than emitted as mostly `N`. Implemented by
[`scripts/refdata/mask_repeats.py`](../scripts/refdata/mask_repeats.py),
sharing its masking core with `mask_panel.py`, and driven from
`build_recruit.sh`. The settings and the masked fraction are recorded in
`manifest.json` via `recruit/animal_mt.masking.json`. Level 30 masks 4.7 % of
the panel and recruited 100 % of the reads that map to the sample's own
contigs on every clean sample tested; level 20 would drop 32 genomes. See task
68_animal_mt_microsatellite_recruitment.md for the evidence.

Masking removes most repeat-driven reads but not all of them. The gate also
counts only aligned bases for `animal_mt`, so a long nuclear read with a short
hit adds little to the estimate
([§2.1.2](02-stages.md#212-estimation-formula)).

### 4.2 RefSeq organelle DBs (for `BLAST_VALIDATE`)

Stage 11 needs kingdom-appropriate BLAST nucleotide DBs, separate from the
recruitment panel — recruitment is fuzzy and permissive; validation must be
against a clean, curated reference set to catch mis-binning.

- **Source:** NCBI RefSeq organelle FTP:
  - plastid: `https://ftp.ncbi.nlm.nih.gov/refseq/release/plastid/*.genomic.fna.gz`
  - mitochondrion: `https://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/*.genomic.fna.gz`
- **Kingdom split:** RefSeq mitochondrion is not pre-split by kingdom. Split by NCBI taxonomy at build time using accession → taxid mapping (`efetch` or the `nucl_gb.accession2taxid` dump) and the taxonomy dump (`taxdump.tar.gz`). Emit two files: `refseq_mt_metazoa.fa`, `refseq_mt_viridiplantae.fa`. Plastid is plants-only by definition.
- **Version pinning:** record RefSeq release number (e.g. `RefSeq 227`) + download date + taxdump date in `manifest.json`.
- **Build:** `makeblastdb -in refseq_<kingdom>_<organelle>.fa -dbtype nucl -parse_seqids -out blastdb/refseq_<...>`.
- **Refresh cadence:** re-fetch quarterly; RefSeq updates every ~2 months.

### 4.3 Protein panel and barcode selector

**Two distinct things live here, and conflating them is the mistake this
section exists to prevent:**

1. **The protein panel** (`proteins/<origin>/<gene>.faa` in the reference
   bundle) — the sequences miniprot aligns. Since [§8 item 3](07-open-questions.md#8-remaining-open-questions)
   it is the organelle's **full protein-coding complement**: 13 genes for
   `animal_mt`, ~79 for `plant_pt`, ~40 for `plant_mt`. `MINIPROT_CDS`
   (stage 12) concatenates the origin's files into one query and produces
   `cds.gff`. Panel FASTA headers keep the raw RefSeq gene label
   (`ND2`, `nad2`, `COIII` and so on); the runtime canonicalises each
   through the alias table in `assets/organelle_gene_sets.json` before
   clustering (task 77).
2. **The barcode selector** (`assets/loci.json`, `params.locus_panel`) —
   which of those genes are *barcodes*. `EXTRACT_BARCODES` (stage 13)
   picks the `cds.gff` features whose canonical gene symbol appears here.
   A name means "the barcode region associated with this gene": usually
   its CDS, but a non-coding region when the entry declares primers.

The panel is reference data; the selector is versioned config coupled to
Taxodactyl's accepted-loci set ([principle 9](../CONSTITUTION.md)). They
change for different reasons and on different cadences. The selector's
content and schema are **unchanged** by the move to a comprehensive panel
— it is now purely a statement about which loci are barcodes, rather than
doubling as a statement about which proteins get aligned.

**Consequence for the panel build:** a gene may be in the panel with no
usable representative sequence, and the completeness yardstick in
`assets/organelle_gene_sets.json` should still count it missing. The
yardstick is a third, separate list — expected gene *names* — and is not
the panel.

We maintain our own wf5-specific locus selector rather than inheriting
Taxodactyl's
config: Taxodactyl's `loci.json` is designed for **matching gene names
against annotation output** (via ambiguous/non-ambiguous synonyms) and mixes
bacterial, fungal, and nuclear loci that are out of scope for organelle
recovery. Our panel groups loci by **organelle origin** and stores only the
canonical NCBI gene symbol — the shape the barcode selector and the RefSeq
protein query need.

**Schema** (`assets/loci.json`, referenced by `params.locus_panel`):

```json
{
  "$schema": "wf5/loci-panel/v2",
  "animal_mt": [
    "COX1", "COX2", "COX3", "CYTB", "ND1", "ATP6",
    {"gene": "12S", "annotated_as": "rrnS", "...": "as psbA below"},
    {"gene": "16S", "annotated_as": "rrnL", "...": "as psbA below"}
  ],
  "plant_pt":  [
    "rbcL", "matK", "atpB", "ndhF",
    {
      "gene": "psbA",
      "region": "trnH-psbA spacer",
      "method": "primers",
      "forward": {"name": "trnHf_05", "seq": "CGCGCATGGTGGATTCACAATCC"},
      "reverse": {"name": "psbA3_f", "seq": "GTTATGCATGAACGTAATGCTC"},
      "max_mismatches": 6,
      "product_length": [100, 2000],
      "source": "primer citations"
    },
    "rpoB",
    {"gene": "trnL", "annotated_as": "trnL-UAA", "...": "as psbA above"}
  ],
  "plant_mt":  ["cox1", "cob", "nad1", "atp1", "matR"]
}
```

- **Origin keys** match the [§4.1](#41-setup-task-source-reference-panel-from-getorganelle) recruit-panel naming (`plant_pt`, `plant_mt`, `animal_mt`) so downstream stages route consistently.
- **A string** is a canonical NCBI `[Gene Name]` symbol and means the CDS of that gene. NCBI is case-insensitive on this field.
- **An object** is a non-coding barcode extracted by the `method` it names; `primers` is the only one ([§2.3](02-stages.md#23-primer-defined-barcodes)). `gene` is the locus name and `region` says what the sequence is. Primers are written 5'→3' and may use IUPAC ambiguity codes. `max_mismatches` is the most allowed in each primer; the closest match is always used first, and `product_length` is `[min, max]` in nt with the primers excluded. `fallbacks` is optional: a list of further pairs (`forward`, `reverse`, `max_mismatches`, `product_length`, `source`), tried only when the first pair finds nothing. `annotated_as` is optional: the name the genome annotation gives the gene where it differs, used to label the map. All other keys are required. A gene may appear once per target.
- **Validation.** `bin/locus_panel.py` rejects a malformed panel at launch, before any sample starts.
- **Adding a primer locus:** test the primers against the RefSeq BLAST DB first and record the result in [§2.3](02-stages.md#23-primer-defined-barcodes).
- The file is staged onto every consuming process via a value channel and parsed inside the container ([§1a](01-pipeline-flow.md#1a-engineering-constraints) channel rule); it is never read from `params.*` inside a `script:` block or preloaded into a Groovy map at workflow entry.

**Fetch behaviour (task 29):**

- **Source of protein sequences:** CDS translations parsed directly out of the RefSeq organelle GenBank flat files (`plastid.*.genomic.gbff.gz`, `mitochondrion.1.genomic.gbff.gz`) — the same RefSeq release already downloaded for [§4.2](#42-refseq-organelle-dbs-for-blast_validate)'s genomic FASTA, not fresh per-gene NCBI queries. Fewer moving parts (one bulk download + parse instead of ~130 rate-limited esearch/efetch round trips) and the provenance is already recorded. Kingdom split for the mitochondrion GBFF (not pre-split, unlike plastid) uses the GenBank record's own taxonomy lineage (`Metazoa` / `Viridiplantae`), not a fresh accession→taxid lookup. Parsing runs inside the `neoformit/daff-wf5-scripts:test` image (biopython pinned) via [`scripts/refdata/parse_gbff_cds.py`](../scripts/refdata/parse_gbff_cds.py); building the per-gene panel from the parsed CDS records is host-side, stdlib-only, in [`scripts/refdata/build_proteins.py`](../scripts/refdata/build_proteins.py) (`full` mode).
- **Gene list:** the organelle's full protein-coding complement, not the barcode subset (see the two-things note above) — the canonical list per target lives in [`assets/organelle_gene_sets.json`](../assets/organelle_gene_sets.json) (13 / ~79 / ~40 genes for `animal_mt` / `plant_pt` / `plant_mt`), with a `protein_coding_aliases` table mapping the canonical symbol to the `/gene` qualifier spellings actually seen in RefSeq (case-insensitive; an `MT-` locus prefix, as used by vertebrate mitogenome records, is stripped before matching). `plant_mt` is built from **mitochondrial CDS records only** — plastid-derived proteins leaking in would let a NUPT insertion be annotated as a functional mitochondrial gene, the same class of error [§4.1a](#41a-plant_mt-a-plastid-masked-refseq-panel) masks out of the recruitment panel. Do not mask the protein *sequences* (a mitochondrial protein is a mitochondrial protein); the discipline is entirely in which source records are used.
- **Per-gene curation (task 48):** representatives are chosen by a deterministic, rank-aware breadth-first traversal of each candidate's GenBank taxonomy lineage — spend the budget evenly across the highest ranks first (class before order, order before family, family before genus), recursing until it bottoms out at one record per genus (longest translation wins, accession as tie-break). This replaces task 29's genus-bucket-in-file-order selection, which in practice yielded consecutive RefSeq accessions rather than phylogenetic spread. The budget itself is **per-origin, and for `animal_mt` is no longer a single number**: `plant_pt` and `plant_mt` keep 5–10 representatives per gene (the marginal-gain argument in task 29 — miniprot tolerates divergence, and a 50th representative buys little next to the first five spanning the clade — still holds for the angiosperms, which are conserved and densely sampled; [§9 item 11](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking)). `animal_mt` instead carries **two disjoint strata per gene: 1,000 representatives spanning `Arthropoda`, plus 100 spanning the rest of Metazoa** as a floor for non-arthropod animal submissions. Metazoan mitochondrial proteins are far more divergent and far more unevenly sampled than the angiosperms, and this pipeline's `animal_mt` intake is concentrated in Arthropoda even though its declared scope (`assembly_target: animal_mt`) is not — a near-conspecific aphid assembly measured at only 48–73% protein identity against the old 10-representative pan-metazoan panel because no aphid, and nothing close to one, was in it (task 30, re-diagnosed task 48). A scaling sweep (task 48 §A) showed identity still climbing steeply from 250 to 1,000 representatives, with the practical ceiling set not by miniprot (linear, cheap to ~100,000 queries) but by the candidate GFF `MINIPROT_CDS` stages across a process boundary on every sample. The non-arthropod floor, plus MITOS2's untouched pan-metazoan reference data, is what keeps `animal_mt` meaning all of Metazoa in practice, not just in the enum. A hard minimum (≥3 candidates, applied to the total across strata) excludes a gene from the panel if RefSeq annotation coverage is too thin; the gene still appears in `organelle_gene_sets.json`'s completeness yardstick, just absent from the `.faa` panel. Strata are build-time arguments to `build_proteins.py` (`--stratum ORIGIN:LINEAGE_TERM=BUDGET`, repeatable, applied in declaration order with mutual exclusion — a record matching an earlier stratum's term is never eligible for a later one), not runtime config: nothing in the pipeline reads them, so they carry no [principle 9](../CONSTITUTION.md) obligation and live in provenance instead.
- **Label check (task 64):** RefSeq `/gene` labels are taken as-is, and some records are mislabelled (a `clpP` CDS labelled `ycf3`; a `petA` CDS labelled `cemA`). Such a record puts a phantom gene in the annotation and, on a barcode gene, would send a barcode from the wrong locus under the wrong name. After selection, per origin, every selected representative is compared all-vs-all (`blastp` 2.17.0 in the pinned BLAST image) and **suspect when its best bitscore to a representative of another gene is strictly greater than its best to another representative of its own gene** (or it has only other-gene hits). Suspects are linked through their best other-gene hit, and each round flags only the lowest own-gene scorer of each linked group, then rescores without it. A real gene that only looks wrong because a mislabelled peer outscores its own gene is therefore kept. **No-hit rule (`plant_pt` only):** a representative with no hits at all is flagged when at least two other representatives of its gene hit their own gene, so the gene is detectable by BLAST in that origin. In `animal_mt` and `plant_mt`, no-hit representatives are listed but not flagged, because short, fast-evolving genes (`ATP8`, `ND6`, `ND4L`) are often real no-hits. Exclusions are keyed on (accession, translation MD5), so a correct record from the same accession and gene stays selectable. Selection is re-run so the budget refills in traversal order, and the check repeats until a pass is clean (cap 8 passes, since near-identical mislabels in one genus surface one per pass; the build fails loudly at the cap). A gene left below the ≥3-candidate floor by exclusions drops out of the panel and is recorded. BLAST stays in the container; selection and flagging are stdlib Python in `build_proteins.py` (`full --emit-selection` / `full --exclude` / `label_check --flag-no-hits`), driven by `scripts/refdata/build_proteins_checked.sh`. Exclusions are recorded, never silent: `proteins/provenance.json` carries a per-origin `label_check` block (method, passes, whether the no-hit rule applied, excluded records with labelled gene, translation MD5, length, reason, best other gene and both bitscores, every unflagged no-hit representative with its length and the gene's median length, dropped genes), folded into `manifest.json`. When only some origins are rebuilt, `build_proteins.py carry_over` copies the others from an earlier bundle and records each under `carried_over` with its source bundle and RefSeq release.
- **Version pinning:** record per-gene candidate/representative counts, chosen accessions, RefSeq release, the parse method, the label-check outcome (above), and — per origin — the strata as invoked (lineage term + budget) and as achieved (candidates seen, representatives selected, distinct genera) in `refs/<version>/proteins/provenance.json`, folded into `manifest.json` by `build_manifest.py`. An under-filled stratum (too few distinct lineages carrying that gene) is recorded, not silently absorbed — budget-vs-selected is what makes that visible.
- **Build:** one FASTA per gene per origin: `proteins/<origin>/<gene>.faa`. Per-gene files keep the barcode subset trivially selectable and the bundle diff-able; `MINIPROT_CDS` concatenates them at runtime.
- **Panel-competition check.** Broadening the query set changes what competes at each locus — with ~790 proteins in play instead of ~60, miniprot may select a different best alignment at a barcode locus. Since barcodes are the contractual output, any change to panel breadth must be measured before it ships: run miniprot over the same target contigs with the old and new panels and compare, per barcode locus, whether the locus is still called, whether coordinates moved, and whether identity and query coverage improved. **No barcode locus lost, none degraded** — a coordinate shift is acceptable only where the metrics improve. Run and recorded for `v2026.09` in task 29's Outcomes.
- **Refresh trigger:** re-fetch when the gene list or the barcode selector changes, or annually, whichever comes first.

### 4.4 Consolidated build script

All three reference-build tasks (§4.1–§4.3) live in a single versioned script
(`scripts/build_refs.sh` or equivalent) that emits `refs/v<YYYY.MM>/` with:

```
refs/v2026.08/
├── recruit/
│   ├── plant_pt.fa       # GetOrganelle embplant_pt (plastid)
│   ├── plant_pt.mmi
│   ├── plant_mt.fa       # RefSeq Viridiplantae mt, plastid-masked (§4.1a)
│   ├── plant_mt.mmi
│   ├── plant_mt.masking.json   # masking params + per-genome fractions
│   ├── animal_mt.fa      # GetOrganelle animal_mt
│   └── animal_mt.mmi
├── validate/
│   ├── refseq_pt.{nhr,nin,nsq,...}      # plant plastid BLAST DB
│   ├── refseq_mt_metazoa.{...}
│   ├── refseq_mt_viridiplantae.{...}
│   └── refseq_mt_viridiplantae.fa       # retained: input to §4.1a masking
├── proteins/             # full protein-coding complement per origin (§4.3)
│   ├── animal_mt/<GENE>.faa      # 13 genes, 1,100 reps/gene (1,000 Arthropoda + 100 other Metazoa)
│   ├── plant_pt/<gene>.faa       # ~79 genes, 10 reps/gene
│   └── plant_mt/<gene>.faa       # ~40 genes, mitochondrial CDS only, 10 reps/gene
├── annotate/
│   └── mitos/refseq89m/  # MITOS2 reference data (metazoan, RefSeq 89)
└── manifest.json         # SHA256 + version + source URL for every input
```

`manifest.json` is the single source of truth for reference provenance; its
version string is emitted into per-run metadata ([brief.md §5](brief.md)) so
every result is traceable to the exact reference bundle used.

`params.recruit_panels` / `protein_panel` / `blast_db` / `annotate_refs`
each point *inside* `refs/<version>/` — at a subdirectory, not the bundle
root — so none of them can locate `manifest.json` itself.
`params.refs_manifest` is the bundle-root param that does: it points
directly at `refs/<version>/manifest.json` and is staged into `COLLATE`
(C6) as a Nextflow `path` input (pattern 1 of
[§1a](01-pipeline-flow.md#1a-staging-reference-files), required by
[rule 13](../CONSTITUTION.md) — a bare `${params.x}` string is not
stageable on a remote executor). `COLLATE` copies only `version` and
`generated_at` into each sample's `metadata.json`; the full manifest is
`RUN_REPORT`'s (C7) to inline into `run_manifest.json` (task 42 §5.2).

### 4.5 Fetching and verifying a bundle

`scripts/fetch_refs.sh <version>` downloads `refs-<version>.tar.gz` from Azure
blob, verifies the tarball's SHA256 against `scripts/refs-<version>.sha256`,
and unpacks it into `refs/<version>/`. The SHA256 check only proves the
*tarball* arrived intact — it says nothing about whether the tarball was
*built* with every component `manifest.json` lists inside it (task 41's
incident: a bundle built before `annotate/` existed passed its checksum
cleanly and failed 12 minutes later, inside a container, on a dangling
`annotate/` symlink). So after unpacking, `fetch_refs.sh` also reads the
unpacked `manifest.json`'s `artefacts` keys, derives the set of top-level
components they belong to (`recruit`, `validate`, `proteins`, `annotate`,
...), and fails with the missing names if any of them is not present on
disk. This is provenance-tracking applied one layer up from the manifest
itself ([principle 10](../CONSTITUTION.md)) — a missing input must never be
reported as a successful fetch.

### 4.6 Extracted bundle on blob (Azure Batch)

Azure Batch tasks cannot stage a directory from inside a tarball, so a
published version also exists in extracted form under
`az://refdata-wf5/<version>/{recruit,validate,proteins,annotate,manifest.json}`,
beside `refs.tar.gz`. Nextflow stages these `az://` paths into each task
that needs them (pattern 1 of [§1a](01-pipeline-flow.md#1a-staging-reference-files));
reference data is not pre-staged on compute nodes.
`scripts/publish_refs_extracted.sh <version>` publishes it under the same
rules as the tarball: a published version is immutable (the script refuses
to run if the extracted form already exists), and the same completeness
check applies — after upload, every key in `manifest.json`'s `artefacts`
must be present in the blob listing, or the script fails loudly.
`manifest.json` is uploaded last. `refs_manifest` becomes
`az://refdata-wf5/<version>/manifest.json`.
