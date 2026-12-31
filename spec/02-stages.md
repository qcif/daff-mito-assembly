## 2. Stage detail

| # | Stage | Tool | Inputs | Outputs | Ref data | Key params / notes |
|---|-------|------|--------|---------|----------|--------------------|
| 0b | `DEDUPLICATE` | seqkit (`rmdup`, by ID) | `PARSE_SAMPLESHEET` reads, for samples with `dedup_required: true` only | one-copy-per-ID FASTQ, `dedup_stats.json` (records in/out/removed, seqkit version) | — | Pinned seqkit biocontainer ([rule 12](../CONSTITUTION.md)). Keys on the read ID (first header token), as Filtlong, seqtk and `intake_reads.py` do; `rmdup -n` would key on the full header and leave Filtlong to crash. Fails the process (sample `error`) if records removed differs from intake's `identical` count. `NANOPLOT_RAW` still reads the submitted reads. |
| 1 | `NANOPLOT_RAW` | NanoPlot | raw FASTQ | read length/quality plots, summary TSV | — | Baseline metrics; feeds the report. Adapter/barcode trimming is performed upstream by Dorado at basecalling time, so no separate trim stage is needed. |
| 2 | `CHOPPER` | chopper | raw FASTQ | length-/quality-filtered FASTQ | — | Min length and min mean Q from config. Minimal filtering (preserve target reads). ONT-native. |
| 3 | `FILTLONG` | Filtlong | chopper-filtered FASTQ | identity-weighted top-quality FASTQ | — | Complements chopper's threshold cut with a percentile-based, identity-weighted selection (Filtlong scores reads by window quality and length). Prevents low-identity long reads from swamping METAFLYE at skim depth. Config: `--min_length`, `--keep_percent` (default 95). |
| 4 | `NANOPLOT_CLEAN` | NanoPlot | filtlong output | post-clean read stats | — | Pre/post comparison goes into report. |
| 5 | `RECRUIT` | minimap2 + samtools + seqtk | cleaned FASTQ, single organelle reference (`${assembly_target}.mmi`) | `recruited.fastq.gz` | [§4.1](04-reference-data.md#41-setup-task-source-reference-panel-from-getorganelle) | Positive recruitment ([brief.md §3.2](brief.md)). One index per run, selected by `meta.assembly_target` per [§1a](01-pipeline-flow.md#1a-engineering-constraints). Command shape: `minimap2 -ax map-ont -t $T $refs/${assembly_target}.mmi $reads \| samtools view -b -F 4 -q 1 -@ $T` — extract mapped read IDs, then `seqtk subseq` back to FASTQ. Liberal threshold — coarse enrichment only. Non-recruited reads discarded ([brief.md §3.3](brief.md)). Pattern adapted from [CLAW](../CLAW/Snakefile). **Optional stricter filter** (P1 benchmark, `plant_pt` candidate): PAF-based recruitment with `minimap2 -cx map-ont`, retaining reads where alignment length / read length ≥ 0.7 and alignment length ≥ 1 kb — the [ptGAUL](../reference-material/ptgaul/ptGAUL.sh) filter. Trades a small recall hit for cleaner input to METAFLYE; worth evaluating on `plant_pt` samples where plastid recruitment is high-signal. |
| 6 | `COVERAGE_GATE` | seqkit stats + minimap2 + seqtk sample | recruited FASTQ, organelle reference panels, per-target coverage limits (§2.1) | `gated.fastq.gz` (subsampled if needed), `coverage.json`, sample-status marker | [§4.1](04-reference-data.md#41-setup-task-source-reference-panel-from-getorganelle) | Sum recruited bases via `seqkit stats -T`; where the target has a sibling organelle panel, assign each read to its best-matching panel and estimate coverage as `target_assigned_bases / nominal_organelle_size` (size fixed per `assembly_target`) — see [§2.1.5](#215-sibling-organelle-carry-over-in-the-estimate). If `< HARD_MIN` → **soft-fail** the sample (`status: "fail"`): emit no-recovery marker, skip downstream, sample proceeds to `COLLATE` with an explicit coverage-failure `report.html` (§2.1.3). If `HARD_MIN <= cov < WARN` → passthrough marked `low_coverage` — assembly is attempted and the warning rides along downstream. If `> MAX` → `seqtk sample -s $seed $recruited $frac` where `frac = MAX / estimated`. If in-band → passthrough. Cross-sample isolation: `errorStrategy 'ignore'` on this process; failure state is data (a marker file), not a Nextflow error, so other samples are unaffected. |
| 7 | `METAFLYE` | Flye `--meta` (`--nano-hq` \| `--nano-corr`) | gated FASTQ | `assembly.fasta`, `assembly_graph.gfa`, `assembly_info.txt` | — | Retain `assembly_info.txt` — per-contig coverage is load-bearing for `BIN_TARGET`. `--meta` retained to tolerate low-level contamination ([brief.md §3.5](brief.md)). **Read-mode flag depends on whether an error-correction stage precedes Flye** — see §9 item 5. Default assumption: raw Dorado SUP → `--nano-hq`. Pass an organelle-keyed `--genome-size` hint (see §3.4). Note: `--asm-coverage` is incompatible with `--meta` in Flye 2.9.6 and is not used. **Polishing:** rely on Flye's built-in polisher (`--iterations 1`, the Flye default for `--nano-hq`). A separate `MEDAKA` stage is deferred — see §9 item 6. See the [Flye user guide](../reference-material/flye-user-guide.md) for parameter reference when tuning any of the Flye knobs in §9. |
| 8 | ~~`MEDAKA`~~ | — | — | — | — | **Deferred.** Original plan was an opt-in `medaka_consensus` polish after METAFLYE. Shelved pending benchmark evidence that Flye's built-in iteration is insufficient for ORF recovery — tracked as §9 item 6. Stage 8 kept as a numbered slot so downstream stage references remain stable. |
| 9 | `BIN_TARGET` | minimap2 + custom | assembly FASTA, `assembly_graph.gfa`, `assembly_info.txt`, declared organelle ref (`${assembly_target}.mmi`) **+ sibling organelle ref(s)** | target contig(s) FASTA, secondaries TSV, plastid isoforms (`plant_pt` only) | [§4.1](04-reference-data.md#41-setup-task-source-reference-panel-from-getorganelle) | Per-contig binning per [§3.7](03-organelles.md#37-target-binning-criteria-per-assembly-target): merged-interval aligned fraction ∩ identity against the declared panel ∩ declared panel beating every sibling panel. **cp/mt discrimination inside the sample is required** on plant targets — plastid carry-over dominates `plant_mt` assemblies by coverage ([§3.3](03-organelles.md#33-specific-issues-and-decisions), [§3.7.1](03-organelles.md#371-homology-is-measured-against-sibling-panels-too)). Coverage ranks admitted candidates for dominance; it is **not** an admission gate ([§3.7.3](03-organelles.md#373-coverage-is-a-ranking-signal-not-a-gate)). Secondaries logged not emitted ([brief.md §3.5](brief.md)). **`plant_pt` branch:** apply the quadripartite canonicalisation algorithm from §3.6 to emit `path1.fasta` (primary) + `path2.fasta` (alternative isoform), subject to the §3.6 step 5 selection precondition; record edge-count structural signal in report. Runs directly off the assembly (task 52) — the graph diagnostic (stage 10) is no longer on its critical path. |
| 9a | `ROTATE_ANCHORS` → `ROTATE_TARGET` | miniprot + C13 ([below](#22-custom-logic-components)) | target contig(s) FASTA, secondaries TSV, `bin_metadata.json`, anchor-gene protein panels (`proteins/<target>/<GENE>.faa`), C4's isoforms (`plant_pt` only) | target contig(s) FASTA in a fixed frame, secondaries TSV (unchanged), `rotation.json`, `plastid_isoforms/` (reoriented `path1`/`path2`; only `.keep` when not applicable) | [§4.3](04-reference-data.md#43-protein-panel-and-barcode-selector) | Puts each **circular** `animal_mt` target contig into a fixed coordinate frame: reverse-complemented if the anchor gene is on the minus strand, then rotated so the anchor CDS starts at position 1. Anchors are `params.rotation_anchors` (COX1 first, then COX2, COX3, CYTB). `ROTATE_ANCHORS` runs miniprot over just those panels under each configured genetic-code table; `ROTATE_TARGET` (C13) applies the result. Runs before `BLAST_VALIDATE` and `MINIPROT_CDS` so no later tool sees a gene cut by Flye's arbitrary origin. **`plant_pt`:** a canonical plastome is turned to the conventional LSC and SSC orientations using separate anchor lists, and both isoforms are rewritten to match ([§3.6](03-organelles.md#36-plastid-quadripartite-canonicalisation)); other plastid graphs pass through. `plant_mt` (no single circle) is configured with no anchors and passes through. After rotation, a circular contig that holds the genome two or more times in a row is collapsed to one copy starting at the anchor (`params.tandem_collapse`). Never fails a sample over rotation or collapse; a configured anchor with no panel file fails loudly. See [§3.8](03-organelles.md#38-animal-mitogenome-rotation). |
| 9b | `TARGET_DEPTH` | minimap2 + C14 ([below](#22-custom-logic-components)) | target contig(s) FASTA from `ROTATE_TARGET`, gated FASTQ and `coverage.json` from `COVERAGE_GATE`, `bin_metadata.json` | `depth.json`: per target contig, a windowed mean-depth track and summary figures | — | Maps the assembled reads back onto the final target ([§2.3](#23-read-depth-along-the-target)). Diagnostic: reported only, and an optional join into `COLLATE`. Thresholds in `params.depth_track`, provisional. |
| 10 | `BANDAGE_NG` | BandageNG + C12 ([below](#22-custom-logic-components)) | `assembly_graph.gfa`, `assembly_info.txt`, `bin_metadata.json` (from stage 9) | `<sample_id>.graph.svg` — node-labelled, hover-interactive, coloured by binning bucket | — | Diagnostic only; helps human review of tangled assemblies / multi-organism cases. **SVG, not PNG**, so the report can bind per-node tooltips instead of shipping a flat raster ([§6a.2](06a-reports.md) tab 3). **BandageNG's SVG carries no node identity** — its `image` subcommand emits a Qt painter dump (`<desc>Generated with Qt</desc>`): anonymous `<path>` elements, no `id` attributes, no `<text>`, and no `--names`/`--labels` option to add any. Node identity is therefore *round-tripped through colour*: the process writes a `name,color` CSV (header required — BandageNG rejects a headerless file with `didn't contain color`) assigning every GFA segment a unique sentinel `#RRGGBB`, passes it as `--color`, and each node then renders as exactly one path carrying that exact fill. C12 maps fill → segment name, then — now that stage 9 (`BIN_TARGET`) has already run (task 52) — colours each node by the binning bucket(s) of its traversing contig(s): a single-bucket segment takes that bucket's colour (same palette as the report's contig table/coverage chart), a segment traversed by contigs from more than one bucket gets an explicit **mixed** colour, and a segment with no classified traversing contig keeps the neutral display colour. `data-node` + `data-contigs` + `data-bucket` attributes and a `<title>` child (naming the bucket(s)) are attached so hover shows the segment label, its contigs and what they are. Sentinel colours themselves remain a machine-readable tag only, never a visual channel. **The ambiguity of a mixed segment is shown, never resolved**: Flye's segments (`edge_N`) and contigs (`contig_N`) are different namespaces joined many-to-many through `assembly_info.txt`'s `graph_path` column, so a repeat edge traversed by both a target and an off-target contig has no single correct bucket — C12 records every traversing contig's bucket in `data-bucket`/the tooltip rather than picking one ([principle 7](../CONSTITUTION.md)). |
| 11 | `BLAST_VALIDATE` | blastn | target contigs, target-specific BLAST DB | per-contig top hits + identity/coverage TSV | [§4.2](04-reference-data.md#42-refseq-organelle-dbs-for-blast_validate) | Sanity check that selected contigs match the declared `assembly_target`. BLAST DB fixed per-run by `meta.assembly_target`. Feeds metadata + report. |
| 12 | `MINIPROT_CDS` (+ `SELECT_GENETIC_CODE` on `animal_mt`) | miniprot (+ C9, [below](#22-custom-logic-components)) | target contigs, **comprehensive** protein panel for the sample's `assembly_target` | `cds.gff` — every protein-coding feature found, `genetic_code.json` — the NCBI translation table used and why | [§4.3](04-reference-data.md#43-protein-panel-and-barcode-selector) | **One broad pass, two consumers.** Protein-to-genome; works on divergent taxa with no same-species reference. The panel is the organelle's full protein-coding complement (13 genes for `animal_mt`, ~79 for `plant_pt`, ~40 for `plant_mt`), not the barcode subset. Output feeds both stage 13 (barcodes) and stage 13a (annotation), so the locus shipped to Taxodactyl is by construction the same object as the locus drawn on the report's gene map ([§8 item 3](07-open-questions.md#8-remaining-open-questions), [rule 18](../CONSTITUTION.md)). Never de-duplicate by gene name — a plastid gene inside the inverted repeat genuinely occurs twice ([§3.6](03-organelles.md#36-plastid-quadripartite-canonicalisation)). **Always runs miniprot's `-T` explicitly** (task 38 §1) — `plant_pt` under table 11, `plant_mt` under table 1, `animal_mt` under a per-sample selection (below). Never translates under miniprot's table-1 default, which reads every internal Trp as a premature stop on `animal_mt` and truncates or drops genes. **Per-target intron cap (task 63):** `-G` is `params.miniprot_max_intron` (`plant_pt` 5,000 bp, about 4.5× the longest cis-spliced plastid intron and too short to bridge the two inverted-repeat copies; `plant_mt` and `animal_mt` 200,000, miniprot's default written out), recorded as `max_intron` in `genetic_code.json`. Provisional. **`animal_mt` clade trial:** table has no single correct value (vertebrate 2 vs. invertebrate 5 disagree on AGA/AGG/TGA — [§3.3](03-organelles.md#33-specific-issues-and-decisions)), so `MINIPROT_CDS` runs miniprot once per configured table into `candidates/cds.<table>.gff`, and the separate `SELECT_GENETIC_CODE` process ([`select_genetic_code.py`](#22-custom-logic-components), C9) picks the winner by summed best-per-gene alignment score, tie-broken on distinct gene count. Split into two processes because the miniprot biocontainer has no Python to run C9 in (task 38 §2). `plant_pt`/`plant_mt` are single-valued and skip `SELECT_GENETIC_CODE` entirely — `MINIPROT_CDS` resolves `cds.gff`/`genetic_code.json` directly in plain shell (task 38 §3). |
| 13 | `EXTRACT_BARCODES` | C5 (`validate_barcodes.py`) | `cds.gff`, target contigs, `bin_metadata.json` (contig circularity), `assets/loci.json`, `assets/organelle_gene_sets.json` | barcode FASTA, coordinates GFF, per-locus validation | [§4.3](04-reference-data.md#43-protein-panel-and-barcode-selector) | **The contractual output** ([brief.md §5](brief.md)). Selects the features from stage 12 whose canonical gene symbol appears in the locus panel (the raw RefSeq label is canonicalised through the gene sets' alias table, so a `COI`- or `cox1`-labelled hit can be the `COX1` barcode, task 77; rbcL/matK for `plant_pt`, cox1/nad1 for `plant_mt`, COX1/CYTB for `animal_mt`), then validates length, ORF under the target-appropriate genetic code, and internal stops ([brief.md §7](brief.md)). **Coordinates are never re-derived** for a CDS barcode: it is either identical to a `cds.gff` source row (`pass`) or a contiguous sub-span of exactly one source row (`partial` — task 51, when an otherwise-strong locus fails only on a short, isolated internal stop; `params.barcode_partial_min_nt` sets the minimum stop-free stretch shipped this way, 0 disables it). Both cases are auditable back to that row from `validation.tsv` and `coords.gff` alone, asserted in CI. `validation.tsv` records every panel locus including those that dropped out, and why. **On a single-copy target (`animal_mt`) only each gene's primary locus is a candidate** (task 78): the same primary `ANNOTATE` annotates, so a barcode is always cut from an annotated feature and a secondary locus is never a barcode. **Frame flag** (task 82_barcode_and_report_small_fixes): each `pass` / `partial` row carries `frame_ok`, `false` when the emitted length is not a whole number of codons, with `frame_warning` naming the reason and the same `frame_ok` attribute in `coords.gff`. It means the assembly likely carries an uncorrected indel in that gene; it never changes the status, coordinates or sequence. `true` does not prove the frame is intact: several indels can add up to a whole number of codons. The protein-identity floor is `params.barcode_min_identity`, keyed by target (60 % for all, provisional). **Primer-defined loci** (task 87_trnh_psba_spacer_barcode) are the one exception to "every barcode derives from a `cds.gff` row": the `plant_pt` `psbA` barcode is the non-coding `trnH-psbA` spacer, extracted by in-silico PCR ([below](#24-primer-defined-barcodes)). |
| 13a | `BARRNAP` → `ANNOTATE` | `BARRNAP` (barrnap 1.10.6 biocontainer, `plant_pt` only, 6 GB) → C8 (`annotate_summary.py`) + MITOS2 on `animal_mt` | `cds.gff`, target contigs | annotation GFF3 + `annotation_summary.json` | [§4.4](04-reference-data.md#44-consolidated-build-script) (MITOS2 refdata) | Supplementary organelle annotation ([brief.md §3.6](brief.md)); feeds the confidence-scoring step below and stands alone as an output. **A merge, not a second annotator:** CDS features come from stage 12 unmodified; tRNA/rRNA come from a specialist annotator where one exists. `animal_mt` → MITOS2 (22 of its 37 genes are tRNAs, so CDS-only would show a third of the mitogenome). MITOS2's *own* CDS calls are compared against the miniprot winners as an independent cross-check and normally discarded as features — except a call with no miniprot counterpart at all (`annotator_only`) is rescued into a real feature, attributed to its annotator, because miniprot systematically misses short, fast-evolving genes (`ATP8`) on under-referenced taxa (task 39). `coordinate_conflicts` stays untouched: wherever both methods called a gene, miniprot remains authoritative. `plant_pt` → barrnap (task 65), run by its own `BARRNAP` process ahead of `ANNOTATE`: `barrnap --kingdom bac --rrna --trna`, always exits 0 and passes its real exit code on in `barrnap_exit.txt`; samples with no barrnap step get a shared `assets/NO_FILE` placeholder so the `ANNOTATE` tuple has one shape. On the plastid fixture barrnap calls 29 of 37 tRNAs with no false calls and 6 of 8 rRNA loci, and its known gaps are written to `annotation_summary.json` rather than left to be inferred. `plant_mt` has no specialist annotator yet ([§8 item 3](07-open-questions.md#8-remaining-open-questions)) and emits `status: "ok_cds_only"` — a real annotation of every protein-coding gene with the missing feature classes stated, not implied by absence ([principle 7](../CONSTITUTION.md)). **Single-copy rule (task 78):** on a target whose genome carries one copy of each gene (`params.annotate.<target>.single_copy`, true for `animal_mt` only — [§3.9](03-organelles.md#39-single-copy-genes-on-animal-mitogenomes)), only the best locus per gene is annotated; the other loci are **secondary**, left out of the GFF and recorded in `annotation_summary.json`'s `secondary_loci`. Never gates a sample: annotation counts are data for the report, and the negative-clarity classification stays centralised in `COLLATE`. |
| 13a cont'd | `TRANSLATE_ANNOTATION_CDS` → `SCORE_ANNOTATION_BLASTP` → `JOIN_ANNOTATION_SCORES` | C10 (`translate_annotation_cds.py`) + blastp + C11 (`annotation_scores.py`) | `ANNOTATE`'s merged GFF + `annotation_summary.json`, target contigs, **comprehensive** protein panel (same as stage 12) | annotation GFF3 + `annotation_summary.json`, now carrying `pident`/`qcovhsp`/`bitscore` per CDS feature | [§4.3](04-reference-data.md#43-protein-panel-and-barcode-selector) | **Confidence scoring (task 40).** Neither source tool's own score is portable: miniprot's DP alignment score isn't comparable outside miniprot and isn't even stable across settings (task 38 moved a locus's score from 776 to 1012 with identical coordinates); MITOS2's exon score is length-driven and unbounded. Bitscore is the portable statistic — a log-odds sum independent of database size, so translated CDS features are blastp'd against the same per-gene panel `MINIPROT_CDS` aligned to, and `pident`/`qcovhsp`/`bitscore` are read off the best hit. **Three processes, not one**, because the pinned BLAST biocontainer carries no Python at all (confirmed directly — `blast:2.17.0`'s image has no `python3` binary), so translation (needs biopython) and the GFF/summary join (needs JSON) can't run in the same container as blastp itself: `TRANSLATE_ANNOTATION_CDS` (shares `EXTRACT_BARCODES`'s `neoformit/daff-wf5-scripts` image) splices + translates every CDS feature uniformly from coordinates, regardless of provenance — miniprot's own `--trans` output is not used, since a rescued feature has no equivalent and two translation paths would defeat a comparable score — under the sample's actually-selected `genetic_code_cds` (task 38), producing one query FASTA per gene; `SCORE_ANNOTATION_BLASTP` (reuses `BLAST_VALIDATE`'s pinned BLAST 2.17.0 image, no new container) runs one `blastp -subject` call per gene against that gene's own panel file, so a hit is never contaminated by a homologous-but-wrong gene; `JOIN_ANNOTATION_SCORES` (shares the scripts image again) picks the best hit per feature (highest bitscore, ties on identity) and writes the final, published annotation GFF + `annotation_summary.json`'s new `cds_scores` list. **Scores are data, never a gate** (task 40 §5, mirrors task 31's stance on annotation counts): no feature is dropped, re-called, or excluded because of its score, and no sample status depends on it — a feature with no blastp hit carries an explicit `null` triplet, not a zero, and stays in the GFF. `annotation_summary.json`'s `$schema` is `wf5/annotation-summary/v6` after this step (C8 writes v5). |
| 14 | `ORGANELLE_MAP` | **TBD** (see [§8](07-open-questions.md#8-remaining-open-questions)) | GFF3 + `annotation_summary.json` from `JOIN_ANNOTATION_SCORES` + `bin_metadata.json` + `params.locus_panel` | organelle map (SVG) | — | Diagnostic visualisation from the full, scored annotation. Renders a circular/linear feature map for both plant (cp, mt) and animal (mt) targets. Tool choice deferred. Also reads `params.locus_panel` (task 54_report_ui_enhancements.md §5.4) to label the target's barcode-panel loci on the map, by the same case-insensitive gene-symbol match `EXTRACT_BARCODES` uses — a label means the panel locus was annotated, not that the barcode was recovered; the stage has no access to `EXTRACT_BARCODES`'s validation outcome and its channel inputs are unchanged. Reads `annotation_summary.json`'s `secondary_loci` (task 78) and draws them in a separate `<g class="secondary-loci" display="none">` group on a thin track beside each strand's ring: dashed outline, muted fill, never a barcode label, with a tooltip naming the gene, its identity and the annotated primary it lost to. Hidden by default; the report reveals it. A summary with no key, `null` or `[]` gives no group. |
| 15 | `COLLATE` | — | all upstream outputs (per sample) | `outdir/<sample_id>/{organelle_assembly.fasta, organelle_annotation.gff, barcodes.fasta, metadata.json, report.html}` | — | Per-sample aggregation; produces the Taxodactyl handoff bundle ([brief.md §5](brief.md)). Handles soft-failed samples: if the `COVERAGE_GATE` marker says fail, emit a minimal bundle with a low-coverage `report.html` and no assembly outputs. |
| 16 | `RUN_REPORT` | — | all `COLLATE` outputs + samplesheet | `outdir/run_manifest.json`, `outdir/run-report.html` | — | Cross-sample summary and manifest. Records samplesheet snapshot, reference bundle version (§4.4 `manifest.json`), pipeline commit, per-sample success/no-recovery/low-coverage breakdown. |

## 2.1 Coverage gate (§2 stage 6)

Post-recruitment, before assembly, estimate coverage from recruited bases and
either subsample, proceed, or soft-fail. Purpose: (a) keep metaFlye out of the
over-coverage regime where the graph tangles, and (b) distinguish *degraded*
from *hopeless* at the low end, attempting assembly on everything in between,
without letting a bad sample block a batch.

**The low end is two floors, not one.** A partial recovery is a useful
biosecurity result: Taxodactyl can make an approximate assignment from a
single locus, so a sample yielding only `COX1` is worth far more than no
sample at all. But there is a depth below which assembly returns nothing and
the compute is wasted. The gate therefore separates the two with a **warn
floor** (advisory — assemble anyway, mark the result degraded) and a **hard
floor** (terminal — do not attempt assembly).

### 2.1.1 Per-target limits

Config-driven table (default values below; overridable via
`params.coverage_limits.<assembly_target>`):

| Assembly target | Nominal size (for coverage denominator) | Basis ([§2.1.2](#212-estimation-formula)) | HARD MIN cov | WARN cov | MAX cov | Notes |
|---|---|---|---|---|---|---|
| `plant_pt` | 150 kb | `read` | 10× | 30× | 500× | Plastid — small, very high copy. MAX generous but capped to keep the metaFlye graph tractable. |
| `plant_mt` | 400 kb | `read` | 10× | 30× | 300× | Plant mitogenome — larger, medium copy, recombinant structure. Coverage more variable across taxa; MAX slightly tighter. |
| `animal_mt` | 17 kb | `aligned` | 3× | 30× | 300× | Tight organelle, high per-cell copy — MAX is generous because Flye handles small circles well up to a few hundred ×. HARD MIN is lower than the plant targets' because the `aligned` basis reads close to true depth ([§2.1.6](#216-provenance-of-the-two-floors)). |

One row per target flows through the pipeline independently, so limits
apply directly per run without any cross-organelle gating logic.

**Param naming.** The keys are `hard_min_cov` and `warn_cov`; the pre-existing
`min_cov` key is **retired, not redefined**. A config still carrying `min_cov`
must fail loudly at parse rather than have its value silently reinterpreted as
one floor or the other — the two now mean materially different things, and a
stale `min_cov: 30` read as a hard floor would discard exactly the degraded
samples this section exists to rescue ([rule 18](../CONSTITUTION.md)).

### 2.1.2 Estimation formula

```
estimated_cov = counted_bases / nominal_organelle_size
```

What is counted is per-target config,
`params.coverage_limits.<target>.basis`:

| `basis` | `counted_bases` | `coverage_basis` recorded |
|---|---|---|
| `aligned` | For each target-assigned read, only the bases that align to the declared panel (merged across alignment blocks, the metric of [§3.7.2](03-organelles.md#372-aligned-fraction-is-merged-across-all-alignment-blocks)) | `target_aligned` |
| `read` | The full length of each target-assigned read | `target_assigned` (target has a sibling panel) or `total_recruited` (it has none) |

"Target-assigned" is defined in
[§2.1.5](#215-sibling-organelle-carry-over-in-the-estimate). C2 maps the
recruited reads to the declared panel for every target, so both figures
are available whichever decides.

**Why `aligned`.** A read is recruited if any part of it aligns to the
panel. Counting it whole lets a 10 kb nuclear read with a 200 bp
microsatellite or NUMT count as 10 kb of organelle. On client sample
R3-barcode20 the whole-read estimate was 76× (`ok`) against a true depth
of about 23×; aligned bases give 25× (`low_coverage`).

**Defaults.** `animal_mt` uses `aligned`. The plant targets stay on
`read` for now, although their aligned figure is also the more accurate
one ([§2.1.6](#216-provenance-of-the-two-floors)). Their 10× floor was
set for the whole-read estimate, and the change is large: `plant_mt`'s
fixture would go from 28.5× to 5.8× and a client `plant_pt` sample
(barcode21) from 13.3× to 7.6×, turning both from `low_coverage` into
`fail`. Switching them needs plant floors set on the aligned basis
first ([§9 item 2](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking)).

`sample_status.json` always records `total_recruited_bases`,
`target_assigned_bases`, `target_merged_aligned_bases`, and
`estimated_cov_by_basis` (the estimate each of the three would give;
null where the panel mapping was unavailable), plus `configured_basis`
and the `coverage_basis` that decided
([rule 16](../CONSTITUTION.md)). Subsampling uses the same estimate:
`frac = MAX / estimated_cov`, and the post-subsample figure is the
estimate scaled by the realised fraction of bases kept.

### 2.1.3 Decision matrix

| Condition | Action | Downstream effect |
|---|---|---|
| `estimated_cov < HARD_MIN` | **Soft-fail.** Write a `sample_status.json` marker with `status: "fail"`, `estimated_cov`, `hard_min_required`. Skip METAFLYE through ORGANELLE_MAP for this sample. | `COLLATE` sees the marker, emits a minimal per-sample bundle (`metadata.json` + `report.html` explaining the coverage failure). `RUN_REPORT` counts the sample under "fail" in the run summary. |
| `HARD_MIN <= estimated_cov < WARN` | **Pass with warning.** Passthrough as below, but write `status: "low_coverage"` with `estimated_cov`, `warn_threshold`, `hard_min_required`. | Normal flow through METAFLYE. Every downstream stage runs. The warning propagates to `metadata.json` and both report tiers ([§6a](06a-reports.md)); a partial or fragmented assembly here is an **expected** outcome, not a stage failure. |
| `WARN <= estimated_cov <= MAX` | Passthrough. Recruited FASTQ becomes `gated.fastq.gz` unchanged. | Normal flow through METAFLYE. |
| `estimated_cov > MAX` | Subsample. `seqtk sample -s $seed $recruited $frac` where `frac = MAX / estimated_cov`. Emit `coverage.json` recording pre- and post-subsampling depth and the seed. | Normal flow through METAFLYE on the subsampled FASTQ. |

Random seed default `--seed 42`; overridable per-run via `params.seqtk_seed`
for reproducibility of downsampled inputs.

**Branch-condition note (implementation).** The assembly branch in `main.nf`
currently tests `status_json.text.contains('"status": "ok"')`. That exact-match
test excludes `low_coverage`, so degraded samples would be silently routed to
`COLLATE` and this section's intent inverted. The three statuses share no
common prefix, so the branch must parse the JSON and test an **explicit
allowlist** — `status in ["ok", "low_coverage"]` proceeds, `fail` does not.
Do not substitute a substring or prefix test: a new status added later would
fall on whichever side the string happened to match, which is precisely the
kind of silent mis-routing [rule 18](../CONSTITUTION.md) exists to prevent.

**`low_coverage` is redefined, and old consumers must be found.** Before this
change `low_coverage` meant *terminal soft-fail, no assembly attempted*; it now
means *assembled, passed with a warning* — close to the opposite. Unlike the
retired `min_cov` key ([§2.1.1](#211-per-target-limits)), the string is
unchanged, so nothing fails loudly on encountering the old meaning. Every
consumer must be migrated deliberately, not left to match by luck: the C2
writer (`bin/coverage_gate.py`), the C7 classifier (`run_report.py`), both
report templates, `COLLATE`'s branch handling, and the `plant_mt` integration
fixture's `expected_status`. A consumer still reading `low_coverage` as
"failed" will report a successfully assembled sample as a failure.

**A warned pass is not a licence to under-report.** `low_coverage` means
"we tried anyway", and the sample must remain distinguishable from a
full-depth `ok` at every downstream surface
([principle 7](../CONSTITUTION.md)). Where such a sample yields one or two
loci, that is a *result* — emitted to the Taxodactyl bundle with the
warning attached, never suppressed for being incomplete.

### 2.1.4 Cross-sample failure isolation

**Requirement:** a soft-failed sample must not block any other sample in the
same invocation.

Implementation:

- `COVERAGE_GATE` never exits non-zero on a coverage decision — every floor
  and ceiling outcome is *data*, written to `sample_status.json`. Exit code 0
  in all four branches ([§2.1.3](#213-decision-matrix)).
- Every per-sample process runs with `errorStrategy 'ignore'` (the task 49
  default in `conf/base.config`) to guard against unexpected tool failures
  (e.g. seqkit or seqtk crash); the coverage decision itself does not rely
  on this. An ignored task emits no outputs, so the sample is absent from
  any join it feeds.
- Process scripts run under `bash -euo pipefail` (`process.shell`), so a
  tool failing anywhere in a pipe (e.g. `filtlong | gzip`) fails its task
  rather than passing an empty file downstream. The `errorStrategy`
  closure prints the failed task's process, sample tag, exit status, work
  dir and the last 20 lines of `.command.err` to the console before
  returning `'ignore'`. The closure reads the work dir through Nextflow's
  path API, which also covers remote work dirs on Azure Batch.
- Logs of a **failed** task are copied by the same closure to
  `<outdir>/errors/<PROCESS>/<sample_id>.{out,err,log}`.
- Logs of a **successful** task that runs one of our scripts
  ([§2.2](#22-custom-logic-components)) are published to
  `<outdir>/<sample_id>/logs/<PROCESS>.log`, whatever
  `params.publish_intermediates` is. Nextflow does not publish the outputs
  of a failed task, but the same lines are in its stderr.
- `VALIDATE_SAMPLESHEET` and `RUN_REPORT` serve the whole run and have no
  sample. The closure returns `'terminate'` for them, so a failure aborts
  the run. Their logs go to `<outdir>/logs/<PROCESS>.log` on success and
  `<outdir>/errors/<PROCESS>/<PROCESS>.{out,err,log}` on failure.
- Corrupt input is data too: `PARSE_SAMPLESHEET` (C1b) checks gzip and
  FASTQ integrity and writes `intake.json`, exiting 0. An `invalid`
  verdict routes the sample straight to `COLLATE` as `invalid_input`.
  A `valid` verdict with `dedup_required` routes through `DEDUPLICATE`
  before `CHOPPER`; its stats reach `COLLATE` as an optional input and
  `sample_status` is unchanged by the repair.
- Three guarantees stop a sample vanishing silently. **(a)** QC-only
  stages (`NANOPLOT_RAW`, `NANOPLOT_CLEAN`) join into `COLLATE` with
  `remainder: true`: a failed report leaves an empty slot, and
  `metadata.json` records `read_qc.unavailable_reason`. **(b)**
  `RUN_REPORT` always runs (its input has an empty-list fallback), so
  with zero bundles every samplesheet row reconciles as `error`. **(c)**
  `workflow.onComplete` logs a warning when any task was ignored, and
  `deploy/azure/run-wf5-azure.sh` prints a per-status summary and exits 3
  if any sample is `error` or `invalid_input`.
- An ignored task's outputs are absent, so every join into `COLLATE` is
  either *essential* (the sample drops out and becomes `error` through C7)
  or *remainder* (the sample proceeds without it). A stage that may fail
  is a remainder join only if nothing but `COLLATE` consumes its output:
  the NanoPlot reports, the assembly graph, the organelle map and the
  read-depth track. The
  plant_pt isoforms and the `DEDUPLICATE` stats are remainder joins too,
  because most samples have none. The rest are essential.
- A missing or empty graph, map or depth track leaves `sample_status` and the
  deliverables unchanged. `metadata.json` records it under `diagnostics`
  (`graph_svg`, `organelle_map_svg`, `depth_track`), each with `present` and
  `unavailable_reason`: null when present, `not_applicable` on a minimal
  bundle, otherwise a sentence naming the stage. A stage that failed
  points to `errors/<PROCESS>/<sample_id>.err`; one that ran but had
  nothing to draw writes an empty file and has no such log. The two
  renderer scripts must not catch their own errors: a defect has to fail
  the task, or its log is lost.
- Downstream stages (METAFLYE onward) are conditionally executed on
  `sample_status.status == "ok"`. Nextflow filter on the channel:
  `gated_ch.branch { ok: it.status == "ok"; failed: true }` — the failed
  branch skips straight to `COLLATE`.
- `COLLATE` accepts both branches; on the failed branch it emits the minimal
  bundle described in 2.1.3.
- `RUN_REPORT` is the join point across all samples; it does not care whether
  each sample succeeded or soft-failed, only that a `metadata.json` exists.

This means: **a single low-coverage sample in a batch of 100 does not stop
the other 99**, and the failure is fully visible in both the per-sample and
run-level reports rather than being an opaque pipeline error.

### 2.1.5 Sibling-organelle carry-over in the estimate

**The limitation.** [§2.1.2](#212-estimation-formula) totals *every*
recruited base against a nominal size fixed per `assembly_target`. RECRUIT
is coarse positive enrichment and deliberately does not separate the two
plant organelles ([CONSTITUTION principle 5](../CONSTITUTION.md)), so on
`plant_mt` the recruited pool carries a large plastid fraction — the
abundance gradient runs plastid → mitochondrion in plant tissue, the two
share real homology, and the `plant_mt` panel itself contains
plastid-derived (NUPT) sequence. Estimating from all recruited bases then
over-states mitochondrial depth, and the gate passes samples that should
soft-fail. This is [principle 7](../CONSTITUTION.md) in reverse: the gate
exists to stop a degraded sample producing confident-looking output, and
its own input was what hid the degradation.

Measured on the `INT-PLANT-01-mt` fixture (task 25 §2): **70.5 %** of
recruited bases were plastid, the gate reported 92.60× and `status: "ok"`,
and the mitochondrial-only estimate was **27.29×** — below the 30× MIN.
The assembly that followed was 61 % chloroplast by length, with the
genuine mitochondrial contigs at 7–8×.

**The resolution.** Where the declared target has a sibling organelle
panel, C2 maps the recruited pool against the declared panel and every
sibling, assigns each read to the panel it aligns to best on the
merged-interval metric of
[§3.7.2](03-organelles.md#372-aligned-fraction-is-merged-across-all-alignment-blocks),
and gates on target-assigned bases only:

```
estimated_cov = target_assigned_bases / nominal_organelle_size
```

Sibling map is the one C3 applies
([§3.7.1](03-organelles.md#371-homology-is-measured-against-sibling-panels-too)):
`plant_mt` ↔ `plant_pt`; `animal_mt` has no sibling, so every read that
aligns to its panel is target-assigned. Where the target's basis is
`aligned` ([§2.1.2](#212-estimation-formula)), the same split's
`target_merged_aligned_bases` is the decision figure instead; no second
mapping is run.
Ties fall to the sibling — a read equally explained by both organelles is
not evidence of target depth ([rule 18](../CONSTITUTION.md)). Subsampling
is unchanged: `seqtk sample` still draws uniformly from the whole pool, so
the realised reduction applies to the target-assigned fraction too.

`sample_status.json` records `coverage_basis`, `total_recruited_bases`,
`target_assigned_bases`, `target_merged_aligned_bases`,
`sibling_assigned_bases`, `sibling_organelle_fraction`, and
`sibling_panels_scored`, so an auditor can see both the corrected
estimate and what it corrected for.

**Fallback.** Where a required `.mmi` is absent from the bundle or
minimap2 fails, C2 warns to stderr, records `coverage_basis:
"total_recruited"` with `sibling_panels_scored: []` and null
`target_assigned_bases` / `target_merged_aligned_bases`, and estimates
from the whole pool, whatever basis is configured. A degraded reference bundle must not fail the
sample ([principle 8](../CONSTITUTION.md)).

**Post-assembly cross-check.** C3 additionally reports
`sibling_carryover` in `bin_metadata.json` — the fraction of *assembled*
bases binned as `sibling_organelle`, with a `sibling_carryover_warning`
above `params.bin_target_thresholds.<target>.sibling_warn_fraction`
(default 0.30, provisional pending
[§9 item 10](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking)).
This is the same signal measured where it is unambiguous, and it surfaces
in the report ([§6a.2](06a-reports.md#6a2-tab-outline-our-pipelines-content)).

**Not resolved here.** Filtering the sibling reads out at RECRUIT would
fix the root cause and stop METAFLYE spending its depth budget on the
wrong organelle. That sits on a [principle 5](../CONSTITUTION.md)
boundary and risks discarding genuine NUPT-spanning mitochondrial reads,
so it is held for
[§9 item 1](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking)
(RECRUIT filter strictness) rather than pre-empted.

### 2.1.6 Provenance of the two floors

Both numbers are **provisional**, and they are provisional in different
ways. Sweeping them properly is
[§9 item 2](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking).

**The warn floor (30×) has one supporting observation.** A client
`animal_mt` sample (`barcode06`, 86 MB ONT) estimated at **26.18×** was run
with the floor lowered to 20× on 2026-08-13. It assembled, but degraded
sharply against a sibling sample from the same batch (`barcode05`, 197 MB,
143×):

| | `barcode05` @ 143× | `barcode06` @ 26× |
|---|---|---|
| Target contig | 15,908 bp, circular | 5,895 bp, linear |
| Flye depth on target contig | 65× | 6× |
| Protein-coding completeness | 92 % (12/13) | 46 % (6/13) |
| tRNA / rRNA | 21 / 2 | 9 / 0 |
| Barcode loci recovered | 6 | 4 (`COX1`–`3`, `ATP6`) |

This is a single pair on one target, so it justifies 30× as a *warn*
threshold — the depth below which the operator should not trust
completeness — and not as a hard cut. Note that four loci including an
intact `COX1` still came out, which is precisely the result worth keeping.

**How the estimate compares with true depth.** Measured on client
`animal_mt` samples (task 79; recruited reads against the masked
`v2026.10` panel; true depth is the median per-base depth of cleaned
reads mapped back to the sample's own target contig, counting alignments
of at least 1 kb or half the read at 80 % identity or better):

| Sample | Whole reads | Aligned bases | True depth | Aligned / true |
|---|---|---|---|---|
| `barcode05` | 123.4× | 86.7× | 59× | 1.5 |
| `barcode06` | 13.1× | 5.8× | 4× (5 alignments) | 1.5 |
| `barcode13` | 960× | 895× | 1146× | 0.8 |
| R3-`barcode20` | 76.4× | 24.6× | 23× | 1.1 |

The whole-read estimate ran 0.8–3.3× true depth; the aligned estimate
runs 0.8–1.5×. The integration fixtures agree (recruited reads mapped
back with base-level alignment):

| Fixture | Whole reads | Aligned bases | True depth | Aligned / true |
|---|---|---|---|---|
| `INT-ANIMAL-01` | 573.4× | 148.1× | 116× | 1.3 |
| `INT-PLANT-01-pt` | 254.1× | 146.1× | 154× | 0.9 |
| `INT-PLANT-01-mt` | 28.5× | 5.8× | 6× | 1.0 |

Two biases remain and pull in opposite directions.
Aligned bases still include short repeat or NUMT hits on nuclear reads,
and a partial assembly is shorter than the nominal size, so the estimate
can read high. Where the sample's genome does not align to any panel
record (the AT-rich control region, or genes too divergent from every
representative) aligned bases under-count, so an under-referenced taxon
can read low. These samples do not show which dominates.

**The floors pre-date the `aligned` basis.** The 26.18× and 143× figures
above are whole-read estimates on the unmasked panel. On the current
basis the same two samples read 5.8× and 87×, so the supporting
observation for the warn floor now says only that it lies between
those; 30× is kept.

**The `animal_mt` hard floor (3×) has one supporting observation.**
`barcode06` assembles at an aligned estimate of 5.8× (true depth about
4×) and yields four loci including `COX1`, so a 10× floor on this basis
would discard a known-recoverable sample. The floor is there to skip
assembly where it clearly cannot work, since Flye needs overlapping
reads to build any contig; it is not a quality gate. Barcode quality is
checked downstream, and everything below the warn floor carries the
`low_coverage` warning. 3× leaves `barcode06` a margin of about two;
samples with essentially no organelle reads (`barcode08` 0.14×,
`barcode14` 0.20×) still fail. The cost of setting it too low is a wasted
assembly attempt on a doomed sample, while the cost of setting it too
high is discarding a recoverable `COX1`, and those costs are not
symmetric.

**The plant hard floor (10×) has no supporting data.** It applies to the
whole-read basis, which over-reads, and is set from first principles.
Nothing has been run at 10–20× on a plant target.

## 2.2 Custom logic components

Most stages are thin wrappers around off-the-shelf bioinformatics tools
(`minimap2`, `Flye`, `blastn`, `miniprot`, etc.) invoked
directly from a `script:` block. This section catalogues the places
where custom logic — Python scripts, non-trivial parsing, or novel
decision code — is required. Each item is:

- an in-house script living under `bin/` (Nextflow auto-stages `bin/`
  onto every process `PATH`);
- distributed inside a **small dedicated container** (`containers/<name>/`)
  per [§1a](01-pipeline-flow.md#1a-engineering-constraints) — no host-Python fallback;
- covered by unit tests independent of the Nextflow harness, so the
  logic is testable without spinning up the pipeline.

If you find yourself writing more than ~10 lines of `awk`/`bash` inside
a `.nf` script, promote it into `bin/` and add an entry here.

**Logging.** Every script logs through the shared module
`bin/src/logs.py`, one line per message, in UTC, to stderr and to the file
given by `--log-file`:

```
2026-12-30T10:15:02Z WARNING bin_target [INT-ANIMAL-01] sibling panel ...
```

Run-level scripts show `[-]` in place of the sample. Stdout is never used
for logs, because some scripts write data to it. Minimum messages:

| Level | What |
|---|---|
| INFO | Start, with key inputs and the thresholds in force; each slow step before it begins; main counts and decisions, with the reason; finish |
| WARNING | Anything skipped, treated as absent or replaced by a fallback, naming the file, the line where there is one, and the consequence |
| ERROR | The task is failing or a deliverable could not be produced; includes the traceback for an exception |

An input that is absent or empty by design is INFO. Skipped lines are
logged one by one up to a limit, then as a total. Scripts do not log per
read or per alignment, and never log submitter free text (`sample_info`,
`sample_type`, `storage_location`). Where the published logs go is in
[§2.1.4](#214-cross-sample-failure-isolation).

| # | Component | Container | Stage(s) | Purpose | Spec anchor |
|---|---|---|---|---|---|
| C1 | `parse_samplesheet.py` | `wf5/samplesheet:<tag>` (thin Python + `pandas`/`csv` + `pyyaml`) | [§2 stage 0](#2-stage-detail) | CSV validation beyond nf-schema's reach: `sample_id` uniqueness across the sheet, rejection of the reserved `sample_id` values `logs` and `errors` (any letter case; they are run-level folders in `outdir`), pipe-split of `reads`, reads classification (relative path or allow-listed `az://` URI; local absolute paths, other schemes and mixed sheets rejected with actionable errors; `--data-dir-set` flag, no filesystem access), entries emitted verbatim — resolution to `Path`s and the existence check happen on the launcher in `main.nf`, `assembly_target` normalisation + enum check `{animal_mt, plant_pt, plant_mt}`, ISO 8601 date warning-not-fail. Emits a normalised JSON array that Nextflow `splitJson`-consumes into the per-sample channel. | [§0](00-overview.md#0-input-sample-sheet) |
| C1b | `intake_reads.py` | shares the `neoformit/daff-wf5-scripts` image (Python stdlib only; `VALIDATE_SAMPLESHEET` moved onto it too, closing the unpinned `python:3.12-slim` TODO) | [§2 stage 0](#2-stage-detail) | Per-sample intake check, run inside `PARSE_SAMPLESHEET` (the single consumer of raw reads). For each input file in samplesheet order: gzip detected by magic bytes, whole stream decompressed (truncation, corruption or trailing garbage = `gzip_stream`), then four-line FASTQ structure checked (`truncated_record`, `length_mismatch`, `bad_header`, `bad_separator`, `empty`). Reading stops at a file's first error; every file is still checked. If all pass, writes one gzip FASTQ (gzip inputs byte-concatenated, plain inputs compressed) and `intake.json` (`wf5/intake/v2`: `status` `valid` or `invalid`, per-file records/bytes/error, `total_records`, plus a sample-level `duplicates` block). **Duplicate read IDs** are tracked across every input file of the sample (ID = first header token, without `@`; each ID keeps a short digest of sequence + quality). A repeat with the same digest is *identical* and the sample stays `valid` with `dedup_required: true` (repaired by `DEDUPLICATE`); a repeat with a different sequence or quality is *conflicting* and makes the sample `invalid` (`conflicts` names the file, count and an example ID; C6 words it as `invalid_input`). A structural error wins: duplicates are reported only for a structurally valid sample. **Always exits 0** once `intake.json` is written; an `invalid` verdict is data and `COLLATE` (C6) classifies it `invalid_input`. | [§2.1.4](#214-cross-sample-failure-isolation) |
| C2 | `coverage_gate.py` | `wf5/coverage-gate:<tag>` (Python stdlib only + `seqkit`/`seqtk`/`minimap2` in `PATH`) | [§2 stage 6](#2-stage-detail) | Reads `seqkit stats -T` output, maps the recruited pool to the declared panel and any sibling panel and splits it by panel ([§2.1.5](#215-sibling-organelle-carry-over-in-the-estimate)), computes `estimated_cov` on the target's configured basis (`--basis`, aligned bases or whole reads — [§2.1.2](#212-estimation-formula)) from the per-target limits table, executes the four-branch decision (soft-fail / degraded passthrough / passthrough / subsample — [§2.1.3](#213-decision-matrix)), invokes `seqtk sample -s $seed` when subsampling, and writes `sample_status.json` + `coverage.json`. **Always exits 0** so a coverage decision is data, not a Nextflow error ([§2.1.4](#214-cross-sample-failure-isolation)); a missing panel index degrades to a whole-pool estimate rather than failing the sample. `minimap2` is in the image from task 25 — C2 is no longer stdlib+`seqkit`/`seqtk` only, and now takes the reference bundle as a staged input. | [§2.1](#21-coverage-gate-2-stage-6) |
| C3 | `bin_target.py` | `wf5/bin-target:<tag>` (Python + `biopython` + `pysam`/`mappy` for GFA/BAM parsing) | [§2 stage 9](#2-stage-detail) | Per-contig classification per [§3.7](03-organelles.md#37-target-binning-criteria-per-assembly-target): (a) merged-interval aligned fraction + identity vs the declared panel (`${assembly_target}.mmi`), (b) the declared panel out-scoring every sibling organelle panel, with (c) coverage as the dominance ranking among admitted candidates and (d) longest-ORF as a recorded diagnostic only. Thresholds are per-target ([§3.7.6](03-organelles.md#376-revised-per-target-criteria)). Selects the dominant target contig (all candidates for `plant_mt`), records secondaries in a diagnostic TSV, and records circularity from Flye's `circ.` column with end-overlap fallback ([§3.7.4](03-organelles.md#374-circularity-comes-from-flye-not-from-end-overlap)). | [§3.3](03-organelles.md#33-specific-issues-and-decisions), [§3.7](03-organelles.md#37-target-binning-criteria-per-assembly-target), [§9 item 10](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking) |
| C4 | `plastid_canonicalise.py` — in-house implementation of the algorithm in [§3.6](03-organelles.md#36-plastid-quadripartite-canonicalisation), specified in full by [plastid-canonicalisation.md](plastid-canonicalisation.md). | shares `wf5/bin-target:<tag>` (invoked by C3 on the plant-cp branch) | [§2 stage 9](#2-stage-detail), plant-cp branch only | Parses Flye's `assembly_graph.gfa`, classifies edges by length + depth (LSC = longest, IR = deepest, SSC = remainder for the 3-edge case), orients the IR from the graph's links and records whether they support every junction, emits `path1.fasta` and `path2.fasta` for the two SSC-orientation isoforms. Handles the 1-edge (resolved circle passthrough) and N≠3 (diagnostic-only) cases explicitly. Written in-house from the algorithm specification. | [§3.6](03-organelles.md#36-plastid-quadripartite-canonicalisation) |
| C5 | `validate_barcodes.py` | `wf5/barcode-validate:<tag>` (Python + `biopython`) | [§2 stage 13](#2-stage-detail) | **Subsets** stage 12's `cds.gff` to the loci named in `assets/loci.json` (canonical symbol match via the alias table in `assets/organelle_gene_sets.json`, task 77), then validates each: per-locus length check, ORF check under the target-appropriate NCBI genetic-code table (table 11 for `plant_pt`, table 1 for `plant_mt`, table 2/5 clade-trial for `animal_mt` — independent of, and not necessarily equal to, C9's per-sample selection below), internal-stop check, protein-identity threshold (`--min-identity`, from `params.barcode_min_identity.<target>`). Loci the panel declares with primers go through in-silico PCR instead ([§2.4](#24-primer-defined-barcodes); `insilico_pcr.py`). The panel is read and validated by the shared `locus_panel.py`, which `VALIDATE_SAMPLESHEET` also runs once at launch so a malformed panel stops the run. Emits `barcodes.fasta` (`pass` and `partial` loci) + a per-locus `validation.tsv` recording pass/partial/fail reasons for every panel locus, including `not_found`. **Does not run miniprot and does not re-derive CDS coordinates** — it consumes stage 12's alignment, which is what keeps a barcode identical to (or, for a `partial`, a verbatim sub-span of) the annotated feature. Redundant panel hits collapse to one locus per gene by the shared `annotation_gff.cluster_loci` (same function as C8; task 63): hits are keyed on the canonical gene symbol (the alias table folds `cox3`, `COIII` and `COX3` to one gene) and share a locus only when they are on the same contig and strand and an exon of one overlaps an exon of the other, so a hit lying in another's intron, or the same gene in the other inverted-repeat copy, is a separate locus. A winner whose exons overlap a better winner of the same gene on the opposite strand is dropped as an antisense artifact. **Single-copy targets** (`--single-copy`, from `params.annotate.<target>.single_copy`; task 78): after clustering, only each gene's best locus (by `annotation_gff.split_single_copy`, the same function C8 uses) is validated, so a barcode is always cut from the annotated primary. Secondaries never reach `validation.tsv`. **`animal_mt` clade trial** ([§3.3](03-organelles.md#33-specific-issues-and-decisions)): attempts NCBI tables 2 (vertebrate) and 5 (invertebrate) per locus, picks the one with a valid ORF, records the chosen table in metadata. **Partial recovery** (task 51, [brief.md §7](brief.md)): a locus that clears the length and identity floors but fails the internal-stop check under every configured table is not dropped outright when the stop sits in a short, isolated stretch — the longest stop-free stretch (same codon-block segmentation the CIGAR-aware ORF check already uses) is shipped as an explicitly labelled `partial`, provided it is at least `params.barcode_partial_min_nt` nt (default 100; 0 disables the rescue) and maps to a single CDS exon (a rescue that would span an exon junction fails instead of guessing a spliced sub-range). `n_internal_stops`, `source_start`/`source_end`/`source_length_nt` record the full picture alongside the emitted span. | [§3.2](03-organelles.md#32-per-stage-parameter-selection), [§3.3](03-organelles.md#33-specific-issues-and-decisions) |
| C9 | `select_genetic_code.py`, run by its own `SELECT_GENETIC_CODE` process | shares `EXTRACT_BARCODES`'s `neoformit/daff-wf5-scripts` image — the miniprot biocontainer used by `MINIPROT_CDS` itself has no Python, so this can't share that process/container (rule 14) | [§2 stage 12](#2-stage-detail), `animal_mt` only | Picks between `MINIPROT_CDS`'s per-table candidate `cds.gff` files: for each, sums the best miniprot alignment score (`mRNA` column 6) per gene across the panel, then selects the highest total, tie-broken on distinct gene count and finally on trial order. Deliberately ignores `Frameshift`/`StopCodon` flag counts — they are symptoms of the wrong table, not an independent signal (task 38 §2). Copies the winning candidate to `cds.gff` and writes `genetic_code.json` recording the winner and every candidate's score/gene count — the audit trail for a decision made under uncertainty ([rule 16](../CONSTITUTION.md)). Not invoked for single-table targets (`plant_pt`, `plant_mt`), which get `cds.gff`/`genetic_code.json` resolved directly inside `MINIPROT_CDS` (plain shell, no Python needed). | task 38 §2/§3 |
| C8 | `annotate_summary.py` | shares the `ANNOTATE` MITOS2 biocontainer (stdlib-only) | [§2 stage 13a](#2-stage-detail) | **barrnap input (task 65):** parses barrnap's GFF3 (`--barrnap-gff`, `seqid` already the FASTA's own record id, no remap), keeps `tRNA`/`rRNA` rows and renames them to plastid nomenclature (`tRNA-Leu` + anticodon `caa` → `trnL-CAA`, `16S_rRNA` → `rrn16`); the raw name stays in `OriginalName=` and barrnap's `product=` is untouched. A CAU anticodon is `trnM-CAU` with `Note=CAU isotype ambiguous: fMet/Met/Ile`, never guessed as `trnI`/`trnfM`. Unrecognised names keep the raw name and are counted in `non_cds_unnormalised`. Writes `non_cds_completeness` (rRNA found/missing against the gene set — `rrn4.5` is expected missing; the tRNA count is descriptive, with no fraction computed from the approximate denominator) and `non_cds_known_gaps` (list of `{code, text}`; a list for `barrnap`, `[]` for `mitos2` where none are measured yet, `null` with no annotator). A barrnap non-zero exit, or exit 0 with zero tRNA/rRNA rows, gives `annotator_failed` naming the tool and code. `cds_crosscheck` and `cds_rescued` are `null`. Merges `cds.gff` with a specialist annotator's non-CDS features into one GFF3 keyed by contig name; rewrites `seqid` (MITOS2 writes one output subdirectory per input record, indexed internally); cross-checks the annotator's CDS calls against miniprot's, records agreements, single-source calls and coordinate conflicts, and **acts on exactly one bucket** — `annotator_only` (task 39). A call with no miniprot counterpart at all is rescued into a real CDS feature when (1) its name canonicalises into the target's `protein_coding` set (an off-panel call like a LAGLIDADG homing endonuclease never rescues) and (2) its it doesn't occupy the same locus as a same-strand miniprot CDS, judged as overlap covering ≥ 50 % of the shorter of the two features (a position-based guard, not just a name test — a call whose name fails to canonicalise can still be a positional duplicate). The test is a fraction, not any-overlap: compact organelle genomes routinely abut neighbouring genes by a few bp — the canonical 7 bp `ATGATAA` ATP8/ATP6 junction is evidence a gene is real, not evidence of duplication — so an any-overlap guard would reject the short, fast-evolving genes the rescue exists to recover. Off-panel outranks overlap when reporting the reason a call was held back, since an off-panel call would never rescue whatever its coordinates. Calls held back either way stay in `annotator_only` with the reason; rescued genes are also listed in `cds_rescued` and count toward `protein_coding_completeness`. Fragment-suffixed MITOS2 calls (`atp8_0`/`atp8_1`) fold to one canonical name during normalisation and, where they overlap, cluster to the longest-spanning call so a fragmented gene rescues once, not twice. Clustering is keyed on canonical gene name and runs *after* the guards, both deliberately: a position-only cluster would silently collapse two different abutting genes and lose one with no record, and clustering before the overlap guard would let a colliding fragment win on length and discard a clean sibling that was rescuable. a rescued feature's CDS is assembled from its MITOS2 `exon` row(s) (which carry the reading frame the `gene` row's `.` phase doesn't), not synthesised from the `gene` row's span. `coordinate_conflicts` is unactioned — miniprot remains authoritative wherever both methods called a gene. A rescued feature's GFF `source` column reads `mitos`, a miniprot feature's reads `miniprot`, so a reader can separate the two without consulting the summary JSON; `cds_source` in the summary is a per-source feature count (`{"miniprot": n, "mitos": m}`), not a single string, once two sources can contribute. Normalises gene names for comparison against `assets/organelle_gene_sets.json`; computes protein-coding completeness; writes `annotation_summary.json`. Five statuses — `no_assembly`, `ok_cds_only`, `annotator_failed`, `ok`, `no_features`. `annotator_failed` is a non-CDS annotator that was configured and invoked but parsed to zero non-CDS features (distinct from `ok_cds_only`, where no annotator was configured at all); the annotator's exit code is recorded in `annotation_summary.json`'s `annotator_exit_code` regardless of outcome, `null` when no annotator ran (task 41). **`genetic_code_agreement`** compares two independently-derived values — the table `MINIPROT_CDS`/C9 actually selected for this sample (`genetic_code_cds`, read from `genetic_code.json`) against the table the non-CDS annotator was *configured* with (`genetic_code_annotate`, e.g. MITOS2's fixed `params.annotate.animal_mt.genetic_code = 5`). Before task 38 this compared MITOS2's configured table against a config constant that could not see C9's per-run choice, so it could only ever agree with itself; a `false` here is now a real QC signal (a vertebrate sample where MITOS2 stayed configured for invertebrate, or vice versa) — see [tasks/todo.md](../tasks/todo.md)'s `RUN_REPORT` item. MITOS2's own `--code` is deliberately left independent of C9's selection rather than following it, so the cross-check keeps its value (task 38 §4). **Locus clustering** uses the shared `annotation_gff.cluster_loci` (also used by C5), keyed on the canonical gene symbol via the shared alias functions in `annotation_gff.py` (task 77); each winning miniprot `mRNA` line gains `Name=<canonical>` while `Target=` keeps the raw reference label, and `gene_symbol` prefers `Name=`. Same gene, contig and strand with overlapping exons, highest identity wins, ties broken on leftmost start then lowest mRNA ID; a winner whose exons overlap a better same-gene winner on the opposite strand is dropped (task 63). **Never de-duplicates by gene name on a multi-copy target** (inverted repeats and plant-mt repeats are genuine — this is why fragment clustering is overlap-based, not name-based, and non-overlapping same-name loci stay separate). **Single-copy rule (task 78):** with `--single-copy` (`params.annotate.<target>.single_copy`, true for `animal_mt`), `annotation_gff.split_single_copy` keeps each gene's best locus winner (same `_winner_key`: highest identity, then leftmost, then lowest mRNA ID; across contigs too) as the **primary** and records every other winner as **secondary**. The GFF holds primaries only; cross-check, rescue, completeness and `contigs_annotated` see primaries only, so a secondary never makes a gene count as found and never blocks a rescue. `annotation_summary.json` gains `secondary_loci`: a list of `{gene, seqid, strand, start, end, exons, identity, mrna_id, raw_label, primary_mrna_id, reason}` (`reason` is `single_copy_gene`; `identity` is miniprot's, secondaries get no blastp score), `[]` when none were found and `null` when the rule was not applied (a multi-copy target, or `no_assembly`). The known cost: a gene split across two contigs keeps one fragment as primary and records the other as secondary, still visible in the summary and on the map. `$schema` is `wf5/annotation-summary/v5` (C11 then writes v6). **Always exits 0** — annotation is supplementary and must not abort a batch. | [§8 item 3](07-open-questions.md#8-remaining-open-questions) |
| C10 | `translate_annotation_cds.py` | shares `EXTRACT_BARCODES`'s `neoformit/daff-wf5-scripts` image (Python + `biopython`) | [§2 stage 13a cont'd](#2-stage-detail) | Parses `ANNOTATE`'s merged GFF (shared `annotation_gff.py`, also used by C11 — one definition of "one CDS feature" regardless of provenance), splices each feature's CDS from the assembly via `extract_cds_seq` (reused from C5's `validate_barcodes.py`, not reimplemented — [rule 19](../CONSTITUTION.md)), and translates it whole-sequence (truncated to a full codon count) under `annotation_summary.json`'s `genetic_code_cds` — not the CIGAR-segmented path C5 uses for barcode ORF validation, since a rescued feature has no CIGAR and two translation paths would defeat a comparable score. Writes one protein FASTA per canonical gene (`queries/<GENE>.faa`, matching the panel file name) so the next step can `blastp -subject` each gene against its own panel file. A feature that translates to nothing (empty splice) is silently absent from `queries/` — the join step still emits it with an explicit `null` score. | task 40 §2 |
| C11 | `annotation_scores.py` | shares `EXTRACT_BARCODES`'s `neoformit/daff-wf5-scripts` image | [§2 stage 13a cont'd](#2-stage-detail) | Reads `SCORE_ANNOTATION_BLASTP`'s `blast.tsv`, picks the best hit per feature (highest bitscore, ties broken on `pident`; malformed/truncated rows skipped with a warning, not fatal), and writes the scored GFF (score triplet appended to each mRNA line's attributes, `null` where there is no hit) + `annotation_summary.json`'s `cds_scores` list (`id`, `gene`, `seqid`, `start`, `end`, `source`, `pident`, `qcovhsp`, `bitscore`, `sseqid`). Never reads or reasons about the summary's `status` field and never drops a feature — scores are data, not a gate (task 40 §5). Scores the GFF's features only, so `secondary_loci` (task 78) carries no blastp score and passes through untouched. Bumps `$schema` to `wf5/annotation-summary/v6`. | task 40 §6 |
| C13 | `rotate_target.py`, run by its own `ROTATE_TARGET` process | shares `EXTRACT_BARCODES`'s `neoformit/daff-wf5-scripts` image — the miniprot biocontainer used by `ROTATE_ANCHORS` has no Python (rule 14, same constraint as C9) | [§2 stage 9a](#2-stage-detail), `animal_mt` and `plant_pt` | Rotates each circular target contig to start at its anchor gene. Circularity is read from `bin_metadata.json` (`circular_method` `flye_circ` or `end_overlap`), not re-tested. Per contig: the first anchor gene in config order with any hit wins (order beats score); within a gene the highest miniprot score wins, then lowest start, then lowest table. A minus-strand anchor reverse-complements the contig. The start estimate is the first aligned base extended upstream by 3 × (`query_start` − 1) bp, wrapping around the circle. Rotation is a permutation — same length and bases — except where a tandem duplicate is collapsed (below); FASTA header lines are unchanged. Statuses: `rotated`, `not_configured`, `no_target`, `not_circular`, `no_anchor`. When tandem params are passed, each circular contig also gets a `tandem` record with status `not_tested`, `single`, `collapsed` (cut back to one copy) or `unresolved` (repetitive but not tiling; unchanged, warned), decided by a circular k-mer period test ([§3.8](03-organelles.md#38-animal-mitogenome-rotation)). **Plastome mode** (`--lsc-anchors`/`--ssc-anchors`): reads the region lengths from `bin_metadata.json`, turns the LSC and SSC to their conventional orientations and rewrites both isoforms ([§3.6](03-organelles.md#36-plastid-quadripartite-canonicalisation)); statuses `framed`, `no_anchor` (LSC), `not_canonical`, `single_edge`, `no_target`. When nothing is reoriented, C4's isoforms are copied through. Writes `rotation.json` (`wf5/rotation/v3`) with one record per contig (`length_bp` is the output length, `input_length_bp` the input), a top-level `status` taken from the longest contig, and `plant_pt_frame` (null outside plastome mode). Always exits 0 except on unreadable input, or region lengths that do not match the sequence. | task 76_animal_mt_rotate_to_cox1.md; task 75_circular_tandem_duplicate_contigs.md; task 81_plant_pt_conventional_frame |
| C14 | `target_depth.py`, run by its own `TARGET_DEPTH` process | shares C2's `neoformit/daff-wf5-coverage-gate` image (Python 3.12 + minimap2) | [§2 stage 9b](#2-stage-detail) | Runs minimap2, filters the alignments, counts depth per position, folds the overhang of circular contigs back to the start and writes `depth.json`. Exits non-zero if minimap2 fails. | [§2.3](#23-read-depth-along-the-target) |
| C12 | `annotate_graph_svg.py` | shares `EXTRACT_BARCODES`'s `neoformit/daff-wf5-scripts` image — the BandageNG biocontainer has no Python on either side of the render, so C12's two entry points run as their own processes, `ALLOCATE_GRAPH_SENTINELS` (before) and `ANNOTATE_GRAPH_SVG` (after) `BANDAGE_NG`'s unchanged `image` call, rather than inside BandageNG's own container (rule 14, same constraint as C9; task 47 §4.2 route (b) — a third process beyond what that section's "one more process" estimate anticipated, since allocation must precede the render and annotation must follow it) | [§2 stage 10](#2-stage-detail) | Turns BandageNG's semantically flat Qt SVG export into a node-labelled, bucket-coloured one. `ALLOCATE_GRAPH_SENTINELS` generates the `name,color` sentinel CSV consumed by `BandageNG image --color` (one unique `#RRGGBB` per GFA segment, allocated deterministically from segment order — verified byte-identical across reruns; **BandageNG's own node layout is not deterministic**, confirmed by rendering the same GFA+CSV twice against the pinned biocontainer and diffing the output — node positions/path geometry differ between runs even with `--iter 0`, so the *published* `graph.svg` is not byte-identical across pipeline reruns, only each node's identity/colour mapping is — task 47 Outcomes); `ANNOTATE_GRAPH_SVG` then post-processes the render: for each `fill="#rrggbb"` matching a sentinel, looks up the segment's binning bucket (task 52, via `bin_metadata.json`, joined in `main.nf` from `BIN_TARGET`, now stage 9) and replaces the fill with that bucket's colour — or the neutral display colour if no traversing contig is classified — and attaches `data-node="<segment>"`, `data-contigs`, `data-bucket` (omitted when neutral) plus a `<title>` child naming the bucket(s) (native browser tooltip, no JS required). Also parses `assembly_info.txt`'s `graph_path` column to attach `data-contigs` — the contig(s) whose path traverses that segment — as a comma-separated list, because the segment↔contig relation is many-to-many (a plastid inverted-repeat edge is traversed twice, and a repeat edge can be shared between a target and an off-target contig). **Never resolves a mixed segment to one bucket**: where an edge is traversed by contigs in different bins, it gets its own explicit `mixed` colour/label naming every bucket involved, rather than picking one ([principle 7](../CONSTITUTION.md)) — `bin/contig_bucket.py` holds the one shared classification → bucket → colour mapping also used by the report's contig table and coverage chart. A sentinel that matches no path (node not drawn) and a path whose fill matches no sentinel are both warnings, not errors. **Fails normally on a defect**, so its log is kept, and the sample proceeds without a graph ([§2.1.4](#214-cross-sample-failure-isolation)); a missing/empty/malformed `bin_metadata.json` degrades to the all-neutral colouring, and the unannotated SVG is never passed on, since its placeholder colours could be misread as buckets. | task 47_bandage_interactive_svg.md, task 52_graph_bucket_colouring.md |
| C6 | `collate.py` | `wf5/report:<tag>` (shared with C7 and the report renderer — Python + Jinja2 per [§6a.5](06a-reports.md#6a5-report-implementation-boilerplate)) | [§2 stage 15](#2-stage-detail) | Detects the [`COVERAGE_GATE`](#21-coverage-gate-2-stage-6) soft-fail marker and dispatches to either the full or minimal per-sample bundle, aggregates upstream outputs into the layout in [§0](00-overview.md#0-input-sample-sheet), emits `metadata.json` (sample meta + tool versions + reference-bundle version + `read_qc` (task 43a §4.1) + `MINIPROT_CDS`'s `genetic_code.json` — the selected table and, on `animal_mt`, every candidate considered, per [rule 16](../CONSTITUTION.md) and task 38 §4), and invokes the report renderer (`bin/report/report.py`) to write `report.html`. For `ok` / `low_coverage` samples it also derives `recovery` (task 69_partial_recovery_flag.md): `partial` when the summed target FASTA length is under `partial_recovery_min_fraction` × `expected_target_size.<target>.min_bp`, or any panel locus is `not_found`; `unknown` (fail closed) when an input is missing. The "clean recovery" reason is therefore conditional on `recovery.completeness == complete`. | [§6a.5](06a-reports.md#6a5-report-implementation-boilerplate) |
| C7 | `run_report.py` | shares `wf5/report:<tag>` with C6 | [§2 stage 16](#2-stage-detail) | Cross-sample join: reads every per-sample `metadata.json` and its `sample_status` field — `ok` / `low_coverage` (assembled under the warn floor) / `no_assembly` (recruited but nothing assembled) / `no_barcode` (assembled but no locus extractable) / `fail` (coverage-gate soft-fail), the vocabulary of [principle 7](../CONSTITUTION.md) — adds `invalid_input` (the uploaded reads failed the C1b intake check, including conflicting duplicate read IDs; C6 emits it) and `error` (unexpected tool crash), the one value C7 derives itself because a crashed sample never produced a `metadata.json`. With zero bundles every samplesheet row is `error`; `RUN_REPORT` runs regardless. `no_assembly` and `no_barcode` stay distinct in the run summary, never collapsed into one "no recovery" bucket. Emits `run_manifest.json` (samplesheet snapshot + reference-bundle version from [§4.4 manifest](04-reference-data.md#44-consolidated-build-script) + pipeline commit + invocation timestamp), and renders the run-level HTML via the same Jinja machinery as C6. Each sample's `recovery` block is carried into the manifest and the summary table's partial and `long` markers (task 69_partial_recovery_flag.md), and its `rotation` block for the `collapsed` / `unresolved` markers. | [§6a.4](06a-reports.md#6a4-run-level-run-reporthtml) |

**Non-workflow custom logic (pipeline-adjacent):**

- `scripts/build_refs.sh` (or `.py`) — the consolidated reference-bundle
  builder described in [§4.4](04-reference-data.md#44-consolidated-build-script). Not
  invoked by the workflow at run time; produces the versioned
  `refs/v<YYYY.MM>/` directory that `params.kingdom_refs` points at.
  Emits `manifest.json` with SHA256 digests, source URLs, release tags
  per input. Runs in its own container (`wf5/ref-build:<tag>`) with
  `minimap2` + `blast+` + `datasets`/`efetch` + `pandas`.

**Container consolidation:** C3 and C4 share one container because C4 is
invoked as a helper by C3. C6 and C7 share one container with the report
renderer because all three are Python + Jinja2 with the same static
assets. C1, C2, and C5 each stand alone — their tool surfaces don't
overlap enough to justify a fatter shared image. C8 adds **no** image: it
runs inside the MITOS2 biocontainer that stage 13a already pulls, which
is why it is constrained to the Python standard library — no `biopython`,
no `pandas`. C10 and C11 add **no** image either: both share C5/C9's
`neoformit/daff-wf5-scripts` image (task 40 needs the same biopython
already pinned there), and the blastp step between them reuses
`BLAST_VALIDATE`'s pinned BLAST 2.17.0 image rather than the MITOS2
image stage 13a itself runs in — the BLAST image has no Python
interpreter at all, so it could not have hosted C10/C11 even had that
been preferred (task 40 §4). Net: **five bespoke images** for custom
code, plus per-tool biocontainers for the off-the-shelf stages (see
[§1a](01-pipeline-flow.md#1a-engineering-constraints)).

**Deps in the image, code at runtime.** Each bespoke image is a lean
base (Python interpreter + `pip install -r requirements.txt` + any
system tools the component shells out to). **The Python source is not
baked in.** At runtime, the source under `scripts/` is delivered to
the container so a code edit does not require a rebuild:

- **Nextflow-native path (all executors):** helper scripts live under
  `bin/` — Nextflow auto-stages `bin/` onto every process's `PATH` in
  the work directory. Any script placed there is callable by name
  inside the container. This works on Docker, Azure, AWS Batch, K8s,
  and HPC identically.
- **Local dev shortcut (Docker only):** for iterating on a
  larger `scripts/` tree without touching `bin/`, add
  `containerOptions '-v ${projectDir}/scripts:/opt/wf5/scripts:ro'`
  on the process (guarded behind a profile so it's dev-only). Do
  not use this on remote executors — the host path won't exist on
  the compute node.

Net effect: `images.yml` rebuilds only when `requirements.txt` or the
`Dockerfile` changes ([§5b](05-test-data.md#5b-ci)); day-to-day Python edits ship
via the next `nextflow run` without a Docker step.

**Test surface:** each `bin/*.py` gets a unit-test file under
`scripts/tests/` covering its decision logic against synthetic
fixtures, with external tool calls (`seqkit`, `seqtk`, `minimap2`,
etc.) mocked at the subprocess boundary so the module is imported
in-process rather than spawned — this is also what makes the module's
branches visible to `coverage` (see
[§5a](05-test-data.md#5a-tests)/[§5b](05-test-data.md#5b-ci)).
Nextflow-level integration testing is separate (P0 `-profile test`
covers channel wiring; P1+ tests exercise real tools). The unit tests
run in the shared `neoformit/daff-wf5-scripts:test` image in CI, not
per-component containers — see [§5b item 4](05-test-data.md#5b-ci).

## 2.3 Read depth along the target

`TARGET_DEPTH` (stage 9b, C14) measures how many reads cover each
position of the final target. It is data, never a gate
([§3.7.3](03-organelles.md#373-coverage-is-a-ranking-signal-not-a-gate)):
it changes no status, binning or barcode, and if it fails the sample
completes with the track recorded as unavailable
([§2.1.4](#214-cross-sample-failure-isolation)).

- **Reads.** The gated FASTQ, which is what `METAFLYE` assembled. Where
  the gate subsampled, `subsample_fraction` scales depth back to the
  recruited pool.
- **Sequence.** `ROTATE_TARGET`'s output, so positions match
  `organelle_assembly.fasta`, the GFF and the organelle map.
- **Alignments.** minimap2 `map-ont`, primary only, every mapping quality
  (0 is normal in repeats). An alignment counts when its identity
  (matches / alignment length) reaches `min_identity` and it is at least
  `min_aligned_bp` long or covers `min_read_fraction` of its read. This
  leaves out nuclear reads with a short organelle-like stretch.
- **Circular contigs.** The first `circular_overhang_bp` are repeated
  after the end, so reads crossing the origin align, and depth there is
  folded back to the start. A read longer than the overhang can give two
  alignments that share read bases; each read base is counted once. A
  plastome rebuilt from the graph (`substitution_applied`) counts as
  circular. Linear contigs keep their real fall-off at the ends.
- **Repeats.** A read lying wholly inside a repeat is placed on one copy,
  so the copies share those reads (plastid IR, plant mitochondrial
  repeats). The report caption says so; nothing is corrected.

`depth.json` holds, per contig, the window size and the mean depth per
window (at most `windows` points) with the summary figures. `COLLATE`
copies it to `diagnostics/` and lifts the summaries into
`metadata.json` as `assembly.depth`: per contig `median`, `mean`, `p5`,
`p95`, `low_depth_fraction` and `zero_depth_runs` (1-based, inclusive);
and per sample `sample_median` (over every target position) and
`gate_estimate_ratio`, the gate's post-subsample estimate divided by that
median. The ratio is recorded to calibrate the gate
([§9 item 2](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking))
and used for nothing else.

## 2.4 Primer-defined barcodes

Some barcodes are not coding sequence, so protein alignment cannot find
them. The panel declares these with a primer pair
([§4.3](04-reference-data.md#43-protein-panel-and-barcode-selector)) and C5
takes the sequence between the two primer sites on the target contigs.

| Target | Locus | Region | Mismatch limit | Length (nt) |
|---|---|---|---|---|
| `plant_pt` | `psbA` | `trnH-psbA` spacer | 6 | 100–2000 |
| `plant_pt` | `trnL` | `trnL-UAA` intron | 5 | 100–2000 |
| `animal_mt` | `12S` | partial 12S rRNA | 6 | 200–600 |
| `animal_mt` | `16S` | partial 16S rRNA | 6 | 250–800 |

The `psbA` CDS is never shipped as a barcode, including when the spacer
cannot be extracted: one name must not mean two sequences.

- **Search.** Both strands, and across the origin of a circular contig.
  A contig is circular if `bin_metadata.json` says so, or if the target is
  the whole plastome built by C4. Each primer may have up to
  `max_mismatches` mismatches; an ambiguous base counts as one.
- **Fallback primers.** A locus may list further pairs, each with its own
  limits. They are tried only when the first pair gives no product of the
  right length; the closest-matching one is used. A genome the first pair
  recovers therefore never changes. The primer columns name the pair used,
  and so does the task log. Fallback barcodes cover a different stretch of
  the same gene, so they do not align end to end with first-pair ones.
- **Closest match first.** Among products inside the length range, only
  those with the fewest mismatches in their worse primer are kept, so a
  looser site is used only when no closer one exists. The number of weaker
  products passed over is recorded in `weaker_products_ignored` and shown
  in the report, so the choice is never silent.
- **Output.** Primers are trimmed, because in laboratory sequences those
  bases come from the primer. The sequence runs from the forward to the
  reverse primer, whichever strand it lies on. It keeps short ends of both
  flanking genes. The FASTA header adds `region=` and `method=` after the
  ID.
- **Coordinates.** A product that crosses the origin has `end` greater than
  the contig length, as in GFF3.

| Outcome | `status` | `reason` |
|---|---|---|
| One product, or several with an identical sequence (inverted-repeat copies, each shipped) | `pass` | |
| A primer has no site within the limit | `not_found`, but not counted against recovery completeness | `primer_site_not_found` |
| Both have sites, but none face each other on one contig | `not_found` | `primers_not_paired` |
| Every product is outside `product_length` (the shortest is listed) | `fail` | `product_length_out_of_range` |
| Equally close products with different sequences (all are listed) | `fail` | `multiple_products` |

**Audit trail**, in place of a `cds.gff` row: `validation.tsv` gives each
primer's name, sequence, position and mismatches (the closest site when
nothing was extracted), and `coords.gff` gives the product and both primer
sites. Every row, CDS or not, states its `region` and `method`; columns that
do not apply to the method read `not_applicable`. `gene_overlap` is `false` when neither
primer site overlaps the gene the locus is named after. That is a warning
and never changes the status. It reads `not_applicable` for loci named after
an RNA gene, which `cds.gff` does not hold; CI checks those against the
annotation instead. `reference_coverage` is the fraction of the reference
protein a CDS barcode spans; it is information only and never changes the
status.

**Why not `seqkit amplicon`.** It returns only the longest match for a
primer pair, so it cannot report multiple products, and it does not handle
circular contigs.

**Primer limits** were set by running each pair against every genome in the
RefSeq BLAST DBs of bundle `v2026.11`: 15,233 plastid (algae and parasites
included) and 15,603 metazoan mitochondrial. The chance rate is how often a
product appears in the same genomes reversed (not complemented), where every
product is a false positive. Each limit is the highest with a chance rate
below 0.1 %.

| Locus | Limit | One sequence | Conflicting | None | Chance rate | Chance rate, one looser |
|---|---|---|---|---|---|---|
| `psbA` | 6 | 14,224 (93.4 %) | 70 | 939 | 0 % | 0.7 % |
| `trnL` | 5 | 14,260 (93.6 %) | 6 | 967 | 0.05 % | 8.9 % |
| `12S` | 6 | 14,804 (94.9 %) | 6 | 793 | 0.01 % | 0.7 % |
| `16S` | 6 | 15,201 (97.4 %) | 18 | 384 | 0.01 % | 3.3 % |

Looser is not safe: at 60 % primer identity a chance product appears in
17–100 % of genomes, because the primers are only 20–25 nt. Adding other
published primer pairs gains 0.3–0.6 % and can shift the ends of the
barcode, so there are none for the same group of organisms.

**Fallback pairs for `animal_mt`.** The first pairs miss almost all
nematodes. 12S and 16S fall back to the phylum-wide pairs of Chan et al.
2020 (doi:10.1186/s13071-020-04242-8): `C345` for clades III-V and `C1` for
clade I. Their limits are lower because they contain ambiguity codes, which
match by chance more often.

| Locus | Fallback limits (`C345`, `C1`) | Typical length | Nematodes, first pair only | Nematodes, with fallbacks | Reversed genomes with any product |
|---|---|---|---|---|---|
| `12S` | 4, 4 | 470 nt | 18 of 212 | 201 of 212 | 1 of 2,111 |
| `16S` | 3, 4 | 225 nt | 20 of 212 | 208 of 212 | 0 of 2,111 |

All nematode products lie in the RefSeq-annotated gene, except one 12S that
starts 112 nt before it. `C1` also recovers other animals the first pairs
miss: 12S in 404 genomes (175 cnidarians, 54 molluscs, 52 flatworms) and 16S
in 61. Four of those 12S products lie outside the annotated gene (*Perna
perna*, *Liposcelis entomophila*, *Pallisentis celatus*, *Sinergasilus
polycolpus*); whether the product or the annotation is wrong is not known.
The table above gives the first pairs alone.

**Why there is no fallback for `psbA`.** The alternative is to cut between
the annotated `trnH-GUG` and `psbA` genes. On the 956 genomes the primers
missed at 5 mismatches, that finds a spacer in only 13. In the rest `psbA`
or `trnH-GUG` was not found, or they are not neighbours (mostly algae,
parasites and non-photosynthetic plants), so there is no such barcode to
recover. `trnL` covers the gap better: it gives one clear sequence for 212
of the 956, including *Solanum*, *Ficus* and wheat relatives.
