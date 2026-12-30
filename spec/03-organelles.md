## 3. Organelle considerations: mitochondrion vs plastid

Plants carry both a mitogenome and a plastome; animals carry only a
mitogenome. Per [§1a](01-pipeline-flow.md#1a-engineering-constraints),
each sample-sheet row targets exactly one organelle — `plant_pt`,
`plant_mt`, or `animal_mt` — so an operator wanting both plastid and
mitogenome from a single plant sample submits two rows sharing the same
reads. This keeps every stage of the pipeline monomorphic per run:
one reference index, one coverage limit, one genome-size hint, one
genetic-code table. The differences enumerated below therefore select
by `meta.assembly_target` (a scalar) rather than fanning out
per-organelle within a single sample.

### 3.1 What differs between assembly targets

| Aspect | `plant_pt` | `plant_mt` | `animal_mt` |
|---|---|---|---|
| Typical size | 120–160 kb | 200 kb – several Mb | 15–20 kb |
| Structure | quadripartite, large inverted repeat | multipartite, recombinant, multiple isoforms | simple circle, compact |
| Relative coverage | very high (>1000× possible) | medium | medium–high |
| Genetic code (ORF validation) | NCBI table 11 (bacterial/plastid) | NCBI table 1 (standard) | table 2 (vertebrate) / table 5 (invertebrate) — clade-dependent |
| Primary barcodes | rbcL, matK, trnH-psbA, trnL, ndhF, atpB | rarely used for barcoding | COX1, CYTB, 12S, 16S |
| Annotation strategy | broad miniprot CDS pass; **decided:** broad miniprot CDS pass + barrnap for tRNA/rRNA (known gaps recorded in the summary — [§8 item 3](07-open-questions.md#8-remaining-open-questions)) | broad miniprot CDS pass; tRNA/rRNA **TBD**, complicated by NUPTs ([§8 item 3](07-open-questions.md#8-remaining-open-questions)) — ships `ok_cds_only` | **decided (MVP arm):** broad miniprot CDS pass + MITOS2 for tRNA/rRNA |
| BLAST validation DB | RefSeq plastid | RefSeq plant mitochondrion | RefSeq metazoan mitochondrion |
| Gene copy number | multi-copy: genes in the inverted repeat appear twice | multi-copy: large repeats, trans-spliced `nad1` | **single-copy** (`params.annotate.animal_mt.single_copy`, §3.9) |
| Assembly pitfall | inverted repeat collapses or branches ambiguously — canonical quadripartite form not guaranteed (canonicalised post-assembly per §3.6) | metaFlye emits multiple alternative isoforms; no canonical form | should close cleanly as one circle; verify circularity; can close as a tandem duplicate, collapsed by C13 (§3.8) |

The lower bounds of "Typical size" feed `params.expected_target_size` (`min_bp` / `max_bp`, provisional) and the partial-recovery flag: a target shorter than `params.partial_recovery_min_fraction` (default 0.8) of its `min_bp` is a partial recovery (task 69_partial_recovery_flag.md). A target longer than `max_bp` gets a `target_long` size finding, which is not a partial recovery. `plant_mt` has no upper bound (`max_bp` null), so it is not tested.

### 3.2 Per-stage parameter selection

Every stage keys off `meta.assembly_target` (scalar per-sample); no
stage forks *within* a single sample. The tables in §3.1 and the
per-target coverage limits ([spec §2.1.1](02-stages.md#211-per-target-limits))
supply the concrete values.

| Stage | Target-driven parameter(s) |
|---|---|
| `RECRUIT` | Single reference index: `${assembly_target}.mmi` (one minimap2 pass). |
| `METAFLYE` | `--genome-size` hint per target (§3.4). Flye's built-in polish (`--iterations 1`) runs identically for all targets. |
| `BANDAGE_NG` | No per-target variation (renders whatever graph is emitted). |
| `BIN_TARGET` | Per-target binning thresholds and criteria per §3.7. Homology is measured against the declared `${assembly_target}.mmi` **and** the sibling organelle panel(s), because plant samples carry both organelles and RECRUIT's positive selection does not separate them (§3.7.1). `plant_pt` runs the quadripartite canonicalisation of §3.6; `animal_mt` records circularity per §3.7.4. |
| `BLAST_VALIDATE` | BLAST DB fixed per-target: `refseq_pt` for `plant_pt`, `refseq_mt_viridiplantae` for `plant_mt`, `refseq_mt_metazoa` for `animal_mt`. |
| `MINIPROT_CDS` | Comprehensive protein panel per target — the organelle's full protein-coding complement, not the barcode subset ([§4.3](04-reference-data.md#43-protein-panel-and-barcode-selector)). |
| `EXTRACT_BARCODES` | Locus panel subset per target (rbcL/matK for `plant_pt`; cox1/nad1 for `plant_mt`; COX1/CYTB for `animal_mt`), applied as a **selector over the CDS features already found**, plus non-coding loci extracted by primers: the `trnH-psbA` spacer and `trnL` intron on `plant_pt`, 12S and 16S on `animal_mt` ([§2.3](02-stages.md#23-primer-defined-barcodes)). Genetic-code table per target (11 / 1 / 2-or-5). Clade-trial only on `animal_mt` (§3.3). |
| `ANNOTATE` | Non-CDS annotator per target — MITOS2 for `animal_mt`, barrnap for `plant_pt` (its own `BARRNAP` process runs first and hands C8 a GFF and an exit code); none yet for `plant_mt`, which emits `ok_cds_only` pending [§8 item 3](07-open-questions.md#8-remaining-open-questions). CDS features come from `MINIPROT_CDS` for every target, so this row is the *only* per-target variation in the stage. |
| `ORGANELLE_MAP` | No per-target variation (renderer is generic over GFF3 + `annotation_summary.json` input). |
| `COLLATE` | One per-sample bundle per row — no cross-target aggregation inside a sample. |

### 3.3 Specific issues and decisions

- **One sample row → one organelle bundle.** Animal samples submit a
  single `animal_mt` row and get one bundle. Plant samples requiring
  both organelles submit two rows (`plant_pt` + `plant_mt`) with the
  same reads; each produces its own independent bundle under a distinct
  `sample_id`. Brief.md §3.5 wording ("dominant kingdom-matched organelle
  assembly") is now per-target: the dominant contig **for the declared
  `assembly_target`** is emitted; secondaries are recorded as
  diagnostics.

- **Plastid inverted repeat.** metaFlye may collapse the IR or emit alternative
  paths; canonical quadripartite form (LSC–IRb–SSC–IRa) is not guaranteed. For
  barcode extraction this does not matter — miniprot finds genes regardless of
  IR resolution. For ORGANELLE_MAP visualisation it does; a concrete
  canonicalisation algorithm is specified in §3.6.

- **Plant mitogenome multi-isoform.** Plant mt recombines into multiple
  alternative arrangements; metaFlye emits multiple contigs with shared
  regions. Acceptable for barcoding — gene-bearing contigs are what matter.
  Diagnostics should flag when multiple alternative mt contigs are present.

- **Plastid carry-over into `plant_mt` assemblies.** A `plant_mt` run
  recruits against `plant_mt.mmi`, but plant plastid DNA is present at
  far higher copy number than mt DNA in the same extract and shares
  enough homology (plus genuine NUPT insertions in the mitogenome) to
  be recruited anyway. Observed on `INT-PLANT-01-mt` (§3.7): the two
  **highest-coverage** contigs in the assembly were plastid, aligning
  across 100 % of their length to `plant_pt.mmi` and < 7 % to
  `plant_mt.mmi`. Any binning rule that ranks on coverage alone will
  therefore pick the plastid as the mitogenome. Discrimination against
  the sibling organelle panel is mandatory on plant targets — see
  §3.7.1. The converse (mt carry-over into a `plant_pt` run) is far
  weaker, because the abundance gradient runs the other way.

- **`animal_mt` genetic code is clade-dependent.** Vertebrate (table 2),
  invertebrate (table 5), echinoderm (table 9), etc. The submitter declares
  the assembly target but not the phylum. Options: (a) default to
  invertebrate (table 5) — covers most biosecurity intercepts; (b) require
  phylum at intake; (c) try table 2 and table 5 in EXTRACT, pick the one
  with valid ORF. **Recommend (c)** — automatic, unambiguous when an ORF
  is recoverable, and avoids burdening the submitter.

  **(c) is applied twice, independently, at two different stages**
  (task 38 §2): `MINIPROT_CDS` (C9) trials both tables against the whole
  protein panel and picks the one with the higher summed per-gene
  alignment score, because a static table would truncate genuine ORFs
  under the wrong table for half of all `animal_mt` submissions — the
  defect task 38 fixes. `EXTRACT_BARCODES` (C5) separately trials both
  tables per barcode locus and keeps the one with a valid ORF, as
  already documented above. The two trials can disagree (locus-level
  vs. panel-level evidence); `ANNOTATE`'s `genetic_code_agreement` field
  compares C9's choice against the non-CDS annotator's *configured*
  table, not against C5's.

- **rDNA out of scope** ([brief.md §2](brief.md)). Nuclear rDNA (ITS, 18S,
  28S) recovery is dropped from this workflow. Extraction is limited to
  organelle-encoded loci.

- **`animal_mt` circularisation check.** Animal mt should close as a single
  ~16 kb circle. Circularity is recorded by `BIN_TARGET` and is
  diagnostically valuable. **Flye's `circ.` column is the primary
  source, not end-overlap self-alignment** — see §3.7.4 for why the
  end-overlap check alone is a structural false negative on
  Flye-circularised contigs.

### 3.4 Flye `--genome-size` hint (per target)

Flye accepts a `--genome-size` hint (e.g. `--genome-size 135k`) that improves
assembly on small, high-coverage targets like organelles.
[CLAW](../CLAW/config.yml) hard-codes 135 kb for chloroplasts; we set the
hint per-target directly from `meta.assembly_target`, since each run
assembles one organelle.

| Assembly target | METAFLYE `--genome-size` | Rationale |
|---|---|---|
| `plant_pt` | `150k` | Land-plant plastids sit tightly around 120–160 kb. |
| `plant_mt` | `2m` | Plant mt can reach 200 kb–several Mb; upper bound keeps Flye's coverage estimator honest. |
| `animal_mt` | `20k` | Animal mt is ~15–20 kb; tight hint helps recover the small circle. |

The hint is advisory to Flye's coverage estimator, not a length filter —
over- or under-hinting degrades but does not silently truncate.
Re-evaluate the `plant_mt` hint in P2 if mt assembly fragments.


### 3.6 Plastid quadripartite canonicalisation

Plastid genomes have a canonical quadripartite structure: **LSC** (large
single-copy, ~80–90 kb) – **IRa** (inverted repeat A, ~20–30 kb) – **SSC**
(small single-copy, ~15–20 kb) – **IRb** (reverse-complement of IRa). Because
the IR is present twice in the plastome, a Flye assembly graph typically
emits **three edges**: LSC, SSC, and a single IR contig (whose read coverage
is roughly double the SC edges).

The two SSC orientations are biologically real — plastids exist as a mixture
of both isoforms — so a "correct" plastid assembly has two valid linear
representations (`path1` and `path2`). Our `BIN_TARGET` `plant_pt` branch
implements the algorithm described below as original in-house code;
see [spec/plastid-canonicalisation.md](plastid-canonicalisation.md) for
the full implementation specification.

**Algorithm:**

1. Parse Flye's `assembly_graph.gfa`; extract per-edge sequence (from `S` lines) and per-edge depth (from the `S` line depth tag).
2. Count edges. Classify:
   - **3 edges** → canonical quadripartite. Proceed to canonicalise.
   - **1 edge** → fully-resolved circle. Passthrough as the assembly; flag "no IR resolution needed" in the report.
   - **anything else** → non-canonical. Emit as-is with a diagnostic flag; do not attempt automated canonicalisation. Human review via BANDAGE_NG output.
3. For the 3-edge case:
   - Longest edge by sequence length → **LSC**.
   - Deepest edge by read depth (top of `sort -k2 -n -r`) → **IR** (2× coverage betrays it).
   - Remaining edge → **SSC**.
   - The graph's links (`L` lines) set the IR orientation. One end of the IR joins the LSC and the other the SSC, and Flye may store the edge either way round. Whether all four junctions of the written circle have a matching link is recorded as `junctions`: `link_consistent`, `link_inconsistent` (report warning) or `not_checked` (no links between the edges).
4. Emit two canonical isoforms:
   - `path1.fasta`: `LSC + IR + SSC + reverse_complement(IR)`
   - `path2.fasta`: `LSC + IR + reverse_complement(SSC) + reverse_complement(IR)`
5. On the canonical 3-edge branch, `BIN_TARGET` sets its primary `target.fasta` to `path1` and emits both isoforms as `plastid_isoforms/{path1,path2}.fasta`. **Precondition:** the substitution is conditional on C3 having selected at least one `plant_pt` contig (§3.7). Substituting unconditionally lets a sample whose assembly contains no recognisable plastid still emit a confident ~150 kb `target.fasta` — a silent false positive that defeats [principle 7](../CONSTITUTION.md) negative clarity. Where C3 selected nothing, C4 emits its isoforms as diagnostics only, `target.fasta` stays empty, and the disagreement is recorded in `bin_metadata.json` (`plastid_canonicalisation.substitution_applied: false`, `substitution_withheld_reason: "no_c3_selection"`) and surfaced in the report. The emitted sequence's provenance is recorded in the top-level `target_source` field — `c3_selected_contigs` normally, `c4_plastid_path1` when the substitution applied — so an auditor reading `contigs_selected` can tell whether `target.fasta` is that contig or a reconstructed path. Downstream stages (BLAST_VALIDATE, MINIPROT_CDS, EXTRACT_BARCODES, ANNOTATE) consume `target.fasta` unchanged — they are unaware of the plastid quadripartite structure and no plant_pt-specific branch exists inside them. `ORGANELLE_MAP` is the sole exception: when `plastid_isoforms/` is present it renders both isoforms. `bin_metadata.json` records the chosen LSC/IR/SSC edges, their individual lengths (`lsc_len`/`ir_len`/`ssc_len`), the canonicalisation branch, and both total path lengths as the alternative-isoform provenance — task 44_organelle_map.md uses the per-segment lengths to reflect each annotated feature inside the SSC segment (the only segment whose orientation differs between path1 and path2) onto path2's coordinate frame, flipping its strand; a locus with any exon spanning the LSC/SSC or SSC/IR boundary has no valid position in path2's frame and is dropped from that panel only. `ORGANELLE_MAP` also draws the LSC/IRb/SSC/IRa segment ring from the same recorded lengths, on both panels, but only when `lsc + 2·ir + ssc` equals the drawn genome length; otherwise it draws neither the ring nor the path2 panel.

6. Turn the result to the conventional frame (below). This runs in `ROTATE_TARGET` (stage 9a, C13), not in C4.

**Junction check.** C4 used to ignore links and write the IR as Flye
stored it. On `INT-PLANT-01-pt` that put both IR copies in backwards. No
read spanned any of the four junctions as written, while 128–135 of 3,000
reads spanned each one with the IR reversed. Canonical `plant_pt`
assemblies made before this check may have the same fault. Their
single-copy regions are correct; the IR direction and the sequence
across the four region boundaries are not reliable.

**Conventional frame.** Published plastomes are written LSC → IRb → SSC →
IRa, from the LSC end next to `psbA`. C4 gives that region order, but
which way round the LSC and SSC read is whatever Flye stored. C13 fixes
both from anchor genes that miniprot found (`params.rotation_anchors.plant_pt`),
never from position:

| Decision | Anchors, in priority order (conventional strand) | If the anchor is on the other strand |
|---|---|---|
| LSC | `psbA` (−), `matK` (−), `rps3` (−) | reverse-complement the whole circle and cut it at the LSC start again: `rc(LSC) + IR + rc(SSC) + rc(IR)` (`reversed`) |
| SSC, after the LSC | `ndhF` (−), `ccsA` (+), `psaC` (−) | reverse-complement the SSC only (`swapped`) |

A hit counts only if its midpoint is inside the region being decided.
Segment order and lengths do not change, so the lengths in
`bin_metadata.json` stay valid, and `path2` is rebuilt from the new `path1`.
Both SSC orientations are real. Making the conventional one primary is a
presentation choice, and the other still ships as the alternative isoform.

The strands were measured on the 82 plastomes in the `plant_pt` recruitment
panel that are written LSC–IRb–SSC–IRa. Among hits inside the LSC, `psbA`
is on − in 70 of 75, `matK` in 68 of 73 and `rps3` in 67 of 73. Among hits
inside the SSC, `ndhF` is on − in 45 of 59, `ccsA` on + in 60 of 74 and
`psaC` on − in 59 of 72: RefSeq holds both SSC orientations, so this is a
majority, not a rule. `ccsA` and `psaC` agree with `ndhF` in 49 of 54 and
47 of 52 genomes, so a fallback normally gives the same answer. They also
cover lineages that have lost their `ndh` genes. `rpl2` is not used because
it usually lies in the IR, and `rps19` often does.

If a region has no anchor hit, it is left as C4 wrote it and recorded as
`no_anchor`. That is a report warning for the LSC only. Non-canonical and
1-edge graphs pass through unchanged (`not_canonical`, `single_edge`), as
does an empty target (`no_target`). `rotation.json` holds the result under
`plant_pt_frame`.

**Edge-count QC signal** is reported explicitly in the per-sample
`report.html` under the "Assembly quality assessment" section (§6a.2):
"3 edges → canonical", "1 edge → resolved circle", or "N edges → manual
review recommended". This gives the operator an immediate structural sanity
check without needing to open BandageNG.

**Withheld-substitution QC signal** sits alongside it in the same
section: when the graph is canonical but `substitution_applied` is
`false`, the report states *"plastid graph is canonical (3 edges) but no
contig passed target binning — assembly structure looks plastid-like,
taxonomic evidence does not support it. Manual review recommended."*
The normal case reports the converse as provenance: that `target.fasta`
is C4's `path1`, not the raw C3-selected contig.

Implementation: a clean-room stage-internal script
(`bin/plastid_canonicalise.py`) written from the algorithm description
above. Upstream is unmaintained and unlicensed, so re-implementing rather
than vendoring is the only viable option. The full algorithm
specification (input/output schema, decision tables, test matrix,
implementation-choice boundaries) lives in
[spec/plastid-canonicalisation.md](plastid-canonicalisation.md) — produced
by task 19 and consumed by task 20 as the sole permitted algorithm
reference during implementation.


### 3.7 Target binning criteria (per assembly target)

`BIN_TARGET` (C3) decides which assembled contigs constitute the declared
organelle. The original criterion ([task 18](../tasks/completed/18_bin_target.md))
was a flat, target-agnostic intersection:

> coverage spike (≥ 2× median contig coverage) **∩** reference identity
> (≥ 80 % **and** aligned fraction ≥ 0.30) **∩** ORF integrity (longest
> stop-free stretch ≥ 100 aa)

The first real `-profile integration` run to reach the assertion stage
(2026-07-31, all three fixtures) falsified three of its four assumptions.
Measured per-contig signals, with aligned fraction computed both as
implemented (single best alignment block) and as merged query intervals
across all blocks:

| Sample | Contig | bp | cov | best-block frac | **merged frac** | longest ORF (aa) | Truth |
|---|---|---|---|---|---|---|---|
| `INT-ANIMAL-01` | contig_8 | 16 952 | 71× | 0.477 | **0.878** | 201 | target (circular) |
| `INT-ANIMAL-01` | contig_9 | 16 942 | 31× | 0.733 | **0.985** | 337 | second mt copy |
| `INT-ANIMAL-01` | 13 others | 8.6–41 kb | 3–8× | ≤ 0.071 | **≤ 0.069** | 125–433 | off-target |
| `INT-PLANT-01-pt` | contig_2 | 136 976 | 148× | — | **0.998** | 606 | target |
| `INT-PLANT-01-pt` | contig_3 | 18 296 | 144× | — | **0.998** | 263 | target (SSC/IR) |
| `INT-PLANT-01-mt` | contig_1 | 69 287 | 168× | 0.016 | **0.064** | 570 | **plastid** (1.000 vs `plant_pt.mmi`) |
| `INT-PLANT-01-mt` | contig_6 | 86 004 | 137× | 0.007 | **0.012** | 773 | **plastid** (1.000 vs `plant_pt.mmi`) |
| `INT-PLANT-01-mt` | contig_3 | 30 195 | 7× | 0.128 | **0.353** | 254 | mt |
| `INT-PLANT-01-mt` | contig_5 | 84 652 | 5× | 0.082 | **0.165** | 369 | mt |

Net outcome under the original criterion: `animal_mt` selected correctly,
`plant_pt` and `plant_mt` selected **nothing at all**. The four findings
below are the spec response.

#### 3.7.1 Homology is measured against sibling panels too

`INT-PLANT-01-mt`'s two highest-coverage contigs are chloroplast (§3.3).
Recruitment cannot prevent this — it is positive selection against one
panel ([principle 5](../CONSTITUTION.md)), and plastid DNA is both far
more abundant and partly homologous (NUPTs). Separation is therefore
`BIN_TARGET`'s job, exactly as principle 5 intends.

**Change:** C3 loads the declared `${assembly_target}.mmi` *and* the
sibling organelle panel(s) from the same reference bundle, and a contig
is a candidate only where its merged aligned fraction against the
declared panel exceeds that against every sibling panel. Sibling sets:
`plant_mt` → `plant_pt`; `plant_pt` → `plant_mt`; `animal_mt` → none
required (no sibling organelle in the sample) but the check is run
uniformly for auditability.

This supersedes the previous §3.2 statement that C3 does "no cp/mt
discrimination inside the sample". That assumption held only while the
declared target was assumed to be the only organelle recruited; the
evidence above shows it is not.

#### 3.7.2 Aligned fraction is merged across all alignment blocks

The implemented metric took a single alignment block —
`best.blen / len(contig)`, where `best` is the block with the most
matching bases. minimap2 returns many local blocks per contig, so this
understates contig coverage by 2–10× on divergent input (0.477 → 0.878
on the animal target; 0.128 → 0.353 on the plant mt target). This is a
defect in the metric, not a threshold: it does not measure what its name
says.

**Change:** aligned fraction is the union of query intervals over all
alignment blocks against a panel, divided by contig length. Identity is
reported as `sum(matching bases) / sum(block lengths)` over that same
merged set rather than one block's identity.

On the corrected metric the signal is cleanly bimodal where it should be
— `animal_mt` separates 0.878/0.985 (target) from ≤ 0.069 (off-target),
and both `plant_pt` contigs sit at 0.998. **`plant_pt` needs no threshold
relaxation whatsoever**; it failed solely on this defect plus §3.7.3.

#### 3.7.3 Coverage is a ranking signal, not a gate

The coverage-spike gate assumed a nuclear background to spike above.
METAFLYE consumes RECRUIT output, so that background has already been
removed — the median contig coverage in an organelle assembly *is*
target coverage. The gate is consequently self-defeating: it passes only
when recruitment leaves enough junk behind to depress the median
(`animal_mt`, 13 low-coverage survivors → median 4×) and fails when
recruitment works well (`plant_pt`, 2 clean contigs → median 146×,
requiring an impossible 292×).

Worse, on `plant_mt` it is **inverted**: the only contig clearing
`2× median` was contig_1 — a plastid. A relaxation of the identity
threshold alone, with the coverage gate retained, would have emitted
155 kb of chloroplast as the plant mitogenome.

**Change:** coverage ceases to be an admission gate. It remains the
**dominance** signal used to rank admitted candidates (`animal_mt` and
`plant_pt` emit the single highest-coverage candidate) and is retained
in `secondaries.tsv` and the report as a diagnostic.

**Retained risk — NUMTs/NUPTs.** The coverage gate was the incidental
defence against binning a nuclear insertion of organellar DNA, which is
homologous but at nuclear copy number. Under the revised criteria that
defence comes from §3.7.1 plus dominance ranking, not from an absolute
coverage floor. This is a deliberate trade: a per-target absolute floor
cannot be set without excluding genuine low-coverage plant mt
sub-genomic contigs (5–7× in the fixture above, against a 137–168×
plastid in the same assembly). NUMT risk is therefore accepted and
**flagged** rather than filtered: a candidate whose coverage falls below
`low_coverage_fraction` (0.05) of the top-ranked candidate's is still
emitted, but carries `low_coverage_candidate: true` in
`secondaries.tsv` and `bin_metadata.json` for the report to surface
([principle 7](../CONSTITUTION.md) — the operator sees the uncertainty
rather than the pipeline silently guessing). See
[task 23](../tasks/completed/23_bin_target_recalibration.md) §5.2 for the
flag, and [task 26](../tasks/26_binning_marker_genes.md) for the
marker-gene criterion that would separate NUMTs properly if the flag
proves insufficient.

#### 3.7.4 Circularity comes from Flye, not from end-overlap

Flye **trims the terminal overlap** when it circularises a contig, so a
Flye-circularised contig has no residual end redundancy left to detect.
Self-aligning the first and last *N* bp of `INT-ANIMAL-01`'s target
returns no hit at N = 300, 1 000, or 5 000 — while `assembly_info.txt`
records `circ. = Y` for that contig. The end-overlap check is a false
negative by construction on exactly the contigs it exists to confirm; it
can only ever fire on a contig Flye *failed* to circularise.

**Change:** the `circ.` column of `assembly_info.txt` is the primary
signal. The end-overlap self-alignment is retained as a fallback for
contigs Flye marks `N`. `bin_metadata.json` records which method fired
(`flye_circ` | `end_overlap` | `none`), because Flye's own circularity
call can be over-confident on repeat-collapsed contigs and the auditor
needs to see which evidence was used ([rule 16](../CONSTITUTION.md)).

#### 3.7.5 ORF integrity as implemented is vacuous

The longest stop-free stretch exceeds the 100 aa floor for **every
contig in every fixture** (125–773 aa), including an 8.6 kb contig with
zero reference homology. At these contig lengths a 100 aa stop-free
stretch arises by chance in any sequence; the criterion contributes no
discrimination, and in the `plant_mt` fixture it is anti-correlated with
truth (the longest ORF, 773 aa, sits on a plastid contig).

**Change:** the longest-ORF measure is demoted to a recorded diagnostic
and drops out of the selection intersection. It is *not* replaced by a
raised threshold — the measure is the wrong one, not badly calibrated.
The principled replacement is **panel marker-gene presence** (does the
contig carry target-appropriate organellar protein-coding genes?), which
would also give `plant_mt` a positive discriminator. That change needs a
gene set broader than the `plant_mt` barcode panel of §4.3, and
therefore a reference-bundle addition; it is specified as a conditional
change in [task 26](../tasks/26_binning_marker_genes.md), gated on
whether the §3.7.1 sibling test proves sufficient on its own, rather
than adopted here.

#### 3.7.6 Revised per-target criteria

A contig is a **target candidate** where all of:

1. merged aligned fraction against the declared panel ≥ `min_aligned_frac`;
2. merged identity against the declared panel ≥ `min_identity`;
3. merged aligned fraction against the declared panel > that against
   every sibling panel (§3.7.1).

| `assembly_target` | `min_identity` | `min_aligned_frac` | Sibling panel | Emit | Rationale |
|---|---|---|---|---|---|
| `animal_mt` | 70 % | 0.30 | — | single highest-coverage candidate | Aligned fraction is the primary separator: 0.878/0.985 vs ≤ 0.069 on `INT-ANIMAL-01`. Real client insects sit at only 80.6–82.3 % identity to the panel, and a divergent clade (Cicadellidae) at 75–77 % — its best RefSeq mitochondrion hit is 79.4 %. An 80 % floor rejects exactly the under-referenced taxa that matter most for biosecurity. |
| `plant_pt`  | 75 % | 0.30 | `plant_mt` | single highest-coverage candidate | Both true contigs at 0.998; the 75 % floor accommodates the SSC/IR contig at 79.1 %. C4 substitution then applies per §3.6. |
| `plant_mt`  | 70 % | 0.15 | `plant_pt` | all candidates, up to 20 contigs | Plant mt is ~90 % fast-evolving non-coding sequence, so whole-genome homology to a non-conspecific reference is genuinely low (0.165–0.353 for true mt). The sibling-panel test in §3.7.1, not the floor, is what excludes the plastid. |

These are **prototype defaults calibrated on three fixtures**, not
validated thresholds. They remain subject to
[§9 item 10](07-open-questions.md#9-fine-tuning-post-prototype-benchmarking)
benchmarking (the `animal_mt` identity floor was revised from 80 % to
70 % on real client data, task 58_animal_mt_bin_identity_floor.md), and per [rule 18](../CONSTITUTION.md) they live in
versioned config rather than as constants in `bin/bin_target.py` — as
`params.bin_target_thresholds` in `nextflow.config`, keyed by
`assembly_target`, passed to C3 as CLI arguments and echoed back into
`bin_metadata.json` as `thresholds_applied`. Each entry also carries
`emit` (`single` | `all`), `max_contigs`, and the
`low_coverage_fraction` of §3.7.3.

Measured on the 2026-08-02 `-profile integration` run under these
values (task 23), no threshold required adjustment: `INT-ANIMAL-01`
selects contig_8 (circular via `flye_circ`), `INT-PLANT-01-pt` selects
contig_2 on C3's own evidence, and `INT-PLANT-01-mt` selects contig_3 +
contig_5 (114 847 bp) while classifying contig_1 and contig_6 as
`sibling_organelle` at 1.000 against `plant_pt.mmi`.

**`plant_mt` residual uncertainty.** Under these criteria the
`INT-PLANT-01-mt` fixture yields contig_3 + contig_5 ≈ 115 kb, below the
200 kb – several Mb range quoted in §3.1. Either the mitogenome is
genuinely incompletely assembled at 5–7× coverage, or contigs are being
missed. The former `expected/plant_mt/bin_bounds.json` bound of
200 000–700 000 bp was **not** evidence against the criteria — it was
derived from the whole-assembly total, which is now known to be 57 %
plastid, and treating it as a target to hit would mean binning
chloroplast as mitochondrion. Task 23 corrected it to a deliberately
wide 90 000–400 000 bp. It should not be tightened until
[task 25](../tasks/completed/25_coverage_gate_carryover.md) establishes whether
the recruited read pool, not C3, is what limits the assembly.

### 3.8 Animal mitogenome rotation

Flye writes a circular mitogenome as a linear record cut at an arbitrary
origin, and the cut can differ between runs on the same reads (Flye is
multithreaded and not bit-reproducible; the pre-assembly `seqtk` subsample
is already seeded). Two problems follow. A gene can be cut in two, so every
later tool that treats the record as linear sees two partial genes or misses
the gene. And coordinates are not comparable between runs or samples.

The nightly integration run of 2026-10-20 showed the first problem. The
`INT-ANIMAL-01` target contig came out 16,957 bp in a passing run and 16,960
bp in a failing one. The origin moved by about 5 kb and landed inside ND6:
miniprot called the piece at the contig start (3–389), MITOS2 the piece at
the contig end (16862–16924), and C8 recorded a coordinate conflict. The
biology was identical; only the frame differed.

**Convention.** `ROTATE_ANCHORS` → `ROTATE_TARGET` (stage 9a, C13) puts each
circular `animal_mt` target contig on the COX1 forward-strand frame, which
is where most invertebrate GenBank mitogenomes start: the contig is
reverse-complemented if COX1 is on the minus strand and rotated so the COX1
CDS starts at position 1. The start is the first aligned base extended
upstream by 3 × (`query_start` − 1) bp, because miniprot often starts a few
residues into the protein.

**Fallback.** If COX1 has no hit, the next anchor in `params.rotation_anchors`
(COX2, COX3, CYTB) is used. Rotating to the start of a gene that was actually
found guarantees position 1 is a gene boundary. An offset from a presumed
gene order was rejected: gene order is rearranged in groups that matter for
biosecurity, and an approximate origin can split a gene and hide it behind a
confident-looking frame. The report states which anchor was used.

**Passthrough statuses** (recorded per contig in `rotation.json` and in
`metadata.json` under `rotation`): `not_configured` (`plant_mt`),
`no_target` (empty target FASTA), `not_circular` (linear contig; its ends are
real breaks), `no_anchor` (circular, but no anchor gene found; the report
warns that coordinates follow Flye's arbitrary origin). `plant_pt` uses
the same two processes in a different mode: C4 already knows the region
boundaries, so there is nothing to rotate, only two orientations to choose
([§3.6](#36-plastid-quadripartite-canonicalisation)). The mode follows from
the shape of the `params.rotation_anchors` entry, not the target name.
`plant_mt` assemblies are rarely one circle and have no conserved order.

**Why before annotation.** Shifting `cds.gff` coordinates afterwards cannot
repair a gene the origin already split, because miniprot only aligned the
part it could see. Rotation therefore runs before `BLAST_VALIDATE` and
`MINIPROT_CDS`, and the deliverable `organelle_assembly.fasta` is the
rotated sequence. Rotation stabilises coordinates, not assembly length.

**Tandem duplicates.** metaFlye sometimes closes a circular contig that holds
the mitogenome twice in a row. The contig is flagged circular, aligns to the
panel and carries every gene, so `BIN_TARGET` selects it, but it is about
twice the real length, and the deliverable FASTA, gene order, map and
barcodes are wrong. Task 68 (2026-10-20) saw it on `INT-ANIMAL-01`: one
33,905 bp circular contig (the real genome is about 17 kb), with COX2 twice
in `barcodes.fasta`. Flye has no seed or setting on this path to prevent it
(the subsample seed is already pinned), so a doubled contig can turn up on
any sample, and the fix belongs after assembly.

C13 therefore tests each circular `animal_mt` contig for a whole-sequence
period, using a circular k-mer index (`params.tandem_collapse`; defaults
provisional). The period `P` is the most common circular distance between
adjacent copies of a repeated k-mer, and support is the fraction of positions
whose k-mer recurs at `P` ± tolerance.

| Condition | `tandem.status` | Sequence |
|---|---|---|
| not configured, not circular, or empty | `not_tested` | unchanged |
| support < `min_support`, `P` < `min_period_bp`, or no repeated k-mers | `single` | unchanged |
| support ≥ `min_support`, `P` ≥ `min_period_bp`, ≥ 2 copies, and `abs(L − copies × P) ≤ copies × tolerance_bp` | `collapsed` | one copy |
| repetitive but the period does not tile the circle | `unresolved` | unchanged, report warning |

The cut is made after rotation, so the kept copy is the first one in the
rotated frame and starts at the anchor gene. It falls at the next occurrence
of the contig's leading k-mer near `P`, else at `P` itself. Which copy is kept
is a convention, not a quality judgement. Both are consensus from the same
reads. Detection is `animal_mt` only: `plant_pt` is rebuilt from the graph by
C4, and `plant_mt` has genuine large repeats that must not be collapsed. The
collapse is recorded in `rotation.json` (`tandem`) and shown on the Assembly
tab. `unresolved` is a warning, since the sequence still may count genes
twice. Detection never fails a sample.

### 3.9 Single-copy genes on animal mitogenomes

An animal mitochondrial genome carries one copy of each of its 13
protein-coding genes. The broad `animal_mt` protein panel spans all of
Metazoa, so miniprot also finds weak, distant alignments of a gene away
from the real one. On `INT-ANIMAL-01` (task 78) `ATP8`, `ND2`, `ND4L`
and `ND6` each had a second locus at identity 0.24–0.33 that overlapped
nothing of its own gene, so locus clustering kept it.

An identity cutoff cannot separate these safely: real `animal_mt` hits
score only 0.4–0.8 against a phylogenetically broad panel, so any cutoff
would sit close to real genes and be tuned on one fixture. Biology gives
the rule instead: **on a single-copy genome, a gene has one locus.**
`params.annotate.<target>.single_copy` (true for `animal_mt`, false for
`plant_pt` and `plant_mt`) is passed to `ANNOTATE` (C8) and
`EXTRACT_BARCODES` (C5). Both keep each gene's best locus as the
primary, by the same `annotation_gff.split_single_copy`, so a barcode is
always cut from the annotated feature. Every other locus is a
**secondary**: not annotated, never a barcode, never counted toward
completeness, and recorded in `annotation_summary.json`'s
`secondary_loci` with its coordinates, identity and the primary it lost
to ([principle 7](../CONSTITUTION.md), rule 18).

A secondary is sometimes real: a gene split across two contigs, or a
taxon with a genuine duplication. That is the known cost, and why
secondaries are kept rather than deleted. The organelle map draws them in
a hidden, distinctly styled group, and the report's "Show duplicates"
switch reveals them ([§6a](06a-reports.md)).

Plant targets are not single-copy. Plastid inverted-repeat genes
(`rpl2`, `ndhB`, `rps7`, …), plant-mt repeats and trans-spliced `nad1`
give real multi-copy genes, so the rule would delete genuine copies. A
per-gene single-copy list for plastids is possible with the same
machinery but is out of scope here.
