# Development Plan: Organelle Genome Assembly + Barcode Recovery

**Status:** Draft v0.2 · **Companion:** [brief.md](brief.md) · **Format:** Nextflow DSL2

This document expands [brief.md](brief.md) §6 into a concrete stage-by-stage
pipeline plan and lays out the development phases. Where this plan and the
brief disagree, this plan reflects the more recent decisions and the brief
should be reconciled (see §6).

---

## 0. Input: sample sheet

Pipeline is invoked with **two required parameters**:

- `--samplesheet <path>` — path to `samples.csv` (see schema below).
- `--data_dir <path>` (Nextflow command-line flag) — optional root directory that relative `reads` paths in the sheet are resolved against. Required when the sheet holds relative paths; unused (and warned about) when every entry is an `az://` URI.

One row per sample; multiple samples per invocation are supported and run in
parallel. All downstream stages fan out per-sample; outputs are keyed by
`sample_id`.

**Schema:**

| Column | Required | Description |
|---|---|---|
| `sample_id` | yes | Unique per row. Used as the directory name for per-sample outputs. Must match `[A-Za-z0-9_.-]+` — no whitespace, no path separators. `logs` and `errors` are reserved in any letter case, because those folders hold run-level logs beside the sample folders. |
| `assembly_target` | yes | One of `animal_mt`, `plant_pt`, `plant_mt`. Declares which organelle this row assembles ([spec §1a](01-pipeline-flow.md#1a-engineering-constraints) — one row → one organelle). Rows with any other value (including empty) are rejected at parse time. A plant sample where the operator wants both organelles assembled adds two rows (one per target) sharing the same reads. |
| `reads` | yes | One or more ONT FASTQ locations, **pipe-delimited**. Each is either a **relative path** resolved against `--data_dir` (e.g. sheet says `run17/A.fastq.gz\|run17/A_pass2.fastq.gz`, `--data_dir /data`, → `/data/run17/A.fastq.gz` etc.) or an **`az://` blob URI** (no `--data_dir`). A sheet is all-relative or all-URI, never mixed. Local absolute paths (`/…`, `~`) and any other URI scheme are rejected. Multiple files are concatenated for that sample before `NANOPLOT_RAW`. `.fastq`, `.fastq.gz`, `.fq`, `.fq.gz` all accepted. |
| `sample_info` | no | Free-text sample information. Carried through to per-sample `metadata.json` and rendered in `report.html`. Ignored by pipeline logic. |
| `sample_type` | no | Sample type descriptor (submitter-defined vocabulary). Carried through to `metadata.json` and `report.html`. Ignored by pipeline logic. |
| `sample_receipt_date` | no | Date the sample was received. Accepted format: ISO 8601 `YYYY-MM-DD`. Parse-warned (not failed) on other formats; the raw string is passed through. |
| `storage_location` | no | Physical storage location of the sample (submitter-defined). Carried through to `metadata.json` and `report.html`. Ignored by pipeline logic. |

**Example:**

Invocation: `nextflow run main.nf --samplesheet samples.csv --data_dir /data/run17`

```csv
sample_id,assembly_target,reads,sample_info,sample_type,sample_receipt_date,storage_location
INT-2026-0007-pt,plant_pt,INT-2026-0007.fastq.gz,dried leaf fragment,leaf,2026-07-14,Freezer B / shelf 3 / box 12
INT-2026-0007-mt,plant_mt,INT-2026-0007.fastq.gz,dried leaf fragment,leaf,2026-07-14,Freezer B / shelf 3 / box 12
INT-2026-0008,animal_mt,INT-2026-0008_a.fastq.gz|INT-2026-0008_b.fastq.gz,merged two flowcells,,whole specimen,2026-07-18,
```

Resolved: `/data/run17/INT-2026-0007.fastq.gz`,
`/data/run17/INT-2026-0008_a.fastq.gz`, `/data/run17/INT-2026-0008_b.fastq.gz`.
The two `INT-2026-0007-*` rows share the same source FASTQ and produce
independent per-sample bundles under `outdir/INT-2026-0007-pt/` and
`outdir/INT-2026-0007-mt/` — see [§1a](01-pipeline-flow.md#1a-engineering-constraints).

**Validation (stage 0):**

- Header row: required columns (`sample_id`, `assembly_target`, `reads`) must be present; optional columns (`sample_info`, `sample_type`, `sample_receipt_date`, `storage_location`) are recognised if present but not required. Order-flexible; case-sensitive. Unknown columns fail parse (guards against typos silently dropping fields).
- `sample_id` uniqueness enforced across the sheet; duplicates fail parse. The reserved names `logs` and `errors` fail too.
- `reads` entries must be relative paths or `az://<container>/<path>` URIs. Local absolute paths (leading `/` or `~`) fail the row with an error naming URIs as the alternative. The URI scheme allow-list is `az://` only (a constant in C1); other schemes fail at parse. A malformed `az://` (no container or no blob path) fails.
- A sheet mixing relative and URI entries fails with one error naming both kinds. Relative entries without `--data_dir` fail, listing the rows. A URI-only sheet with `--data_dir` set warns that the flag is unused.
- `main.nf` resolves every entry to a `Path` on the launcher and existence-checks all of them before any sample starts. Missing files fail the whole run with one error listing every entry — no partial execution. `az://` checks need Azure credentials on the launcher.
- `assembly_target` is normalised to lowercase and matched against the enum `{animal_mt, plant_pt, plant_mt}`. Anything else → parse error naming the offending row.
- `sample_receipt_date`, if present, is parsed as ISO 8601 (`YYYY-MM-DD`); malformed values emit a warning and pass through as the raw string.
- Optional columns are individually optional (empty cell is fine); an omitted column in the header simply means every sample has an implicit empty value for it.
- `--data_dir`, when set, must exist; failure to resolve is a fatal pre-flight error.

**Fan-out:** Nextflow `splitCsv(header: true)` on the samplesheet produces
one `tuple(meta, reads)` per row; `meta` carries `sample_id`,
`assembly_target`, and any submitter-supplied optional fields
(`sample_info`, `sample_type`, `sample_receipt_date`, `storage_location`).
Downstream stages derive `kingdom` (`plant` if `assembly_target` starts
with `plant_`, else `animal`) and `organelle` (`pt` or `mt`) from
`assembly_target` when they need those axes. All stages take `meta` as a
first-class channel key so per-sample context is threaded through to
`COLLATE`, where it is written into `metadata.json` and surfaced in
`report.html`.

**Per-sample output layout:**

```
outdir/
├── INT-2026-0007/
│   ├── organelle_assembly.fasta
│   ├── organelle_annotation.gff
│   ├── barcodes.fasta
│   ├── metadata.json
│   ├── report.html
│   └── diagnostics/      # validation.tsv, secondaries.tsv, bin_metadata.json,
│                         # annotation_summary.json, assembly graph SVG,
│                         # organelle map SVG, depth.json (read depth
│                         # along the target),
│                         # plastid_isoforms/ — present whenever any
│                         # upstream stage produced them, independent of
│                         # whether the sample got a full or minimal bundle
│                         # (task 42 §4). The graph, map or depth may be absent
│                         # on a full bundle if its stage failed; the
│                         # reason is in metadata.json's `diagnostics`
├── INT-2026-0008/
│   └── ...
├── run_manifest.json     # samplesheet snapshot + reference bundle version + pipeline commit
└── run-report.html  # cross-sample summary: N samples, status breakdown
```

`organelle_assembly.fasta` / `organelle_annotation.gff` / `barcodes.fasta`
are present only on the **full** bundle (`sample_status` `ok`,
`low_coverage` or `no_barcode`, task 42 §3.1); the **minimal** bundle
(`fail`, `no_assembly`) ships only `metadata.json` + `report.html` — no
empty placeholder FASTA/GFF ([rule 18](../CONSTITUTION.md)).

A full bundle can be **complete** or **partial**: `metadata.json`'s `recovery.completeness` (`complete` / `partial` / `unknown`, with closed-enum `reasons`) records whether the target is short and whether any panel locus was `not_found`. A locus with reason `primer_site_not_found` does not count: a diverged primer site says nothing about the assembly (task 87_trnh_psba_spacer_barcode). It sits beside `sample_status` and never changes it (task 69_partial_recovery_flag.md). A target longer than `params.expected_target_size.<target>.max_bp` is a separate finding, `recovery.size_findings: ["target_long"]`: nothing is missing, so it changes neither completeness nor `sample_status`. `recovery.max_size_tested` is `false` where there is no maximum to test against (`plant_mt`) (task 82_barcode_and_report_small_fixes).
