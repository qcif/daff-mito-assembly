#!/usr/bin/env python3
"""COLLATE (C6) — spec §2 stage 15, §6a.5, task 42.

Reads every upstream artifact for one sample, derives a single
`sample_status` (CONSTITUTION.md principle 7 — five distinguishable
signals, never a boolean), assembles the per-sample output bundle
(`organelle_assembly.fasta`, `organelle_annotation.gff`,
`barcodes.fasta`, `metadata.json`, `report.html`), and emits
`metadata.json` — the Taxodactyl handoff record, the biosecurity audit
trail (rule 16), and the input contract for both report tiers.

`report.html` is rendered from `metadata.json` via `report/report.py`
(task 43a) — a render failure yields a minimal fallback report rather
than aborting the sample (§5.2).

Always exits 0 (CONSTITUTION rule 8, mirroring C2/C8's contract): a
sample whose inputs are unreadable gets a `metadata.json` recording
that fact, not a stack trace that takes its siblings down.
"""

import argparse
import html
import json
import logging
import sys
import traceback
from pathlib import Path

# Sibling modules in bin/, staged onto the container PATH by Nextflow's
# bin/ auto-staging — the same mechanism bin_target.py relies on for
# intervals/plastid_canonicalise (rule 19: reuse, don't reimplement).
# `report/` is a package staged the same way (task 43a §5.1 — verified
# with a standalone Nextflow repro that a bin/ subpackage imports
# cleanly from a sibling script).
from annotation_gff import build_alias_index, canonicalise
from insilico_pcr import REASON_SITE_NOT_FOUND
from locus_panel import gene_names
from report.report import render as render_report
from report.utils import DIAGNOSTIC_NOT_APPLICABLE, describe_schema_error
from src import logs

LOG = logging.getLogger(__name__)

# Arguments naming upstream results. Which ones are absent depends on how
# far the sample got.
UPSTREAM_INPUTS = (
    "intake_json", "dedup_stats", "status_json", "coverage_json",
    "recruit_stats", "nanoplot_raw", "nanoplot_clean", "bin_metadata_json",
    "assembly_info", "target_fasta", "blast_tsv", "barcodes_fasta",
    "secondaries_tsv", "validation_tsv", "annotation_gff",
    "annotation_summary", "genetic_code_json", "rotation_json",
    "organelle_map_svg", "graph_svg", "plastid_isoforms", "refs_manifest",
)

# NanoStats.txt fields consumed for the read_qc block (task 43a §4.1).
# An explicit allowlist rather than slugifying every line — NanoPlot's
# `Reads >Q5/Q7/...` threshold rows are not part of this contract, and
# parsing them would make read_qc shape depend on the NanoPlot version.
NANOSTATS_FIELDS = {
    "number_of_reads": int,
    "number_of_bases": float,
    "median_read_length": float,
    "mean_read_length": float,
    "read_length_stdev": float,
    "n50": float,
    "mean_qual": float,
    "median_qual": float,
}

SCHEMA = "wf5/sample-metadata/v1"

# sample_status.json's gate vocabulary (task 35). Anything else fails
# closed (§3.1) rather than defaulting to "ok".
GATE_OK = "ok"
GATE_LOW_COVERAGE = "low_coverage"
GATE_FAIL = "fail"
KNOWN_GATE_STATUSES = (GATE_OK, GATE_LOW_COVERAGE, GATE_FAIL)

# intake.json's status vocabulary (task 61). Anything else fails closed.
INTAKE_VALID = "valid"
INTAKE_INVALID = "invalid"

# Derived sample_status vocabulary (CONSTITUTION principle 7, §3.1).
STATUS_INVALID_INPUT = "invalid_input"
STATUS_OK = "ok"
STATUS_LOW_COVERAGE = "low_coverage"
STATUS_NO_ASSEMBLY = "no_assembly"
STATUS_NO_BARCODE = "no_barcode"
STATUS_FAIL = "fail"

# Recovery completeness vocabulary (task 69).
RECOVERY_COMPLETE = "complete"
RECOVERY_PARTIAL = "partial"
RECOVERY_UNKNOWN = "unknown"
REASON_TARGET_SHORT = "target_short"
REASON_LOCI_NOT_FOUND = "loci_not_found"
LOCUS_NOT_FOUND = "not_found"
# Size finding, separate from completeness: the target is longer than
# expected, so nothing is missing but it may be a chimera, a
# duplicate or a real expansion.
SIZE_TARGET_LONG = "target_long"
CLEAN_RECOVERY_REASON = "clean recovery"

# Plain-words description of each intake error kind, completed with the
# 1-based record number.
INTAKE_ERROR_PHRASES = {
    "gzip_stream": "is corrupt: the gzip stream breaks after read {n}",
    "truncated_record": "is truncated: read {record} ends partway through",
    "length_mismatch": (
        "is corrupt: read {record} has sequence and quality strings "
        "of different lengths"),
    "bad_header": (
        "is not valid FASTQ: the header of read {record} does not "
        "start with '@'"),
    "bad_separator": (
        "is not valid FASTQ: the separator line of read {record} "
        "does not start with '+'"),
    "empty": "is empty: it contains no reads",
}
INTAKE_FIX_ADVICE = "Re-export or re-upload the file."
INTAKE_CONFLICT_ADVICE = "Re-export the reads from the sequencing run."
QC_UNAVAILABLE_REASON = (
    "NanoPlot read QC is unavailable for this sample ({missing}): the "
    "NanoPlot stage failed or produced no readable statistics."
)

# Diagnostics that no other stage consumes: metadata key -> label and
# the processes that produce it, in order.
DIAGNOSTIC_STAGES = {
    "graph_svg": (
        "assembly graph",
        ("ALLOCATE_GRAPH_SENTINELS", "BANDAGE_NG", "ANNOTATE_GRAPH_SVG")),
    "organelle_map_svg": ("organelle map", ("ORGANELLE_MAP",)),
    "depth_track": ("read-depth track", ("TARGET_DEPTH",)),
}
DIAGNOSTIC_FAILED_REASON = (
    "The {label} is unavailable for this sample: the {stages} stage "
    "failed. The assembly, annotation and barcodes are unaffected. "
    "See {logs}."
)
DIAGNOSTIC_EMPTY_REASON = (
    "The {label} is unavailable for this sample: the {stage} stage ran "
    "but drew nothing. The assembly, annotation and barcodes are "
    "unaffected."
)

FULL_BUNDLE_STATUSES = (STATUS_OK, STATUS_LOW_COVERAGE, STATUS_NO_BARCODE)

BUNDLE_FULL = "full"
BUNDLE_MINIMAL = "minimal"

DIAGNOSTICS_DIR = "diagnostics"

# depth.json fields that hold the plotted track, not a summary.
DEPTH_TRACK_FIELDS = ("window_size", "windows")

# Reasonable defaults for tools that carry no self-reported version
# (blastn, Flye, BandageNG) — pinned per conf/containers.config, the
# single source of truth for the actual running version.
TOOL_VERSIONS = {
    "flye": "2.9.6",
    "bandage_ng": "2026.6.1",
    "blastn": "2.17.0",
}


def read_json(path):
    """Return the parsed JSON at `path`, or None if it is missing,
    empty, or malformed. Absence is data, not an error (§7)."""
    if not path:
        return None
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return None
    try:
        return json.loads(p.read_text())
    except json.JSONDecodeError as exc:
        LOG.warning("%s is not valid JSON (%s): treated as absent", p, exc)
        return None


def read_tsv(path):
    """Return a list of dict rows from a tab-delimited file with a
    header row, or [] if the file is missing or empty."""
    if not path:
        return []
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return []
    lines = p.read_text().splitlines()
    header = lines[0].split("\t")
    return [
        dict(zip(header, line.split("\t")))
        for line in lines[1:]
        if line
    ]


def is_empty_fasta(path) -> bool:
    """A `target.fasta` that does not exist, or exists with zero bytes,
    both count as empty — BIN_TARGET's withheld-substitution case
    writes the latter (§3.2)."""
    if not path:
        return True
    p = Path(path)
    return not p.is_file() or p.stat().st_size == 0


def describe_intake_error(file_record: dict) -> str:
    """One plain-words sentence for a file that failed the intake check."""
    error = file_record.get("error") or {}
    record = error.get("record")
    phrase = INTAKE_ERROR_PHRASES.get(error.get("kind"))
    if phrase is None:
        phrase = f"failed the intake check ({error.get('detail')})"
    text = phrase.format(
        record=f"{record:,}" if isinstance(record, int) else record,
        n=f"{record - 1:,}" if isinstance(record, int) else record,
    )
    return f"{file_record.get('name')} {text}."


def describe_conflict(conflict: dict) -> str:
    """One plain-words sentence for a file holding read IDs that repeat
    with different sequences."""
    count = conflict.get("count")
    return (
        f"{conflict.get('name')} contains "
        f"{count:,} read ID{'s' if count != 1 else ''} that appear more "
        f"than once with different sequences (for example "
        f"{conflict.get('example')}), so the file cannot be repaired "
        f"automatically.")


def deduplication_section(dedup_stats) -> dict:
    """DEDUPLICATE's counts, or a `ran: false` marker when the stage
    did not run for this sample."""
    if not dedup_stats:
        return {"ran": False}
    return {
        "ran": True,
        "records_in": dedup_stats.get("records_in"),
        "records_out": dedup_stats.get("records_out"),
        "removed": dedup_stats.get("removed"),
    }


def classify_intake(intake):
    """Return (STATUS_INVALID_INPUT, reason) unless intake.json says the
    reads are valid, else None. Unreadable or unrecognised intake
    records fail closed (rule 18)."""
    if intake is None:
        return (
            STATUS_INVALID_INPUT,
            "the intake record is missing or unreadable, so the input "
            "reads were not confirmed valid — failing closed",
        )
    if intake.get("status") == INTAKE_VALID:
        return None
    if intake.get("status") != INTAKE_INVALID:
        return (
            STATUS_INVALID_INPUT,
            f"unrecognised intake status {intake.get('status')!r} — "
            "failing closed to the minimal bundle",
        )
    bad = [f for f in intake.get("files") or [] if f.get("error")]
    conflicts = intake.get("conflicts") or []
    sentences = " ".join(
        [describe_intake_error(f) for f in bad]
        + [describe_conflict(c) for c in conflicts])
    advice = (
        INTAKE_CONFLICT_ADVICE if conflicts and not bad
        else INTAKE_FIX_ADVICE)
    return STATUS_INVALID_INPUT, f"{sentences} {advice}".strip()


def classify_sample(
    gate_status, contigs_selected, target_fasta_empty, n_loci_recovered,
):
    """Derive the sample-level status per §3.1's dispatch matrix.

    Dispatch on a parsed, explicit allowlist; fail closed on an
    unrecognised gate status rather than defaulting to "ok" (rule 18).
    """
    if gate_status not in KNOWN_GATE_STATUSES:
        return (
            STATUS_FAIL,
            f"unrecognised coverage-gate status {gate_status!r} — "
            "failing closed to the minimal bundle",
        )

    if gate_status == GATE_FAIL:
        return STATUS_FAIL, "coverage gate soft-failed below the hard floor"

    no_assembly = (not contigs_selected) or target_fasta_empty
    if no_assembly:
        return (
            STATUS_NO_ASSEMBLY,
            "coverage gate passed but no target contig was selected "
            "(or the withheld plastid substitution left target.fasta "
            "empty — spec §3.6)",
        )

    if n_loci_recovered == 0:
        return (
            STATUS_NO_BARCODE,
            "assembly and annotation exist, but no barcode locus "
            "was recovered (pass or partial)",
        )

    if gate_status == GATE_LOW_COVERAGE:
        return (
            STATUS_LOW_COVERAGE,
            "assembled under the coverage warn floor — result is real "
            "but incomplete",
        )

    return STATUS_OK, CLEAN_RECOVERY_REASON


def fasta_total_length(path):
    """Total residues over every record of a FASTA, or None when the
    file is absent or holds no sequence."""
    if not path or not Path(path).is_file():
        return None
    total = sum(
        len(line.strip())
        for line in Path(path).read_text().splitlines()
        if line and not line.startswith(">")
    )
    return total or None


def classify_recovery(
    sample_status, target_length_bp, expected_min_bp, expected_max_bp,
    min_fraction, locus_rows, panel,
):
    """Recovery completeness for a sample that shipped a result.

    Returns None for statuses that already say what happened. Fails
    closed to "unknown" when an input needed for the verdict is
    missing (rule 18) rather than defaulting to "complete".

    `size_findings` is independent of that verdict.
    `max_size_tested` is false when the target has no configured
    maximum or its length is unreadable, so an empty list is never
    mistaken for a passed check.
    """
    if sample_status not in (STATUS_OK, STATUS_LOW_COVERAGE):
        return None

    max_size_tested = (
        target_length_bp is not None and expected_max_bp is not None)
    recovery = {
        "completeness": RECOVERY_UNKNOWN,
        "reasons": [],
        "target_length_bp": target_length_bp,
        "expected_min_bp": expected_min_bp,
        "expected_max_bp": expected_max_bp,
        "min_fraction": min_fraction,
        "loci_not_found": [],
        "unknown_reason": None,
        "max_size_tested": max_size_tested,
        "size_findings": (
            [SIZE_TARGET_LONG]
            if max_size_tested and target_length_bp > expected_max_bp
            else []),
    }

    by_locus = {}
    for row in locus_rows:
        by_locus.setdefault(row.get("gene"), []).append(row)
    absent = [gene for gene in panel if gene not in by_locus]

    if target_length_bp is None:
        recovery["unknown_reason"] = (
            "the organelle target length is unreadable")
    elif expected_min_bp is None or min_fraction is None:
        recovery["unknown_reason"] = (
            "no expected size is configured for this assembly target")
    elif not panel:
        recovery["unknown_reason"] = (
            "no barcode panel is configured for this assembly target")
    elif absent:
        recovery["unknown_reason"] = (
            "panel locus missing from validation.tsv: "
            + ", ".join(absent))
    if recovery["unknown_reason"]:
        return recovery

    # A multi-copy locus counts as missing only if every row is not_found.
    # A missing primer site does not count: the site may have diverged, so
    # it says nothing about how complete the assembly is.
    missing = [
        gene for gene in panel
        if all(
            row.get("status") == LOCUS_NOT_FOUND
            and row.get("reason") != REASON_SITE_NOT_FOUND
            for row in by_locus[gene])
    ]
    reasons = []
    if target_length_bp < min_fraction * expected_min_bp:
        reasons.append(REASON_TARGET_SHORT)
    if missing:
        reasons.append(REASON_LOCI_NOT_FOUND)
    recovery["reasons"] = reasons
    recovery["loci_not_found"] = missing
    recovery["completeness"] = (
        RECOVERY_PARTIAL if reasons else RECOVERY_COMPLETE)
    return recovery


def partial_recovery_clause(recovery: dict) -> str:
    """The "partial recovery — …" clause naming each reason that applies."""
    parts = []
    if REASON_TARGET_SHORT in recovery["reasons"]:
        parts.append(
            f"target {recovery['target_length_bp']:,} bp (< "
            f"{recovery['min_fraction'] * 100:g}% of the "
            f"{recovery['expected_min_bp']:,} bp expected minimum)")
    if REASON_LOCI_NOT_FOUND in recovery["reasons"]:
        parts.append(
            "panel loci not found: " + ", ".join(recovery["loci_not_found"]))
    return "partial recovery — " + "; ".join(parts)


def apply_recovery_reason(sample_status, reason, recovery):
    """Fold the recovery verdict into sample_status_reason. Only a
    non-complete recovery changes the text."""
    if recovery is None or recovery["completeness"] == RECOVERY_COMPLETE:
        return reason
    if recovery["completeness"] == RECOVERY_UNKNOWN:
        if sample_status == STATUS_OK:
            return (
                "recovery completeness could not be assessed — "
                + recovery["unknown_reason"])
        return reason
    clause = partial_recovery_clause(recovery)
    if sample_status == STATUS_LOW_COVERAGE:
        return f"{reason}; {clause}"
    return clause


def bundle_kind(sample_status: str) -> str:
    return (
        BUNDLE_FULL if sample_status in FULL_BUNDLE_STATUSES
        else BUNDLE_MINIMAL
    )


def kingdom_organelle(assembly_target: str) -> tuple:
    kingdom = "plant" if assembly_target.startswith("plant_") else "animal"
    organelle = assembly_target.rsplit("_", 1)[-1]
    return kingdom, organelle


def panel_loci(locus_panel_path, assembly_target) -> list:
    """The barcode panel's gene names for a target from
    assets/loci.json, or [] if the file or target entry is absent."""
    panel = read_json(locus_panel_path) or {}
    return gene_names(panel.get(assembly_target))


def parse_assembly_info(path):
    """Flye assembly_info.txt -> list of {contig, length, coverage,
    circular} dicts, or [] if the file is missing/empty (no assembly
    was attempted)."""
    if not path or not Path(path).is_file():
        return []
    rows = []
    skipped = logs.SkippedRecords(path)
    for line_no, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 4:
            skipped.add(line_no, (
                f"expected at least 4 columns, got {len(parts)}; the contig "
                "is missing from the assembly statistics"))
            continue
        rows.append({
            "contig": parts[0],
            "length": int(parts[1]),
            "coverage": float(parts[2]),
            "circular": parts[3].strip().upper() == "Y",
        })
    skipped.finish()
    return rows


def n50(lengths) -> int:
    if not lengths:
        return None
    ordered = sorted(lengths, reverse=True)
    total = sum(ordered)
    half = total / 2
    running = 0
    for length in ordered:
        running += length
        if running >= half:
            return length
    return ordered[-1]  # pragma: no cover — unreachable, guards division


def has_depth(depth) -> bool:
    """TARGET_DEPTH writes a valid file with no contigs when there was no
    target to map to."""
    return bool(depth and depth.get("contigs"))


def depth_section(depth):
    """depth.json's summary figures without the per-window track, or None
    when no depth was measured."""
    if not has_depth(depth):
        return None
    return {
        "per_contig": [
            {k: v for k, v in contig.items()
             if k not in DEPTH_TRACK_FIELDS}
            for contig in depth["contigs"]
        ],
        "sample_median": depth.get("sample_median"),
        "gate_estimate_ratio": depth.get("gate_estimate_ratio"),
        "subsample_fraction": depth.get("subsample_fraction"),
        "low_depth_threshold": depth.get("low_depth_threshold"),
        "filters": depth.get("filters"),
    }


def assembly_section(assembly_info_rows, bin_metadata, depth=None):
    if not assembly_info_rows and bin_metadata is None:
        return None
    lengths = [r["length"] for r in assembly_info_rows]
    return {
        "contig_count": len(assembly_info_rows) or None,
        "n50": n50(lengths),
        "total_bp": sum(lengths) if lengths else None,
        "contigs": assembly_info_rows,
        "bin_metadata": bin_metadata,
        "depth": depth_section(depth),
    }


def top_blast_hits(path):
    """Best hit (max bitscore) per query contig from blastn outfmt 6
    `qaccver saccver pident length qcovs evalue bitscore stitle`."""
    cols = [
        "qaccver", "saccver", "pident", "length",
        "qcovs", "evalue", "bitscore", "stitle",
    ]
    best = {}
    if not path or not Path(path).is_file():
        return []
    skipped = logs.SkippedRecords(path)
    for line_no, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) < len(cols):
            skipped.add(line_no, (
                f"expected {len(cols)} columns, got {len(fields)}; a BLAST "
                "hit is missing from the report"))
            continue
        row = dict(zip(cols, fields))
        row["pident"] = float(row["pident"])
        row["length"] = int(row["length"])
        row["qcovs"] = float(row["qcovs"])
        row["evalue"] = float(row["evalue"])
        row["bitscore"] = float(row["bitscore"])
        current = best.get(row["qaccver"])
        if current is None or row["bitscore"] > current["bitscore"]:
            best[row["qaccver"]] = row
    skipped.finish()
    return [best[k] for k in sorted(best)]


def homology_section(blast_tsv_path):
    hits = top_blast_hits(blast_tsv_path)
    if not hits:
        return None
    return {"top_hits": hits}


def barcodes_section(validation_tsv_path):
    rows = read_tsv(validation_tsv_path)
    if not rows:
        return None
    n_passed = sum(1 for r in rows if r.get("status") == "pass")
    n_partial = sum(1 for r in rows if r.get("status") == "partial")
    return {"loci": rows, "n_passed": n_passed, "n_partial": n_partial}


def n_loci_recovered(validation_tsv_path) -> int:
    """Loci that ship a barcode sequence — `pass` or `partial` alike.
    Used only to decide the `no_barcode` gate (§3.1): a sample with
    only partials still has something to hand Taxodactyl, so it must
    not be reported as having no barcode (CONSTITUTION principle 7)."""
    rows = read_tsv(validation_tsv_path)
    return sum(1 for r in rows if r.get("status") in ("pass", "partial"))


def with_canonical_names(summary: dict, gene_sets_path) -> dict:
    """Add a canonical spelling alongside every raw annotator gene name
    in `annotation_summary.json`'s cross-check buckets (§5.3 —
    `cds_crosscheck.agreed`/`miniprot_only` are flat raw-name lists;
    `annotator_only` is a list of {gene, reason} dicts). `cds_rescued`
    is left untouched: rescued features are already named by their
    canonical gene (`build_rescued_feature`), so there is no raw form
    to pair it with."""
    crosscheck = summary.get("cds_crosscheck")
    if not crosscheck or not gene_sets_path:
        return summary

    gene_sets = read_json(gene_sets_path) or {}
    gene_set = gene_sets.get("sets", {}).get(summary.get("assembly_target"))
    alias_index = build_alias_index(gene_set) if gene_set else {}

    def pair(names):
        return {
            "raw": list(names),
            "canonical": [canonicalise(n, alias_index) for n in names],
        }

    out = dict(summary)
    out_crosscheck = dict(crosscheck)
    for flat_field in ("agreed", "miniprot_only"):
        if flat_field in out_crosscheck:
            out_crosscheck[flat_field] = pair(out_crosscheck[flat_field])
    if "annotator_only" in out_crosscheck and out_crosscheck["annotator_only"]:
        out_crosscheck["annotator_only"] = [
            {**entry, "canonical": canonicalise(entry["gene"], alias_index)}
            for entry in out_crosscheck["annotator_only"]
        ]
    out["cds_crosscheck"] = out_crosscheck
    return out


def parse_nanostats(nanoplot_dir) -> dict:
    """Parse a NanoPlot `--tsv_stats` NanoStats.txt into the
    NANOSTATS_FIELDS subset, or None if the directory/file is absent,
    empty or carries none of the expected fields (a malformed report
    must not break collation — §7)."""
    if not nanoplot_dir:
        return None
    path = Path(nanoplot_dir) / "NanoStats.txt"
    if not path.is_file() or path.stat().st_size == 0:
        return None
    result = {}
    skipped = logs.SkippedRecords(path)
    for line_no, line in enumerate(path.read_text().splitlines(), 1):
        key, sep, value = line.partition("\t")
        if not sep:
            continue
        key = key.strip().rstrip(":")
        cast = NANOSTATS_FIELDS.get(key)
        if cast is None:
            continue
        try:
            result[key] = cast(value.strip())
        except ValueError as exc:
            skipped.add(line_no, (
                f"{key}: {exc}; the value is missing from the report"))
    skipped.finish()
    return result or None


def filter_yield(raw_stats, clean_stats) -> dict:
    """Reads/bases retained through CHOPPER + FILTLONG, derived from
    the raw-vs-clean NanoPlot pair rather than a stats-emitting step on
    either tool (task 43a §4.1)."""
    if not raw_stats or not clean_stats:
        return None
    raw_reads = raw_stats.get("number_of_reads") or 0
    raw_bases = raw_stats.get("number_of_bases") or 0
    clean_reads = clean_stats.get("number_of_reads") or 0
    clean_bases = clean_stats.get("number_of_bases") or 0
    return {
        "reads_retained": clean_reads,
        "reads_retained_pct": (
            round(100 * clean_reads / raw_reads, 2) if raw_reads else None
        ),
        "bases_retained": clean_bases,
        "bases_retained_pct": (
            round(100 * clean_bases / raw_bases, 2) if raw_bases else None
        ),
    }


def read_qc_section(nanoplot_raw, nanoplot_clean) -> dict:
    """Raw/clean stats plus `unavailable_reason`, which is null when
    both reports were read and otherwise says which are missing."""
    raw_stats = parse_nanostats(nanoplot_raw)
    clean_stats = parse_nanostats(nanoplot_clean)
    missing = [
        label for label, stats in (
            ("raw reads", raw_stats), ("clean reads", clean_stats))
        if stats is None
    ]
    return {
        "raw": raw_stats,
        "clean": clean_stats,
        "filter_yield": filter_yield(raw_stats, clean_stats),
        "unavailable_reason": (
            QC_UNAVAILABLE_REASON.format(missing=" and ".join(missing))
            if missing else None),
    }


def join_or(items) -> str:
    """'a', 'a or b', 'a, b or c'."""
    *head, last = items
    return f"{', '.join(head)} or {last}" if head else last


def diagnostic_record(
    name, path, sample_id, bundle, has_content=True,
) -> dict:
    """Whether one diagnostic exists and, if not, why. A missing file
    means a stage failed; one that is empty or has no content means the
    stage had nothing to draw."""
    exists = bool(path) and Path(path).is_file()
    present = (
        exists and Path(path).stat().st_size > 0 and has_content)
    label, stages = DIAGNOSTIC_STAGES[name]
    if present:
        reason = None
    elif bundle != BUNDLE_FULL:
        reason = DIAGNOSTIC_NOT_APPLICABLE
    elif exists:
        reason = DIAGNOSTIC_EMPTY_REASON.format(
            label=label, stage=stages[-1])
    else:
        reason = DIAGNOSTIC_FAILED_REASON.format(
            label=label, stages=join_or(stages),
            logs=join_or([f"errors/{s}/{sample_id}.err" for s in stages]))
    return {"present": present, "unavailable_reason": reason}


def diagnostics_section(
    graph_svg, organelle_map_svg, depth_json, depth, sample_id, bundle,
) -> dict:
    return {
        "graph_svg": diagnostic_record(
            "graph_svg", graph_svg, sample_id, bundle),
        "organelle_map_svg": diagnostic_record(
            "organelle_map_svg", organelle_map_svg, sample_id, bundle),
        "depth_track": diagnostic_record(
            "depth_track", depth_json, sample_id, bundle,
            has_content=has_depth(depth)),
    }


def recruitment_section(recruit_stats_path) -> dict:
    """`recruit_stats.json` (RECRUIT/C-recruit), inlined verbatim
    alongside the coverage gate's own decision (task 43a §4.2)."""
    return read_json(recruit_stats_path)


def rotation_section(rotation):
    """ROTATE_TARGET's per-contig records (task 76), or None when the
    stage did not run."""
    if not rotation:
        return None
    return {
        "status": rotation.get("status"),
        "anchors": rotation.get("anchors") or [],
        "contigs": rotation.get("contigs") or [],
        "plant_pt_frame": rotation.get("plant_pt_frame"),
    }


def isoform_files(isoforms_dir) -> list:
    """The isoform FASTAs in a directory that may be absent or hold only
    its placeholder file."""
    if not isoforms_dir:
        return []
    return sorted(Path(isoforms_dir).glob("*.fasta"))


def provenance_section(
    annotation_summary, genetic_code, refs_manifest, pipeline_commit,
    dedup_stats=None,
):
    tool_versions = dict(TOOL_VERSIONS)
    if dedup_stats and dedup_stats.get("seqkit_version"):
        tool_versions["seqkit"] = dedup_stats["seqkit_version"]
    if annotation_summary:
        tool_versions.update(annotation_summary.get("tool_versions") or {})
    return {
        "pipeline_commit": pipeline_commit or None,
        "reference_bundle_version": (
            (refs_manifest or {}).get("version")
        ),
        "reference_bundle_generated_at": (
            (refs_manifest or {}).get("generated_at")
        ),
        "tool_versions": tool_versions,
        "genetic_code": genetic_code,
    }


def build_metadata(args) -> dict:
    meta = read_json(args.meta_json) or {}
    status_json = read_json(args.status_json) or {}
    coverage_json = read_json(args.coverage_json) or {}
    intake = read_json(args.intake_json)
    dedup_stats = read_json(args.dedup_stats)
    if intake is not None:
        intake["deduplication"] = deduplication_section(dedup_stats)
    bin_metadata = read_json(args.bin_metadata_json)
    annotation_summary = read_json(args.annotation_summary)
    if annotation_summary is not None:
        annotation_summary = with_canonical_names(
            annotation_summary, args.gene_sets)
    genetic_code = read_json(args.genetic_code_json)
    rotation = read_json(args.rotation_json)
    depth = read_json(args.depth_json)
    refs_manifest = read_json(args.refs_manifest)

    gate_status = status_json.get("status")
    contigs_selected = (
        (bin_metadata or {}).get("contigs_selected") or []
    )
    target_empty = is_empty_fasta(args.target_fasta)
    loci_recovered = n_loci_recovered(args.validation_tsv)

    intake_verdict = (
        classify_intake(intake) if args.intake_json is not None else None)
    if intake_verdict is not None:
        sample_status, reason = intake_verdict
    else:
        sample_status, reason = classify_sample(
            gate_status, contigs_selected, target_empty, loci_recovered)

    assembly_target = meta["assembly_target"]
    recovery = classify_recovery(
        sample_status, fasta_total_length(args.target_fasta),
        args.expected_min_bp, args.expected_max_bp,
        args.partial_min_fraction, read_tsv(args.validation_tsv),
        panel_loci(args.locus_panel, assembly_target))
    reason = apply_recovery_reason(sample_status, reason, recovery)
    kingdom, organelle = kingdom_organelle(assembly_target)
    assembly_info_rows = parse_assembly_info(args.assembly_info)

    return {
        "$schema": SCHEMA,
        "sample_id": meta["sample_id"],
        "assembly_target": assembly_target,
        "kingdom": kingdom,
        "organelle": organelle,
        "sample_info": meta.get("sample_info", ""),
        "sample_type": meta.get("sample_type", ""),
        "sample_receipt_date": meta.get("sample_receipt_date", ""),
        "storage_location": meta.get("storage_location", ""),
        "sample_status": sample_status,
        "sample_status_reason": reason,
        "bundle": bundle_kind(sample_status),
        "recovery": recovery,
        "coverage": {
            "gate": status_json or None,
            "estimate": coverage_json or None,
            "recruitment": recruitment_section(args.recruit_stats),
        },
        "assembly": assembly_section(
            assembly_info_rows, bin_metadata, depth),
        "homology": homology_section(args.blast_tsv),
        "barcodes": barcodes_section(args.validation_tsv),
        "rotation": rotation_section(rotation),
        "annotation": annotation_summary,
        "intake": intake,
        "read_qc": (
            None if sample_status == STATUS_INVALID_INPUT
            else read_qc_section(args.nanoplot_raw, args.nanoplot_clean)),
        "diagnostics": diagnostics_section(
            args.graph_svg, args.organelle_map_svg, args.depth_json, depth,
            meta["sample_id"], bundle_kind(sample_status)),
        "provenance": provenance_section(
            annotation_summary, genetic_code, refs_manifest,
            args.pipeline_commit, dedup_stats,
        ),
    }


def copy_bytes(src, dst) -> None:
    Path(dst).write_bytes(Path(src).read_bytes())


def assemble_bundle(args, metadata: dict) -> None:
    """Write the per-sample bundle: full (assembly + annotation +
    barcodes) or minimal (metadata + report only), plus diagnostics —
    all relative to the process work directory, which `publishDir`
    copies verbatim into `outdir/<sample_id>/` (spec §0). No empty
    placeholder FASTA/GFF on the minimal path — an empty file that
    looks like a result is worse than an absent one (rule 18)."""
    diagnostics = Path(DIAGNOSTICS_DIR)

    if metadata["bundle"] == BUNDLE_FULL:
        if args.target_fasta and Path(args.target_fasta).is_file():
            copy_bytes(args.target_fasta, "organelle_assembly.fasta")
        if args.annotation_gff and Path(args.annotation_gff).is_file():
            copy_bytes(args.annotation_gff, "organelle_annotation.gff")
        if args.barcodes_fasta and Path(args.barcodes_fasta).is_file():
            copy_bytes(args.barcodes_fasta, "barcodes.fasta")

    diagnostic_files = {
        "validation.tsv": args.validation_tsv,
        "secondaries.tsv": args.secondaries_tsv,
        "bin_metadata.json": args.bin_metadata_json,
        "rotation.json": args.rotation_json,
        "annotation_summary.json": args.annotation_summary,
        "organelle_map.svg": args.organelle_map_svg,
        "graph.svg": args.graph_svg,
        "depth.json": args.depth_json,
    }
    isoforms = isoform_files(args.plastid_isoforms)
    has_diagnostics = isoforms or any(
        p and Path(p).is_file() for p in diagnostic_files.values())
    if has_diagnostics:
        diagnostics.mkdir(parents=True, exist_ok=True)
        for name, path in diagnostic_files.items():
            if path and Path(path).is_file():
                copy_bytes(path, diagnostics / name)
        if isoforms:
            iso_dir = diagnostics / "plastid_isoforms"
            iso_dir.mkdir(exist_ok=True)
            for child in isoforms:
                copy_bytes(child, iso_dir / child.name)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--meta-json", type=Path, required=True,
        help="JSON file carrying sample_id, assembly_target, and the "
             "submitter-supplied optional samplesheet columns — written "
             "by the calling Nextflow process rather than passed as "
             "individual free-text CLI flags, since sample_info etc. "
             "are unconstrained submitter text and shell-quoting them "
             "directly would be a command-injection risk")
    p.add_argument("--pipeline-commit", default="")
    p.add_argument("--workflow-start", default=None,
                   help="workflow.start (ISO 8601), for the report's "
                        "wall-time panel (task 43b §2.1 item 3)")

    p.add_argument("--intake-json", type=Path, default=None,
                   help="PARSE_SAMPLESHEET's intake.json (task 61)")
    p.add_argument("--dedup-stats", type=Path, default=None,
                   help="DEDUPLICATE's dedup_stats.json (task 71)")
    p.add_argument("--status-json", type=Path, default=None)
    p.add_argument("--coverage-json", type=Path, default=None)
    p.add_argument("--recruit-stats", type=Path, default=None)
    p.add_argument("--nanoplot-raw", type=Path, default=None,
                   help="NANOPLOT_RAW's reports/ dir (NanoStats.txt)")
    p.add_argument("--nanoplot-clean", type=Path, default=None,
                   help="NANOPLOT_CLEAN's reports/ dir (NanoStats.txt)")
    p.add_argument("--bin-metadata-json", type=Path, default=None)
    p.add_argument("--assembly-info", type=Path, default=None)
    p.add_argument("--target-fasta", type=Path, default=None)
    p.add_argument("--blast-tsv", type=Path, default=None)
    p.add_argument("--barcodes-fasta", type=Path, default=None)
    p.add_argument("--secondaries-tsv", type=Path, default=None)
    p.add_argument("--validation-tsv", type=Path, default=None)
    p.add_argument("--annotation-gff", type=Path, default=None)
    p.add_argument("--annotation-summary", type=Path, default=None)
    p.add_argument("--genetic-code-json", type=Path, default=None)
    p.add_argument("--rotation-json", type=Path, default=None,
                   help="ROTATE_TARGET's rotation.json (task 76)")
    p.add_argument("--organelle-map-svg", type=Path, default=None)
    p.add_argument("--graph-svg", type=Path, default=None)
    p.add_argument("--plastid-isoforms", type=Path, default=None)
    p.add_argument("--depth-json", type=Path, default=None,
                   help="TARGET_DEPTH's depth.json")

    p.add_argument("--locus-panel", type=Path, default=None,
                   help="assets/loci.json — the barcode panel per target")
    p.add_argument("--expected-min-bp", type=int, default=None,
                   help="params.expected_target_size min_bp for this target")
    p.add_argument("--expected-max-bp", type=int, default=None,
                   help="params.expected_target_size max_bp (may be unset)")
    p.add_argument("--partial-min-fraction", type=float, default=None,
                   help="params.partial_recovery_min_fraction")
    p.add_argument("--gene-sets", type=Path, default=None)
    p.add_argument("--refs-manifest", type=Path, default=None)
    p.add_argument("--schema", type=Path, default=None,
                   help="assets/sample_metadata.schema.json — validated "
                        "against if given, with a warning on mismatch")

    p.add_argument("--params-json", type=Path, default=None,
                   help="Resolved workflow params, for the report's "
                        "'view all parameters' modal (task 43a §4.4)")
    p.add_argument("--report-templates", type=Path, default=None,
                   help="scripts/report/templates/ (task 43a §5.1)")
    p.add_argument("--report-static", type=Path, default=None,
                   help="scripts/report/static/ (task 43a §5.1)")

    p.add_argument("--out-metadata", type=Path, default=Path("metadata.json"))
    p.add_argument("--out-report", type=Path, default=Path("report.html"))
    logs.add_arguments(p)
    args = p.parse_args()
    logs.configure("collate", args.sample_id, args.log_file)
    LOG.info("Started: %s", logs.fields(
        expected_min_bp=args.expected_min_bp,
        expected_max_bp=args.expected_max_bp,
        partial_min_fraction=args.partial_min_fraction))
    LOG.info("Inputs not supplied: %s", ", ".join(
        name for name in UPSTREAM_INPUTS
        if getattr(args, name) is None) or "none")

    metadata = build_metadata(args)
    LOG.info(
        "Sample status: %s (%s)", metadata["sample_status"],
        metadata["sample_status_reason"])
    for record in metadata["diagnostics"].values():
        reason = record["unavailable_reason"]
        if reason and reason != DIAGNOSTIC_NOT_APPLICABLE:
            LOG.warning("%s", reason)
    LOG.info("Writing the %s bundle", metadata["bundle"])
    assemble_bundle(args, metadata)

    if args.schema is not None and args.schema.is_file():
        try:
            import jsonschema
            jsonschema.validate(
                metadata, json.loads(args.schema.read_text()))
        except Exception as exc:  # noqa: BLE001 — never fail the sample
            LOG.warning(
                "metadata.json failed schema validation: %s",
                describe_schema_error(exc))

    args.out_metadata.write_text(json.dumps(metadata, indent=2) + "\n")
    LOG.info("Rendering %s", args.out_report)
    render_bundle_report(args, metadata)
    LOG.info("Finished: %s", logs.fields(
        sample_status=metadata["sample_status"], bundle=metadata["bundle"]))
    return 0


def render_bundle_report(args, metadata: dict) -> None:
    """Render report.html, never letting a rendering defect take the
    sample's bundle down with it (§5.2, CONSTITUTION rule 8): a
    template typo or malformed artefact yields a minimal fallback
    report naming the sample and carrying the traceback, not a crash
    that aborts COLLATE for every sample in the run."""
    if args.report_templates is None or args.report_static is None:
        args.out_report.touch()
        return
    try:
        render_report(
            metadata=metadata,
            template_dir=args.report_templates,
            static_dir=args.report_static,
            out_path=args.out_report,
            params=read_json(args.params_json) or {},
            nanoplot_raw_dir=args.nanoplot_raw,
            nanoplot_clean_dir=args.nanoplot_clean,
            organelle_map_svg=args.organelle_map_svg,
            graph_svg=args.graph_svg,
            depth_json=args.depth_json,
            annotation_gff=args.annotation_gff,
            barcodes_fasta=args.barcodes_fasta,
            assembly_fasta=args.target_fasta,
            workflow_start=args.workflow_start,
        )
    except Exception:  # noqa: BLE001 — rendering must never fail the bundle
        tb = traceback.format_exc()
        LOG.exception(
            "Report rendering failed: %s holds a fallback page",
            args.out_report)
        sample_id = html.escape(str(metadata.get('sample_id')))
        args.out_report.write_text(
            "<!DOCTYPE html><html><body>"
            "<h1>Report rendering failed</h1>"
            f"<p>Sample: <code>{sample_id}</code></p>"
            "<p>metadata.json was written successfully; only the human-"
            "readable report failed to render. See the traceback below "
            "and COLLATE's task log.</p>"
            f"<pre>{html.escape(tb)}</pre>"
            "</body></html>"
        )


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
