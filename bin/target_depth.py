#!/usr/bin/env python3
"""Read depth at every position of the target contigs (C14) — spec §2
stage 9b.

Maps the reads the assembler was given back onto the final target
sequence and counts how many cover each position. Writes one JSON file
with a windowed depth track and summary figures per contig.

A read crossing the origin of a circular contig cannot align across the
ends of a linear record, so circular contigs are mapped with their first
bases repeated after the end, and depth on the repeat is folded back to
the start.

Depth is reported, never acted on: it changes no status, binning or
barcode. Exits non-zero if minimap2 fails.
"""

import argparse
import json
import logging
import math
import statistics
import subprocess
import sys
import tempfile
from itertools import accumulate
from pathlib import Path

# Sibling module in bin/, staged as a directory onto the container PATH.
from coverage_gate import stderr_tail
from rotate_target import contig_id_of, is_circular, read_fasta, write_fasta
from src import logs

LOG = logging.getLogger(__name__)

SCHEMA = "wf5/target-depth/v1"
MINIMAP2_PRESET = "map-ont"

STATUS_OK = "ok"
STATUS_NO_TARGET = "no_target"

PRIMARY_TAG = "tp:A:P"
PAF_CORE_FIELDS = 12
LOW_PERCENTILE = 5
HIGH_PERCENTILE = 95


def circular_contig_ids(contig_ids: list, bin_metadata: dict) -> set:
    """IDs of the target contigs whose ends join.

    A plastome rebuilt from the assembly graph is a complete circle under
    a new name, so it has no entry of its own in the contig list."""
    canon = bin_metadata.get("plastid_canonicalisation") or {}
    if canon.get("substitution_applied"):
        return set(contig_ids)
    circular = {
        c.get("contig_id") for c in bin_metadata.get("contigs") or []
        if is_circular(c)
    }
    return circular & set(contig_ids)


def extend_circular(records: list, circular: set, overhang: int) -> list:
    """Repeat the first ``overhang`` bases after the end of each circular
    contig, at most one full copy."""
    return [
        (header, seq + seq[:overhang])
        if contig_id_of(header) in circular else (header, seq)
        for header, seq in records
    ]


def run_minimap2(target: Path, reads: Path, threads: int, paf: Path) -> None:
    """Base-level alignment (-c), so PAF identity is exact."""
    LOG.info("Mapping reads to the target")
    with open(paf, "w") as fh:
        try:
            subprocess.run(
                ["minimap2", "-c", "-x", MINIMAP2_PRESET, "--secondary=no",
                 "-t", str(threads), str(target), str(reads)],
                stdout=fh, stderr=subprocess.PIPE, text=True,
                errors="replace", check=True)
        except subprocess.CalledProcessError as exc:
            LOG.error(
                "minimap2 failed with exit code %s: %s",
                exc.returncode, stderr_tail(exc))
            raise


def parse_paf_line(line: str) -> dict:
    fields = line.rstrip("\n").split("\t")
    return {
        "read": fields[0],
        "read_length": int(fields[1]),
        "q_start": int(fields[2]),
        "q_end": int(fields[3]),
        "strand": fields[4],
        "contig": fields[5],
        "t_start": int(fields[7]),
        "t_end": int(fields[8]),
        "matches": int(fields[9]),
        "block": int(fields[10]),
        "primary": PRIMARY_TAG in fields[PAF_CORE_FIELDS:],
    }


def passes_filters(
    aln: dict, min_bp: int, min_read_fraction: float, min_identity: float,
) -> bool:
    """Primary, similar enough, and either long or most of its read.
    Mapping quality is ignored: it is 0 in genuine repeats."""
    aligned = aln["q_end"] - aln["q_start"]
    return (
        aln["primary"]
        and 100 * aln["matches"] >= min_identity * aln["block"]
        and (
            aligned >= min_bp
            or aligned >= min_read_fraction * aln["read_length"])
    )


def clip_to_unused(aln: dict, used: list):
    """The (start, end) target span of ``aln`` after removing read bases
    already placed by a longer alignment, or None if nothing is left.

    ``used`` holds read spans at least as long as this one, so an overlap
    is always at one end or covers it whole."""
    q_start, q_end = aln["q_start"], aln["q_end"]
    for start, end in used:
        if start <= q_start < end:
            q_start = end
        if start < q_end <= end:
            q_end = start
    left = q_start - aln["q_start"]
    right = aln["q_end"] - q_end
    if aln["strand"] == "-":
        left, right = right, left
    t_start, t_end = aln["t_start"] + left, aln["t_end"] - right
    if q_start >= q_end or t_start >= t_end:
        return None
    return t_start, t_end


def target_spans(alignments: list) -> dict:
    """{contig: [(start, end), ...]}, counting each read base once.

    A long read that wraps a circular contig gives two alignments that
    overlap on the read; the longer one keeps the shared bases."""
    by_read = {}
    for aln in alignments:
        by_read.setdefault(aln["read"], []).append(aln)
    spans = {}
    for group in by_read.values():
        used = []
        group.sort(key=lambda a: a["q_start"] - a["q_end"])
        for aln in group:
            span = clip_to_unused(aln, used)
            if span:
                spans.setdefault(aln["contig"], []).append(span)
            used.append((aln["q_start"], aln["q_end"]))
    return spans


def position_depth(spans: list, length: int, mapped_length: int) -> list:
    """Depth at each of ``length`` positions, folding positions past the
    end (up to ``mapped_length``) back to the start."""
    steps = [0] * (mapped_length + 1)
    for start, end in spans:
        steps[start] += 1
        steps[end] -= 1
    extended = list(accumulate(steps[:mapped_length]))
    depth = extended[:length]
    for pos in range(length, mapped_length):
        depth[pos % length] += extended[pos]
    return depth


def window_means(depth: list, n_windows: int) -> tuple:
    """Return (window_size, means); the last window may be shorter."""
    size = max(1, math.ceil(len(depth) / n_windows))
    return size, [
        round(statistics.fmean(depth[i:i + size]), 1)
        for i in range(0, len(depth), size)
    ]


def percentile(ordered: list, pct: float):
    """Nearest-rank percentile of a sorted list."""
    return ordered[max(0, math.ceil(pct / 100 * len(ordered)) - 1)]


def zero_runs(depth: list) -> list:
    """Uncovered stretches as 1-based inclusive [start, end] pairs."""
    runs = []
    for pos, value in enumerate(depth, start=1):
        if value:
            continue
        if runs and runs[-1][1] == pos - 1:
            runs[-1][1] = pos
        else:
            runs.append([pos, pos])
    return runs


def summarise_contig(
    contig_id: str, depth: list, circular: bool, low_depth: float,
    n_windows: int,
) -> dict:
    ordered = sorted(depth)
    size, windows = window_means(depth, n_windows)
    return {
        "contig": contig_id,
        "length": len(depth),
        "circular": circular,
        "median": statistics.median(ordered),
        "mean": round(statistics.fmean(ordered), 2),
        "p5": percentile(ordered, LOW_PERCENTILE),
        "p95": percentile(ordered, HIGH_PERCENTILE),
        "low_depth_fraction": round(
            sum(d < low_depth for d in depth) / len(depth), 4),
        "zero_depth_runs": zero_runs(depth),
        "window_size": size,
        "windows": windows,
    }


def gate_ratio(gate_estimate, sample_median):
    """Gate estimate over mapped median, or None if either is missing or
    nothing mapped."""
    if gate_estimate is None or not sample_median:
        return None
    return round(gate_estimate / sample_median, 3)


def log_contig(contig: dict) -> None:
    runs = contig["zero_depth_runs"]
    LOG.info("Contig %s: %s", contig["contig"], logs.fields(
        length_bp=contig["length"], circular=contig["circular"],
        median=contig["median"], p5=contig["p5"], p95=contig["p95"],
        low_depth_fraction=contig["low_depth_fraction"],
        uncovered_bp=sum(end - start + 1 for start, end in runs)))


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reads", type=Path, required=True)
    p.add_argument("--target-fasta", type=Path, required=True)
    p.add_argument("--bin-metadata", type=Path, required=True)
    p.add_argument("--coverage-json", type=Path, required=True,
                   help="COVERAGE_GATE's estimate and subsample fraction")
    p.add_argument("--min-aligned-bp", type=int, required=True)
    p.add_argument("--min-read-fraction", type=float, required=True,
                   help="keep a shorter alignment covering this much of "
                        "its read")
    p.add_argument("--min-identity", type=float, required=True,
                   help="percent, matches / alignment block length")
    p.add_argument("--circular-overhang-bp", type=int, required=True)
    p.add_argument("--low-depth", type=float, required=True)
    p.add_argument("--windows", type=int, required=True)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--out-json", type=Path, required=True)
    logs.add_arguments(p)
    args = p.parse_args()
    logs.configure("target_depth", args.sample_id, args.log_file)
    LOG.info("Started: %s", logs.fields(
        reads=args.reads, target_fasta=args.target_fasta,
        min_aligned_bp=args.min_aligned_bp,
        min_read_fraction=args.min_read_fraction,
        min_identity=args.min_identity,
        circular_overhang_bp=args.circular_overhang_bp,
        low_depth=args.low_depth, windows=args.windows))

    records = [r for r in read_fasta(args.target_fasta) if r[1]]
    circular = circular_contig_ids(
        [contig_id_of(header) for header, _ in records],
        json.loads(args.bin_metadata.read_text()))
    gate = json.loads(args.coverage_json.read_text())

    LOG.info(
        "Read %d target contig(s), %d circular", len(records), len(circular))

    contigs = []
    all_depth = []
    if records:
        mapped = extend_circular(
            records, circular, args.circular_overhang_bp)
        with tempfile.TemporaryDirectory() as tmp:
            reference = Path(tmp) / "target.fasta"
            paf = Path(tmp) / "reads.paf"
            write_fasta(reference, mapped)
            run_minimap2(reference, args.reads, args.threads, paf)
            total = 0
            kept = []
            with open(paf) as fh:
                for line in fh:
                    total += 1
                    aln = parse_paf_line(line)
                    if passes_filters(
                        aln, args.min_aligned_bp, args.min_read_fraction,
                        args.min_identity,
                    ):
                        kept.append(aln)
        LOG.info(
            "Kept %d of %d alignment(s) after filtering", len(kept), total)
        spans = target_spans(kept)
        for (header, seq), (_, mapped_seq) in zip(records, mapped):
            contig_id = contig_id_of(header)
            depth = position_depth(
                spans.get(contig_id, []), len(seq), len(mapped_seq))
            contigs.append(summarise_contig(
                contig_id, depth, contig_id in circular, args.low_depth,
                args.windows))
            log_contig(contigs[-1])
            all_depth.extend(depth)

    sample_median = statistics.median(all_depth) if all_depth else None
    gate_estimate = gate.get("post_subsample_cov")
    status = STATUS_OK if contigs else STATUS_NO_TARGET
    ratio = gate_ratio(gate_estimate, sample_median)
    args.out_json.write_text(json.dumps({
        "$schema": SCHEMA,
        "status": status,
        "contigs": contigs,
        "sample_median": sample_median,
        "gate_estimate": gate_estimate,
        "gate_estimate_ratio": ratio,
        "subsample_fraction": gate.get("fraction"),
        "low_depth_threshold": args.low_depth,
        "filters": {
            "min_aligned_bp": args.min_aligned_bp,
            "min_read_fraction": args.min_read_fraction,
            "min_identity": args.min_identity,
            "primary_only": True,
            "circular_overhang_bp": args.circular_overhang_bp,
        },
    }) + "\n")
    LOG.info("Finished: %s", logs.fields(
        status=status, sample_median=sample_median,
        gate_estimate=gate_estimate, gate_estimate_ratio=ratio))
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
