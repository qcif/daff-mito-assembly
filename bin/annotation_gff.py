"""Shared parser for the merged annotation GFF — task 40.

Both halves of the confidence-scoring pipeline (``translate_annotation
_cds.py`` and ``annotation_scores.py``) need to enumerate exactly the
same set of CDS features from ``ANNOTATE``'s (C8) merged GFF, so they
agree on one definition of "one feature" regardless of provenance.
``bin/`` is staged onto the container PATH as a directory; both
scripts import this as a sibling module — the mechanism
``intervals.py`` already establishes (CONSTITUTION rule 19).

A rescued (MITOS2-provenance) feature's mRNA line carries an explicit
``Name=`` attribute (the canonical gene symbol — see
``annotate_summary.build_rescued_feature``). A miniprot winner's line
is copied verbatim from ``cds.gff`` (task 39 §3) and carries no
``Name=``, only ``Target=<protein_id> ...``; its gene symbol is
derived the same way ``annotate_summary.parse_cds_gff`` derives it.
"""

import re

from src import logs

ANTICODON_RE = re.compile(r"\(.*?\)")
FRAGMENT_SUFFIX_RE = re.compile(r"_\d+$")


def normalise_gene_symbol(raw: str) -> str:
    """Fold a gene symbol for cross-source comparison: uppercase,
    strip a MITOS2 anticodon parenthetical (``trnF(gaa)`` ->
    ``TRNF``), strip a MITOS2 fragment-index suffix (``atp8_0`` ->
    ``ATP8``; anchored to a trailing ``_<digits>`` so ``nad4l`` is
    untouched), strip an ``MT-`` locus prefix, drop
    spaces/dashes/underscores. The raw name in GFF attributes is left
    untouched; only comparison uses this folded form."""
    s = ANTICODON_RE.sub("", raw)
    s = FRAGMENT_SUFFIX_RE.sub("", s).upper()
    if s.startswith("MT-"):
        s = s[3:]
    return re.sub(r"[\s_-]", "", s)


def build_alias_index(gene_set: dict) -> dict:
    """normalised alias -> canonical protein_coding gene name."""
    index = {}
    aliases = gene_set.get("protein_coding_aliases", {})
    for canonical in gene_set["protein_coding"]:
        index[normalise_gene_symbol(canonical)] = canonical
        for alias in aliases.get(canonical, []):
            index[normalise_gene_symbol(alias)] = canonical
    return index


def canonicalise(raw: str, alias_index: dict) -> str:
    """Fold `raw` to its gene-sets canonical symbol where a mapping
    exists (so ``cob`` and ``CYTB`` compare equal), else fall back to
    the plain normalised form."""
    normalised = normalise_gene_symbol(raw)
    return alias_index.get(normalised, normalised)


def parse_attrs(field: str) -> dict:
    attrs = {}
    for kv in field.strip().split(";"):
        if not kv or "=" not in kv:
            continue
        key, value = kv.split("=", 1)
        attrs[key] = value
    return attrs


def gene_symbol(attrs: dict) -> str:
    if "Name" in attrs:
        return attrs["Name"]
    target = attrs.get("Target", "").split()
    return target[0].rsplit("_", 1)[-1] if target else ""


def parse_annotation_gff(path, report_skipped: bool = True) -> list:
    """Parse mRNA + CDS rows into one record per CDS feature.
    ``identity`` is miniprot's ``Identity=``, ``None`` on a feature
    without one (a rescued MITOS2 call).

    Malformed lines are skipped with a warning, not fatal (CONSTITUTION
    principle 8). ``report_skipped=False`` leaves out the warnings, for
    a caller that reads the same file again.
    """
    features = {}
    mrna_lines = {}
    skipped = logs.SkippedRecords(
        path, limit=logs.SKIP_LIMIT if report_skipped else 0)
    with open(path) as fh:
        for line_no, raw_line in enumerate(fh, 1):
            line = raw_line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 9:
                skipped.add(line_no, (
                    f"expected 9 columns, got {len(fields)}; a gene or exon "
                    "may be lost"))
                continue
            seqid, source, ftype, start, end, _score, strand, \
                _phase, attr = fields
            attrs = parse_attrs(attr)
            if ftype == "mRNA":
                fid = attrs.get("ID")
                if not fid:
                    skipped.add(
                        line_no, "mRNA row has no ID; the gene is lost")
                    continue
                try:
                    identity = attrs.get("Identity")
                    features[fid] = {
                        "id": fid,
                        "gene": gene_symbol(attrs),
                        "seqid": seqid,
                        "source": source,
                        "strand": strand,
                        "start": int(start),
                        "end": int(end),
                        "identity": (
                            float(identity) if identity is not None
                            else None),
                        "cds": [],
                    }
                except ValueError as exc:
                    skipped.add(
                        line_no, f"mRNA {fid}: {exc}; the gene is lost")
                    continue
                mrna_lines[fid] = line_no
            elif ftype == "CDS":
                parent = attrs.get("Parent")
                if parent not in features:
                    skipped.add(line_no, (
                        f"CDS row has no usable parent mRNA ({parent}); the "
                        "exon is lost"))
                else:
                    try:
                        features[parent]["cds"].append(
                            (int(start), int(end)))
                    except ValueError as exc:
                        skipped.add(line_no, (
                            f"CDS of {parent}: {exc}; the exon is lost"))
    for fid, feature in features.items():
        if not feature["cds"]:
            skipped.add(mrna_lines[fid], (
                f"mRNA {fid} ({feature['gene']}) has no usable CDS row; the "
                "gene is lost"))
    if report_skipped:
        skipped.finish()
    return [f for f in features.values() if f["cds"]]


# ── Locus clustering (C5 + C8) ──────────────────────────────────────

def exons_overlap(exons_a: list, exons_b: list) -> bool:
    """True when any exon of A overlaps any exon of B. Exons are
    inclusive (start, end) GFF pairs."""
    return any(
        s1 <= e2 and s2 <= e1
        for s1, e1 in exons_a for s2, e2 in exons_b
    )


def _winner_key(rec: dict) -> tuple:
    """Highest identity wins; ties go to the leftmost, then the lowest
    ID, so the choice does not depend on input order."""
    return (
        -rec["identity"], rec["start"], rec["end"],
        rec.get("mrna_id", ""),
    )


def exon_components(recs: list, key: str = "cds") -> list:
    """Connected components of ``exons_overlap`` over same-strand
    records on one contig, found by sweeping the sorted exons: records
    whose exons fall in one merged run are joined. ``key`` names the
    field holding each record's (start, end) exon pairs."""
    parent = list(range(len(recs)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    exons = sorted(
        (s, e, i) for i, rec in enumerate(recs) for s, e in rec[key])
    run_end = None
    run_owner = None
    for start, end, i in exons:
        if run_end is not None and start <= run_end:
            parent[find(i)] = find(run_owner)
            run_end = max(run_end, end)
        else:
            run_end, run_owner = end, i

    components = {}
    for i, rec in enumerate(recs):
        components.setdefault(find(i), []).append(rec)
    return list(components.values())


def cluster_loci(records: list, gene_key) -> dict:
    """Collapse redundant panel hits into one winner per gene locus.

    Hits share a locus when they have the same gene (per ``gene_key``),
    contig and strand and an exon of one overlaps an exon of the other,
    transitively. A hit lying in another's intron is a separate locus,
    as is the same gene elsewhere (an inverted-repeat copy). A winner
    whose exons overlap a better winner of the same gene on the
    opposite strand is dropped as an antisense artifact. Each
    record needs ``gene``, ``seqid``, ``strand``, ``cds`` (exon pairs)
    and ``identity``; ``start`` and ``end`` are set on it. Returns
    {gene: [winner, ...]}.
    """
    groups = {}
    for rec in records:
        rec["start"] = min(s for s, _e in rec["cds"])
        rec["end"] = max(e for _s, e in rec["cds"])
        key = (gene_key(rec), rec["seqid"], rec["strand"])
        groups.setdefault(key, []).append(rec)

    winners_by_gene = {}
    for (gene, _seqid, _strand), recs in groups.items():
        winners_by_gene.setdefault(gene, []).extend(
            min(component, key=_winner_key)
            for component in exon_components(recs)
        )
    for gene, winners in winners_by_gene.items():
        kept = _drop_opposite_strand(winners)
        kept.sort(key=lambda r: (r["seqid"], r["start"], r["end"]))
        winners_by_gene[gene] = kept
    return winners_by_gene


def split_single_copy(winners_by_gene: dict) -> tuple:
    """Keep one locus per gene on a single-copy genome.

    The best winner of each gene (by ``_winner_key``, across contigs)
    is the primary; every other winner is a secondary. Returns
    ``(primaries_by_gene, secondaries)``: ``primaries_by_gene`` has the
    shape ``cluster_loci`` returns, and ``secondaries`` is a list of
    ``(gene, secondary, primary)`` sorted by gene and position.
    """
    primaries_by_gene = {}
    secondaries = []
    for gene, winners in winners_by_gene.items():
        ranked = sorted(winners, key=_winner_key)
        primary = ranked[0]
        primaries_by_gene[gene] = [primary]
        secondaries.extend((gene, rec, primary) for rec in ranked[1:])
    secondaries.sort(key=lambda s: (
        s[0], s[1]["seqid"], s[1]["start"], s[1]["end"]))
    return primaries_by_gene, secondaries


def _drop_opposite_strand(winners: list) -> list:
    """Drop winners whose exons overlap a better winner of the same
    gene on the opposite strand of the same contig. Winners are taken
    best first, so chains resolve the same way whatever the input
    order."""
    kept = []
    for rec in sorted(winners, key=_winner_key):
        if not any(
            k["seqid"] == rec["seqid"]
            and k["strand"] != rec["strand"]
            and exons_overlap(k["cds"], rec["cds"])
            for k in kept
        ):
            kept.append(rec)
    return kept
