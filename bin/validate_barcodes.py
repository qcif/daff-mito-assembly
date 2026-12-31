#!/usr/bin/env python3
"""EXTRACT_BARCODES (C5) — spec §2 stage 13, §2.2 C5, §3.3.

Subsets ``MINIPROT_CDS``'s ``cds.gff`` to the loci named in the locus
panel (``assets/loci.json``), then validates each candidate: length,
ORF integrity under the target-appropriate NCBI genetic-code table
(clade trial on ``animal_mt``), internal stop codons, and a
protein-identity floor.

Never re-aligns: every emitted barcode's coordinates are either copied
verbatim from its ``cds.gff`` source row(s) (``pass``), or a
verbatim, contiguous sub-span of that row shipped as a labelled
``partial`` (task 51 — a strongly-supported locus that fails only on a
short, isolated internal stop is trimmed to its longest stop-free
stretch rather than dropped outright, per CONSTITUTION principle 7).
That trim only ever narrows the emitted span; it never changes a base,
never touches a passing locus, and is recorded in full in
``validation.tsv`` and ``coords.gff`` (principle 18). The ORF check
otherwise never changes what gets extracted or emitted, only how it is
validated.

The comprehensive protein panel carries several representative protein
sequences per gene (task 29), so more than one ``cds.gff`` feature
commonly maps to the same genomic locus. Features are clustered by
gene symbol and genomic overlap; the highest-identity feature in each
cluster is the locus's candidate. Non-overlapping clusters for the
same gene are genuine distinct loci (e.g. a plastid gene inside the
inverted repeat) and are never collapsed, unless the target is
single-copy (``--single-copy``): then only the best locus per gene is a
candidate, the same primary ``ANNOTATE`` (C8) annotates, so a barcode
is always cut from an annotated feature.

**CIGAR-aware translation.** A real ONT-derived assembly routinely
carries a single-base indel error somewhere inside an otherwise
correct gene (miniprot flags this as ``Frameshift=N``) — this is the
dominant case in practice, not an edge case (task 30 outcomes). Plain
``--gff`` output already carries the extended CIGAR miniprot used for
each hit, in a ``##PAF`` comment line immediately preceding the hit's
``mRNA`` row (``cg:Z:`` tag; op semantics: miniprot(1) manpage —
``nM``/``nD`` advance n*3 genome nt in-frame, ``nI`` consumes protein
residues only, ``nF``/``nG``/``nN``/``nU``/``nV`` mark a frameshift or
intron of n genome nt that cannot be losslessly assigned to a codon).
Translation is segmented at those breakpoints so one bad base doesn't
corrupt the reading frame for the rest of the gene — the emitted
nucleotide sequence is untouched either way; only the pass/partial/fail
verdict and chosen genetic-code table use the CIGAR. A candidate with
no usable CIGAR (e.g. a hand-built GFF without ``##PAF`` context)
falls back to whole-sequence translation.

An emitted barcode whose length is not a whole number of codons is
flagged (``frame_ok`` / ``frame_warning`` in ``validation.tsv``,
``frame_ok`` in ``coords.gff``) because it likely carries an
uncorrected indel. The flag never changes status, coordinates or
sequence.

**Primer-defined loci.** A non-coding barcode (e.g. the ``trnH-psbA``
spacer) is declared in the panel with a primer pair and extracted by
in-silico PCR (``insilico_pcr.py``) instead of from ``cds.gff``. It keeps
its gene's name, and ``region`` / ``method`` say what the sequence is.
The CDS checks above do not apply and read ``not_applicable``; the primer
positions and mismatches are the audit trail. If extraction fails the
locus is reported as not recovered, never replaced by the gene's CDS.

Exits 0 whatever was recovered (CONSTITUTION rule 8) — a sample with no
recoverable barcode is a ``not_found`` result per locus, not a pipeline
error. A malformed locus panel is an error.
"""

import argparse
import csv
import json
import logging
import re
import sys
from pathlib import Path

from annotation_gff import (
    build_alias_index,
    canonicalise,
    cluster_loci,
    split_single_copy,
)
from Bio import SeqIO
from Bio.Seq import Seq
from insilico_pcr import (
    REASON_NOT_PAIRED,
    REASON_SITE_NOT_FOUND,
    amplify_with_fallbacks,
)
from locus_panel import METHOD_PRIMERS, load_panel, primer_sets
from rotate_target import is_circular
from src import logs

LOG = logging.getLogger(__name__)

# miniprot(1) manpage cg:Z op vocabulary. M/D advance the genome in
# whole codons (frame-safe); F/G/N/U/V advance it by an amount that
# cannot be assigned to a codon without fabricating bases, so they are
# treated as block breaks; I consumes no genome bases.
CIGAR_OP_RE = re.compile(r'(\d+)([MIDFGNUV])')
FRAME_SAFE_OPS = ('M', 'D')
BLOCK_BREAK_OPS = ('F', 'G', 'N', 'U', 'V')

REASON_NOT_FOUND = 'not_found'
REASON_INVALID_LENGTH = 'invalid_length'
REASON_IDENTITY_BELOW_FLOOR = 'identity_below_floor'
REASON_INTERNAL_STOP = 'internal_stop_codon'

# frame_warning value for an emitted barcode that is not a whole number
# of codons. A warning only: it never changes the locus's status.
FRAME_WARNING_LENGTH = 'length_not_multiple_of_3'
CODON_NT = 3

STATUS_PASS = 'pass'
STATUS_PARTIAL = 'partial'
STATUS_FAIL = 'fail'
STATUS_NOT_FOUND = 'not_found'

# Taxodactyl's own accepted-partial floor (confirmed with the user,
# 2026-09-29) — the *consumer's* hard minimum, not a target. This
# workflow's own --partial-min-nt default (nextflow.config) is set well
# above it on purpose, so this constant only ever rejects a config
# value that would ship a barcode the consumer will refuse (task 51
# §3.4, rule 18).
TAXODACTYL_MIN_PARTIAL_NT = 20

# Value of a column that has no meaning for a locus's extraction method.
NOT_APPLICABLE = 'not_applicable'

# bin_metadata.json target_source for a whole plastome built by C4. It is
# circular although none of its source contigs need be.
TARGET_SOURCE_C4_PATH1 = 'c4_plastid_path1'

PRIMER_COLUMNS = [
    'gene_overlap',
    'forward_primer', 'forward_start', 'forward_end', 'forward_mismatches',
    'reverse_primer', 'reverse_start', 'reverse_end', 'reverse_mismatches',
    'weaker_products_ignored', 'forward_primer_seq', 'reverse_primer_seq',
]
CDS_ONLY_COLUMNS = [
    'identity', 'genetic_code', 'source_start', 'source_end',
    'source_length_nt', 'n_internal_stops', 'frame_ok', 'frame_warning',
    'reference_coverage',
]

TSV_COLUMNS = [
    'gene', 'status', 'reason', 'seqid', 'start', 'end', 'strand',
    'identity', 'genetic_code', 'length_nt',
    'source_start', 'source_end', 'source_length_nt', 'n_internal_stops',
    'frame_ok', 'frame_warning', 'region', 'method', *PRIMER_COLUMNS,
    'reference_coverage',
]


def parse_attrs(field: str) -> dict:
    attrs = {}
    for kv in field.strip().split(';'):
        if not kv or '=' not in kv:
            continue
        key, value = kv.split('=', 1)
        attrs[key] = value
    return attrs


def cigar_tag(paf_line: str):
    """Pull the cg:Z: extended-CIGAR tag out of a ##PAF comment line,
    or None if the line carries no such tag."""
    for field in paf_line.split('\t'):
        if field.startswith('cg:Z:'):
            return field[len('cg:Z:'):]
    return None


def paf_coverage(paf_line: str):
    """Fraction of the reference protein that a ##PAF hit spans, or None
    if the line does not give it."""
    try:
        length, start, end = map(int, paf_line.split('\t')[2:5])
        return round((end - start) / length, 3)
    except (ValueError, ZeroDivisionError):
        return None


def parse_gff(path: Path) -> list:
    """Parse mRNA + CDS rows into one record per miniprot hit.

    Each hit's ##PAF comment line (emitted by plain --gff, no --aln
    needed) immediately precedes its mRNA row and carries the cg:Z
    CIGAR for that hit — captured here so validate_orf can translate
    around frameshift breakpoints instead of naively end-to-end.

    Malformed lines are skipped with a warning; the rest of the file
    is still processed (spec principle 8 — never abort on bad input).
    """
    mrna = {}
    mrna_lines = {}
    skipped = logs.SkippedRecords(path)
    pending_cigar = None
    pending_coverage = None
    with open(path) as fh:
        for line_no, raw_line in enumerate(fh, 1):
            line = raw_line.rstrip('\n')
            if line.startswith('##PAF'):
                pending_cigar = cigar_tag(line)
                pending_coverage = paf_coverage(line)
                continue
            if not line or line.startswith('#'):
                continue
            try:
                fields = line.split('\t')
                seqid, _src, ftype, start, end, _score, strand, \
                    _phase, attr_field = fields
                start, end = int(start), int(end)
                attrs = parse_attrs(attr_field)
                if ftype == 'mRNA':
                    target = attrs['Target'].split()
                    protein_id = target[0]
                    gene = protein_id.rsplit('_', 1)[-1]
                    mrna[attrs['ID']] = {
                        'mrna_id': attrs['ID'],
                        'seqid': seqid,
                        'strand': strand,
                        'gene': gene,
                        'protein_id': protein_id,
                        'identity': float(attrs.get('Identity', 0.0)),
                        'cigar': pending_cigar,
                        'reference_coverage': pending_coverage,
                        'cds': [],
                        'cds_lines': [],
                    }
                    mrna_lines[attrs['ID']] = line_no
                    pending_cigar = None
                    pending_coverage = None
                elif ftype == 'CDS':
                    parent = attrs['Parent']
                    if parent not in mrna:
                        skipped.add(line_no, (
                            f'CDS row has no usable parent mRNA ({parent}); '
                            'the exon is lost'))
                        continue
                    mrna[parent]['cds'].append((start, end))
                    mrna[parent]['cds_lines'].append(line)
            except (ValueError, KeyError, IndexError) as exc:
                skipped.add(line_no, (
                    f'{type(exc).__name__}: {exc}; a gene or exon may be '
                    'lost'))
    for mrna_id, rec in mrna.items():
        if not rec['cds']:
            skipped.add(mrna_lines[mrna_id], (
                f"mRNA {mrna_id} ({rec['gene']}) has no usable CDS row; the "
                'hit is lost'))
    skipped.finish()
    return [rec for rec in mrna.values() if rec['cds']]


def cluster_by_locus(
    records: list, alias_index: dict, single_copy: bool = False,
) -> dict:
    """One highest-identity winner per gene locus (see
    ``annotation_gff.cluster_loci``), keyed on the canonical gene
    symbol. On a single-copy target only each gene's primary locus is
    kept (``annotation_gff.split_single_copy``)."""
    winners_by_gene = cluster_loci(
        records, lambda r: canonicalise(r['gene'], alias_index))
    if single_copy:
        winners_by_gene, _secondaries = split_single_copy(winners_by_gene)
    return winners_by_gene


def extract_cds_seq(sequences: dict, feature: dict):
    """Splice the feature's CDS exons out of the target contig,
    respecting strand. Coordinates are 1-based inclusive (GFF)."""
    contig = sequences[feature['seqid']]
    ordered = sorted(
        feature['cds'], key=lambda iv: iv[0],
        reverse=(feature['strand'] == '-'),
    )
    parts = []
    for start, end in ordered:
        frag = contig[start - 1:end]
        if feature['strand'] == '-':
            frag = frag.reverse_complement()
        parts.append(frag)
    seq = parts[0]
    for part in parts[1:]:
        seq += part
    return seq


def codon_blocks_with_offsets(seq: str, cigar: str) -> list:
    """Like ``codon_blocks``, but each block also carries the offset
    (into ``seq``) of its first base — needed to map a trimmed segment
    (§3.2) back to genome coordinates. The two functions share one
    walk so there is exactly one definition of a codon boundary
    (CONSTITUTION rule 19); ``codon_blocks`` is a thin view over this.
    """
    blocks = []
    current = ''
    current_offset = None
    cursor = 0
    for n_str, op in CIGAR_OP_RE.findall(cigar):
        n = int(n_str)
        if op in FRAME_SAFE_OPS:
            if current_offset is None:
                current_offset = cursor
            current += seq[cursor:cursor + n * 3]
            cursor += n * 3
        elif op == 'I':
            continue
        else:  # BLOCK_BREAK_OPS: frameshift or intron — drop, break
            if current:
                blocks.append((current_offset, current))
                current = ''
                current_offset = None
            cursor += n
    remainder = seq[cursor:]
    if remainder and len(remainder) % 3 == 0:
        if current_offset is None:
            current_offset = cursor
        current += remainder
    if current:
        blocks.append((current_offset, current))
    return blocks


def codon_blocks(seq: str, cigar: str) -> list:
    """Split ``seq`` into frame-safe runs of whole codons, using the
    hit's cg:Z CIGAR to skip over frameshift/intron breakpoints that
    can't be assigned to a codon without inventing bases.

    ``seq`` is assumed to already be oriented 5'->3' (i.e. the CIGAR,
    which walks the alignment in that direction, can be applied
    front-to-back). Any trailing bases past the CIGAR's own span
    (typically a stop codon, appended to the alignment but not itself
    part of a protein residue) are folded into the last block when
    they form a whole codon.
    """
    return [block for _offset, block in codon_blocks_with_offsets(seq, cigar)]


def build_blocks(seq: str, cigar) -> list:
    """Codon blocks with offsets (§3.2), from a CIGAR when there is
    one, otherwise the whole sequence truncated to a full number of
    codons starting at offset 0."""
    if cigar:
        return codon_blocks_with_offsets(seq, cigar)
    trunc = seq[:len(seq) - len(seq) % 3]
    return [(0, trunc)] if trunc else []


def block_has_internal_stop(block: str, table: int, is_last: bool) -> bool:
    protein = str(Seq(block).translate(table=table, to_stop=False))
    if is_last and protein.endswith('*'):
        protein = protein[:-1]
    return '*' in protein


def find_orf_segments(blocks: list, table: int):
    """Split the translation of ``blocks`` under ``table`` at every
    internal stop codon. Frameshift/intron breaks between blocks never
    end a segment (§3.2) — only a stop codon does, and its own three
    bases are excluded from both neighbouring segments. The normal
    terminal-stop allowance still applies: a stop as the final codon of
    the final block is not internal and stays inside the segment that
    reaches it.

    Returns ``(segments, n_internal_stops)``, where ``segments`` is a
    list of ``(start, end)`` exclusive-end spans in ``seq``-offset
    space, in 5'->3' order — so a tie-break on segment length that
    prefers the first one encountered is automatically the 5'-most
    (§3.2).
    """
    if not blocks:
        return [], 0
    segments = []
    n_stops = 0
    n_blocks = len(blocks)
    seg_start = blocks[0][0]
    for bi, (offset, block) in enumerate(blocks):
        is_last_block = bi == n_blocks - 1
        protein = str(Seq(block).translate(table=table, to_stop=False))
        n_codons = len(protein)
        for ci, aa in enumerate(protein):
            if aa != '*':
                continue
            is_terminal = is_last_block and ci == n_codons - 1
            if is_terminal:
                continue
            n_stops += 1
            codon_start = offset + ci * 3
            segments.append((seg_start, codon_start))
            seg_start = codon_start + 3
    # The terminal codon of the last block is never itself treated as
    # a stop-triggering reset point (see the ``continue`` above), so
    # at least it always remains open past the last reset — this final
    # segment is never empty.
    block_end = blocks[-1][0] + len(blocks[-1][1])
    segments.append((seg_start, block_end))
    return segments, n_stops


def spliced_exon_offsets(feature: dict) -> list:
    """The same exon ordering ``extract_cds_seq`` splices in (ascending
    start, reversed on minus strand), annotated with each exon's
    ``seq``-offset span alongside its own genome coordinates."""
    ordered = sorted(
        feature['cds'], key=lambda iv: iv[0],
        reverse=(feature['strand'] == '-'),
    )
    offsets = []
    cursor = 0
    for start, end in ordered:
        length = end - start + 1
        offsets.append((cursor, cursor + length, start, end))
        cursor += length
    return offsets


def map_segment_to_genome(feature: dict, seg_start: int, seg_end: int):
    """Map a ``[seg_start, seg_end)`` span of the spliced CDS sequence
    back to 1-based inclusive genome coordinates. Returns ``None`` if
    the span would cross a CDS exon junction — a multi-exon partial is
    not built (§3.2); the caller fails the locus instead of guessing a
    spliced sub-range."""
    for off_start, off_end, exon_start, exon_end in \
            spliced_exon_offsets(feature):
        if seg_start >= off_start and seg_end <= off_end:
            local_start = seg_start - off_start
            local_end = seg_end - off_start
            if feature['strand'] == '-':
                return exon_end - local_end + 1, exon_end - local_start
            return exon_start + local_start, exon_start + local_end - 1
    return None


def validate_orf(
    seq, cigar, tables: list, min_identity: float, identity: float,
    feature: dict = None, partial_min_nt: int = 0,
):
    """Length, identity-floor and ORF/internal-stop checks, in that
    order (§3.1 — length and identity failures are never rescued).
    Returns a dict:

        status              'pass' | 'partial' | 'fail'
        reason               None, or one of the REASON_* constants
        table                chosen genetic-code table, or None
        n_internal_stops     int, or None where the TSV leaves it blank
        segment              (start, end) emitted span in seq-offset
                              space (whole sequence for 'pass')
        genome_span          (start, end) 1-based inclusive emitted
                              genome coordinates for 'partial'; None
                              otherwise (pass/fail reuse the feature's
                              own start/end untouched)

    With a usable CIGAR, translation is segmented at frameshift/intron
    breakpoints (find_orf_segments) so a single-base indel — the
    dominant real-world failure mode on ONT-derived assemblies (task 30
    outcomes) — doesn't corrupt the reading frame for the rest of the
    gene. Without one (e.g. a hand-built cds.gff with no ##PAF
    context), falls back to translating the whole sequence truncated
    to a whole number of codons.

    When every configured table has an internal stop and
    ``partial_min_nt`` is nonzero, the table+segment giving the longest
    stop-free stretch is used to ship a labelled ``partial`` instead of
    failing outright, provided that stretch is at least
    ``partial_min_nt`` and maps cleanly to a single CDS exon (task 51).
    """
    empty_result = {
        'status': STATUS_FAIL, 'reason': None, 'table': None,
        'n_internal_stops': None, 'segment': None, 'genome_span': None,
    }
    if len(seq) == 0:
        return {**empty_result, 'reason': REASON_INVALID_LENGTH}
    if identity * 100 < min_identity:
        return {**empty_result, 'reason': REASON_IDENTITY_BELOW_FLOOR}

    blocks = build_blocks(str(seq), cigar)
    if not blocks:
        return {**empty_result, 'reason': REASON_INVALID_LENGTH}

    for table in tables:
        _segments, n_stops = find_orf_segments(blocks, table)
        if n_stops == 0:
            return {
                'status': STATUS_PASS, 'reason': None, 'table': table,
                'n_internal_stops': 0, 'segment': (0, len(seq)),
                'genome_span': None,
            }

    # Every table has at least one internal stop. n_internal_stops on
    # a plain fail is always counted under the first configured table
    # (§3.4), independent of which table the rescue attempt below ends
    # up preferring.
    _, first_table_stops = find_orf_segments(blocks, tables[0])

    if partial_min_nt > 0 and feature is not None:
        # tables (a required CLI arg) and blocks (checked above) are
        # both non-empty, and find_orf_segments always yields at least
        # one segment for non-empty blocks, so a best candidate always
        # exists after this loop.
        best = None  # (table, (start, end), n_stops)
        for table in tables:
            segments, n_stops = find_orf_segments(blocks, table)
            candidate = max(segments, key=lambda s: s[1] - s[0])
            candidate_len = candidate[1] - candidate[0]
            if best is None or candidate_len > best[1][1] - best[1][0]:
                best = (table, candidate, n_stops)
        table, segment, n_stops = best
        if segment[1] - segment[0] >= partial_min_nt:
            genome_span = map_segment_to_genome(feature, *segment)
            # genome_span is None only if the segment would cross a
            # CDS exon junction — don't guess a spliced sub-range,
            # fail below instead (§3.2).
            if genome_span is not None:
                return {
                    'status': STATUS_PARTIAL,
                    'reason': REASON_INTERNAL_STOP,
                    'table': table, 'n_internal_stops': n_stops,
                    'segment': segment, 'genome_span': genome_span,
                }

    return {
        **empty_result,
        'reason': REASON_INTERNAL_STOP,
        'n_internal_stops': first_table_stops,
    }


def frame_flag(length_nt: int) -> str:
    """'true' when an emitted barcode is a whole number of codons, else
    'false' (the assembly likely carries an uncorrected indel)."""
    return 'true' if length_nt % CODON_NT == 0 else 'false'


def tsv_row(
    locus, status, reason='', feature=None, table=None, length_nt='',
    start=None, end=None, source_start='', source_end='',
    source_length_nt='', n_internal_stops='', frame_ok='',
):
    row = {col: '' for col in TSV_COLUMNS}
    row.update({col: NOT_APPLICABLE for col in PRIMER_COLUMNS})
    row['gene'] = locus['gene']
    row['region'] = locus['region']
    row['method'] = locus['method']
    row['status'] = status
    row['reason'] = reason
    row['genetic_code'] = table if table is not None else ''
    row['length_nt'] = length_nt
    row['source_start'] = source_start
    row['source_end'] = source_end
    row['source_length_nt'] = source_length_nt
    row['n_internal_stops'] = (
        n_internal_stops if n_internal_stops is not None else '')
    row['frame_ok'] = frame_ok
    row['frame_warning'] = (
        FRAME_WARNING_LENGTH if frame_ok == 'false' else '')
    if feature is not None:
        row['seqid'] = feature['seqid']
        row['strand'] = feature['strand']
        row['identity'] = feature['identity']
        coverage = feature['reference_coverage']
        row['reference_coverage'] = '' if coverage is None else coverage
        row['start'] = feature['start'] if start is None else start
        row['end'] = feature['end'] if end is None else end
    return row


def build_partial_coords_line(feature: dict, start: int, end: int) -> str:
    """One derived GFF line for a partial's emitted span, alongside the
    source cds.gff row(s) reproduced verbatim (§3.4) — links back to
    the source mRNA feature and marks itself as a trim, never silent
    (CONSTITUTION rule 18)."""
    attrs = (
        f"Parent={feature['mrna_id']};partial=true;"
        f"trim_reason={REASON_INTERNAL_STOP};"
        f"frame_ok={frame_flag(end - start + 1)}"
    )
    return (
        f"{feature['seqid']}\tvalidate_barcodes\tCDS\t{start}\t{end}\t"
        f".\t{feature['strand']}\t.\t{attrs}"
    )


def circular_contigs(sequences: dict, bin_metadata: dict) -> set:
    """IDs of the target contigs whose two ends join."""
    if bin_metadata.get('target_source') == TARGET_SOURCE_C4_PATH1:
        return set(sequences)
    return {
        contig['contig_id'] for contig in bin_metadata.get('contigs') or []
        if is_circular(contig)
    }


def overlaps_gene(product: dict, features: list, contig_len: int) -> bool:
    """Whether a primer product, with its primer sites, overlaps one of
    the gene's annotated features. The primer sites sit inside the
    flanking genes, so a real product always does."""
    sites = (product['forward'], product['reverse'])
    return any(
        feature['seqid'] == product['seqid']
        and start <= feature['end'] + shift
        and end >= feature['start'] + shift
        for feature in features
        for start, end, _mismatches in sites
        for shift in (0, contig_len)
    )


def primer_tsv_row(
    locus: dict, status: str, reason, best: dict, product: dict = None,
    gene_overlap: str = '', n_weaker: int = 0,
) -> dict:
    """validation.tsv row for a primer-defined locus. Without a product,
    the mismatch columns hold the closest site seen for each primer."""
    row = {col: '' for col in TSV_COLUMNS}
    row.update({col: NOT_APPLICABLE for col in CDS_ONLY_COLUMNS})
    row.update({
        'gene': locus['gene'], 'status': status, 'reason': reason or '',
        'region': locus['region'], 'method': locus['method'],
        'gene_overlap': gene_overlap, 'weaker_products_ignored': n_weaker,
    })
    for name in ('forward', 'reverse'):
        row[f'{name}_primer'] = locus[name]['name']
        row[f'{name}_primer_seq'] = locus[name]['seq']
        if product is None:
            fewest = best[name]
            row[f'{name}_mismatches'] = '' if fewest is None else fewest
        else:
            (row[f'{name}_start'], row[f'{name}_end'],
             row[f'{name}_mismatches']) = product[name]
    if product is not None:
        row.update({
            'seqid': product['seqid'], 'start': product['start'],
            'end': product['end'], 'strand': product['strand'],
            'length_nt': product['length'],
        })
    return row


def primer_coords_lines(locus: dict, product: dict, copy: int) -> list:
    """GFF rows for a primer product and its two primer sites."""
    parent = f"{locus['gene']}_product_{copy}"
    region = locus['region'].replace(' ', '_')

    def line(ftype, start, end, strand, attrs):
        return (
            f"{product['seqid']}\tvalidate_barcodes\t{ftype}\t{start}\t"
            f'{end}\t.\t{strand}\t.\t{attrs}')

    opposite = '-' if product['strand'] == '+' else '+'
    lines = [line(
        'PCR_product', product['start'], product['end'], product['strand'],
        f"ID={parent};gene={locus['gene']};region={region};"
        f"method={locus['method']};primers_trimmed=true")]
    for name, strand in (
        ('forward', product['strand']), ('reverse', opposite),
    ):
        start, end, mismatches = product[name]
        lines.append(line(
            'primer_binding_site', start, end, strand,
            f"Parent={parent};Name={locus[name]['name']};"
            f'mismatches={mismatches}'))
    return lines


def extract_primer_locus(
    locus: dict, contigs: dict, circular_ids: set, gene_features,
) -> tuple:
    """``(tsv_rows, fasta_lines, coords_lines)`` for one primer-defined
    locus. ``gene_features`` is None when the locus is named after an RNA
    gene, which ``cds.gff`` cannot hold."""
    used, result = amplify_with_fallbacks(
        contigs, circular_ids, primer_sets(locus))
    if used is not locus:
        LOG.info(
            'Locus %s: %s/%s found nothing, using fallback primers %s/%s',
            locus['gene'], locus['forward']['name'],
            locus['reverse']['name'], used['forward']['name'],
            used['reverse']['name'])
        locus = {**locus, **used}
    reason = result['reason']
    best = result['best_mismatches']
    if reason in (REASON_SITE_NOT_FOUND, REASON_NOT_PAIRED):
        return [primer_tsv_row(locus, STATUS_NOT_FOUND, reason, best)], [], []

    tsv_rows, fasta_lines, coords_lines = [], [], []
    region = locus['region'].replace(' ', '_')
    for copy, product in enumerate(result['products'], 1):
        overlap = NOT_APPLICABLE
        if gene_features is not None:
            overlap = 'true' if overlaps_gene(
                product, gene_features,
                len(contigs[product['seqid']])) else 'false'
        tsv_rows.append(primer_tsv_row(
            locus, STATUS_FAIL if reason else STATUS_PASS, reason, best,
            product, overlap, result['n_weaker']))
        if reason:
            continue
        fasta_lines.extend([
            f">{locus['gene']}_{product['seqid']}_{product['start']}_"
            f"{product['end']} region={region} method={locus['method']}",
            product['sequence'],
        ])
        coords_lines.extend(primer_coords_lines(locus, product, copy))
    return tsv_rows, fasta_lines, coords_lines


def run(cds_gff: Path, target_fasta: Path, assembly_target: str,
        locus_panel: Path, gene_sets_path: Path, tables: list,
        min_identity: float, out_fasta: Path, out_coords: Path, out_tsv: Path,
        partial_min_nt: int = 0, single_copy: bool = False,
        bin_metadata: Path = None) -> None:
    loci = load_panel(locus_panel)[assembly_target]

    sequences = {
        rec.id: rec.seq for rec in SeqIO.parse(target_fasta, 'fasta')
    }
    gene_set = json.loads(gene_sets_path.read_text())['sets'][
        assembly_target]
    alias_index = build_alias_index(gene_set)
    records = parse_gff(cds_gff)
    winners_by_gene = cluster_by_locus(records, alias_index, single_copy)
    contigs = {seqid: str(seq) for seqid, seq in sequences.items()}
    circular_ids = circular_contigs(
        contigs, json.loads(bin_metadata.read_text()) if bin_metadata else {})

    tsv_rows = []
    fasta_lines = []
    coords_lines = []

    coding = {gene.upper() for gene in gene_set['protein_coding']}
    for locus in loci:
        gene = locus['gene']
        winners = winners_by_gene.get(canonicalise(gene, alias_index), [])
        if locus['method'] == METHOD_PRIMERS:
            rows, fasta, coords = extract_primer_locus(
                locus, contigs, circular_ids,
                winners if gene.upper() in coding else None)
            tsv_rows.extend(rows)
            fasta_lines.extend(fasta)
            coords_lines.extend(coords)
            continue
        if not winners:
            tsv_rows.append(
                tsv_row(locus, 'not_found', reason=REASON_NOT_FOUND))
            continue
        for feature in winners:
            seq = extract_cds_seq(sequences, feature)
            result = validate_orf(
                seq, feature['cigar'], tables, min_identity,
                feature['identity'], feature=feature,
                partial_min_nt=partial_min_nt)
            status = result['status']

            if status == STATUS_FAIL:
                tsv_rows.append(tsv_row(
                    locus, 'fail', reason=result['reason'],
                    feature=feature, length_nt=len(seq),
                    n_internal_stops=result['n_internal_stops']))
                continue

            if status == STATUS_PASS:
                frame_ok = frame_flag(len(seq))
                barcode_id = (
                    f"{gene}_{feature['seqid']}_"
                    f"{feature['start']}_{feature['end']}"
                )
                fasta_lines.append(f'>{barcode_id}')
                fasta_lines.append(str(seq))
                coords_lines.extend(
                    f'{line};frame_ok={frame_ok}'
                    for line in feature['cds_lines'])
                tsv_rows.append(tsv_row(
                    locus, 'pass', feature=feature, table=result['table'],
                    length_nt=len(seq), source_start=feature['start'],
                    source_end=feature['end'], source_length_nt=len(seq),
                    n_internal_stops=0, frame_ok=frame_ok))
                continue

            # status == STATUS_PARTIAL
            seg_start, seg_end = result['segment']
            g_start, g_end = result['genome_span']
            emitted_seq = seq[seg_start:seg_end]
            barcode_id = (
                f"{gene}_{feature['seqid']}_{g_start}_{g_end}"
            )
            fasta_lines.append(
                f'>{barcode_id} partial=internal_stop_trimmed '
                f"source={feature['start']}-{feature['end']}")
            fasta_lines.append(str(emitted_seq))
            coords_lines.extend(feature['cds_lines'])
            coords_lines.append(
                build_partial_coords_line(feature, g_start, g_end))
            tsv_rows.append(tsv_row(
                locus, 'partial', reason=result['reason'],
                feature=feature, table=result['table'],
                length_nt=len(emitted_seq), start=g_start, end=g_end,
                source_start=feature['start'], source_end=feature['end'],
                source_length_nt=len(seq),
                n_internal_stops=result['n_internal_stops'],
                frame_ok=frame_flag(len(emitted_seq))))

    out_fasta.write_text(
        '\n'.join(fasta_lines) + ('\n' if fasta_lines else ''))
    out_coords.write_text(
        '\n'.join(coords_lines) + ('\n' if coords_lines else ''))

    with open(out_tsv, 'w', newline='') as fh:
        writer = csv.DictWriter(
            fh, fieldnames=TSV_COLUMNS, delimiter='\t')
        writer.writeheader()
        writer.writerows(tsv_rows)
    log_loci(tsv_rows)


def log_loci(tsv_rows: list) -> None:
    """Log the outcome of every panel locus, then the totals."""
    totals = dict.fromkeys(
        (STATUS_PASS, STATUS_PARTIAL, STATUS_FAIL, STATUS_NOT_FOUND), 0)
    for row in tsv_rows:
        totals[row['status']] += 1
        details = {
            name: row[name] for name in (
                'reason', 'seqid', 'start', 'end', 'strand', 'identity',
                'genetic_code', 'length_nt', 'n_internal_stops')
            if row[name] not in ('', NOT_APPLICABLE)
        }
        LOG.info(
            'Locus %s: %s', row['gene'],
            logs.fields(status=row['status'], **details))
        if row['weaker_products_ignored'] not in ('', NOT_APPLICABLE, 0):
            LOG.info(
                'Locus %s: %s weaker primer match(es) ignored',
                row['gene'], row['weaker_products_ignored'])
        if row['frame_warning'] not in ('', NOT_APPLICABLE):
            LOG.warning(
                'Locus %s: the barcode is %s nt, not a whole number of '
                'codons, so it probably contains an uncorrected indel',
                row['gene'], row['length_nt'])
    LOG.info('Locus totals: %s', logs.fields(**totals))


def partial_min_nt_type(value: str) -> int:
    """0 disables partial recovery entirely; any other value must clear
    Taxodactyl's own accepted-partial floor (task 51 §3.4) — shipping a
    partial the consumer will reject is worse than not shipping one
    (CONSTITUTION rule 18)."""
    n = int(value)
    if n != 0 and n < TAXODACTYL_MIN_PARTIAL_NT:
        raise argparse.ArgumentTypeError(
            '--partial-min-nt must be 0 (disabled) or at least '
            f'{TAXODACTYL_MIN_PARTIAL_NT} nt, the accepted-partial '
            f'floor Taxodactyl itself enforces; got {n}'
        )
    return n


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cds-gff', type=Path, required=True)
    p.add_argument('--target-fasta', type=Path, required=True)
    p.add_argument('--assembly-target', required=True)
    p.add_argument('--locus-panel', type=Path, required=True)
    p.add_argument('--gene-sets', type=Path, required=True,
                   help='organelle_gene_sets.json; supplies the alias '
                        'table that canonicalises panel gene names')
    p.add_argument('--genetic-codes', required=True,
                   help='Comma-separated NCBI genetic-code table IDs; '
                        'tried in order (clade trial on animal_mt)')
    p.add_argument('--min-identity', type=float, required=True,
                   help='Protein-identity floor, percent')
    p.add_argument('--partial-min-nt', type=partial_min_nt_type,
                   default=0,
                   help='Minimum stop-free segment length (nt) to ship '
                        'as a labelled partial when an otherwise-good '
                        'locus fails only on an internal stop; 0 '
                        'disables the rescue (task 51 §3.4)')
    p.add_argument('--bin-metadata', type=Path, default=None,
                   help="BIN_TARGET's bin_metadata.json; says which "
                        'contigs are circular, so a primer-defined locus '
                        'can be found across the origin')
    p.add_argument('--single-copy', action='store_true',
                   help='Target genome carries one copy of each gene: '
                        'only the best locus per gene is validated')
    p.add_argument('--out-fasta', type=Path, required=True)
    p.add_argument('--out-coords', type=Path, required=True)
    p.add_argument('--out-tsv', type=Path, required=True)
    logs.add_arguments(p)
    args = p.parse_args()
    logs.configure('validate_barcodes', args.sample_id, args.log_file)
    LOG.info('Started: %s', logs.fields(
        cds_gff=args.cds_gff, assembly_target=args.assembly_target,
        genetic_codes=args.genetic_codes, min_identity=args.min_identity,
        partial_min_nt=args.partial_min_nt, single_copy=args.single_copy))

    tables = [int(t) for t in args.genetic_codes.split(',')]
    run(
        args.cds_gff, args.target_fasta, args.assembly_target,
        args.locus_panel, args.gene_sets, tables, args.min_identity,
        args.out_fasta, args.out_coords, args.out_tsv,
        partial_min_nt=args.partial_min_nt,
        single_copy=args.single_copy,
        bin_metadata=args.bin_metadata,
    )
    LOG.info('Finished: wrote %s', args.out_fasta)
    return 0


if __name__ == '__main__':  # pragma: no cover
    sys.exit(main())
