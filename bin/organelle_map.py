#!/usr/bin/env python3
"""Stage 14 -- annotated organelle map (task 44).

In-house Jinja+SVG renderer, chosen over pyCirclize/plotgenes/Circos
(see task 44_organelle_map.md §1): spec §6a.1 wants clickable/hoverable
gene features carrying tooltip metadata, which means an inline,
DOM-injectable SVG rather than a rendered picture -- a circos-style
library would still need a tooltip layer built on top of it, and the
in-house route reuses the C6/C7 report container instead of adding a
fourth image (spec §6a.5).

Reads the merged annotation GFF3 + ``annotation_summary.json`` (task 40)
and ``bin_metadata.json`` (C3/C4) and lays the annotated features out on
a circular genome diagram. Tooltips use a native SVG ``<title>`` child
per feature -- no JavaScript, consistent with the report's
self-contained-file requirement (spec §6a.5, and the same choice task
47 makes for the assembly graph).

A single physical gene locus routinely surfaces as several near-
identical raw GFF records, because the broad miniprot pass (spec §8
item 3) independently hits every reference-panel ortholog at that
locus. Genomically-overlapping same-strand CDS calls are collapsed onto
one drawn arc, keeping the best-scored call as the primary annotation
and listing any other gene labels seen at that locus in the tooltip
(``alt_genes``) rather than silently dropping them (CONSTITUTION
principle 7). tRNA/rRNA calls have only one source (MITOS2) and are
never clustered.

``ORGANELLE_MAP`` is the sole stage aware of the plastid quadripartite
structure (spec §3.6 step 5): when ``bin_metadata.json`` records a
canonical plastid substitution, a second panel is rendered for
``path2`` by reflecting every feature that falls inside the SSC segment
(the segment whose orientation differs between the two isoforms) and
flipping its strand; a feature that spans the SSC boundary cannot be
cleanly remapped and is dropped from the path2 panel only.

A drawn CDS locus whose primary gene name matches the target's barcode
panel (``assets/loci.json``, case-insensitive, same match
``validate_barcodes.py`` uses) is labelled outside the ring (task 54
§5.4). A label marks a panel locus that was *annotated*, not a
*recovered barcode* -- this stage has no access to validation outcomes
and never claims one.

On a single-copy target ``annotation_summary.json`` lists
``secondary_loci``: weaker hits for genes already annotated elsewhere.
They are drawn in their own ``<g class="secondary-loci">`` group, set
``display="none"``, on a thin track beside each strand's ring, outlined
and muted so they cannot be mistaken for genes, and never labelled as
barcodes. The report's "Show duplicates" switch reveals the group with
CSS. The standalone SVG has no script, so it shows primaries only.

A rendering defect exits non-zero with a traceback, so the task's logs
are kept under ``errors/ORGANELLE_MAP/``. It cannot fail the sample: the
map is an optional input to COLLATE (spec §2.1.4). An annotation with
nothing to draw is not an error; it leaves an empty output file.
"""

import argparse
import json
import logging
import math
import sys
from pathlib import Path
from xml.sax.saxutils import escape

from annotation_gff import (
    exon_components, exons_overlap, parse_annotation_gff,
)
from locus_panel import annotation_names
from src import logs

LOG = logging.getLogger(__name__)

RING_RADIUS = 200
FEATURE_RING_WIDTH = 20
FEATURE_RING_GAP = 6
PANEL_MARGIN = 70
MIN_WEDGE_RADIANS = 0.01
LEGEND_ROW_HEIGHT = 18
# Extra bottom padding below the legend's last text row, to clear font
# descent -- the fixed-height calculation this replaces clipped the
# footnote baseline by a few px (task 54 §5.3).
LEGEND_BOTTOM_PAD = 20

# Barcode-panel labels (task 54 §5.4) -- placed radially outside the
# feature ring at the arc's mid-angle, with a short leader line back
# to the ring. A handful of panel loci per target is the expected
# case, so a simple radial nudge is enough to keep adjacent labels from
# overlapping -- not a general label-layout engine.
LABEL_LEADER_LEN = 16
LABEL_TEXT_GAP = 4
LABEL_MARGIN_EXTRA = 90
MIN_LABEL_ANGLE_GAP = 0.3
LABEL_NUDGE = 14
OUTER_RING_EDGE = RING_RADIUS + FEATURE_RING_GAP + FEATURE_RING_WIDTH
LABEL_RADIUS = OUTER_RING_EDGE + LABEL_LEADER_LEN

KIND_COLOURS = {
    'CDS': '#4C78A8',
    'tRNA': '#F58518',
    'rRNA': '#54A24B',
}
DEFAULT_COLOUR = '#999999'
BACKBONE_COLOUR = '#cccccc'

# Secondary loci sit on a thin track just outside the + ring and just
# inside the - ring, so they never cover a primary feature. Each exon
# is its own wedge, joined by a thin line; secondaries whose exons
# overlap go on separate lanes, stepping away from the ring.
SECONDARY_TRACK_GAP = 3
SECONDARY_TRACK_WIDTH = 8
SECONDARY_JOIN_WIDTH = 1
SECONDARY_COLOUR = '#7f7f7f'
SECONDARY_FILL_OPACITY = 0.15
SECONDARY_DASH = '3 2'
SECONDARY_GROUP_CLASS = 'secondary-loci'

# Plastid segment ring (LSC / IR / SSC), drawn inside the - strand ring
# and clear of any - strand secondary lanes.
SEGMENT_RING_GAP = 6
SEGMENT_RING_WIDTH = 14
SEGMENT_LABEL_SIZE = 10
SEGMENT_NAMES = {
    'LSC': 'large single copy',
    'IRb': 'inverted repeat',
    'SSC': 'small single copy',
    'IRa': 'inverted repeat',
}
SEGMENT_COLOURS = {
    'LSC': '#c6d4e8',
    'SSC': '#ecdcc2',
    'IR': '#cfe2cb',
}
SEGMENT_LEGEND_LABELS = {
    'LSC': 'LSC', 'SSC': 'SSC', 'IR': 'IR (IRa, IRb)',
}
SSC_INVERTED_NOTE = 'inverted relative to path1'
EXON_JOIN_WIDTH = 1
SECONDARY_NOTE = (
    'Genes on this genome are single-copy, so only the best locus is '
    'annotated.'
)


# ── input parsing ────────────────────────────────────────────────────

def parse_non_cds_features(gff_path) -> list:
    """tRNA / rRNA top-level rows. ``annotation_gff.parse_annotation_cds``
    only covers the mRNA/CDS hierarchy (task 40's shared parser), so
    this stage reads the remaining feature types itself. Rows with the
    wrong number of columns are reported by that parser, not here."""
    features = []
    skipped = logs.SkippedRecords(gff_path)
    with open(gff_path) as fh:
        for line_no, raw_line in enumerate(fh, 1):
            line = raw_line.rstrip('\n')
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) != 9:
                continue
            seqid, source, ftype, start, end, _score, strand, \
                _phase, attr = fields
            if ftype not in ('tRNA', 'rRNA'):
                continue
            attrs = {}
            for kv in attr.strip().split(';'):
                if kv and '=' in kv:
                    key, value = kv.split('=', 1)
                    attrs[key] = value
            try:
                start_i, end_i = int(start), int(end)
            except ValueError as exc:
                skipped.add(line_no, (
                    f'{ftype} row: {exc}; the gene is missing from the map'))
                continue
            features.append({
                'seqid': seqid, 'source': source, 'kind': ftype,
                'strand': strand, 'start': start_i, 'end': end_i,
                'gene': attrs.get('Name') or attrs.get('gene_id') or ftype,
                'pident': None, 'qcovhsp': None, 'bitscore': None,
            })
    skipped.finish()
    return features


def load_json(path, missing: str) -> dict:
    """The JSON object at ``path``, or ``{}`` when it is absent, empty
    or malformed. ``missing`` says what the map will lack without it."""
    if not path:
        return {}
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        LOG.info('%s is absent or empty: %s', path, missing)
        return {}
    try:
        return json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        LOG.warning('%s is not valid JSON (%s): %s', path, exc, missing)
        return {}


def load_summary(annotation_summary_path) -> dict:
    return load_json(
        annotation_summary_path,
        'the map has no CDS scores and no secondary loci')


def cds_scores_by_id(summary: dict) -> dict:
    return {
        row['id']: row for row in summary.get('cds_scores', [])
        if row.get('id')
    }


def load_cds_scores(annotation_summary_path) -> dict:
    return cds_scores_by_id(load_summary(annotation_summary_path))


def secondary_loci(summary: dict, gff_path) -> list:
    """Drawable secondaries from ``summary['secondary_loci']``, each
    joined to its annotated primary in the GFF by mRNA ID. An absent
    key, ``null`` or ``[]`` gives an empty list."""
    rows = summary.get('secondary_loci') or []
    if not rows:
        return []
    # cds_features() has already reported this file's bad rows.
    primaries = {
        rec['id']: rec
        for rec in parse_annotation_gff(gff_path, report_skipped=False)
    }
    loci = []
    for row in rows:
        primary = primaries.get(row.get('primary_mrna_id'))
        loci.append({
            'seqid': row['seqid'], 'strand': row['strand'],
            'start': row['start'], 'end': row['end'],
            'exons': [
                tuple(e) for e in row.get('exons')
                or [(row['start'], row['end'])]
            ],
            'gene': row['gene'], 'identity': row.get('identity'),
            'primary': primary,
        })
    return loci


def cds_features(gff_path, cds_scores: dict) -> list:
    features = []
    for rec in parse_annotation_gff(gff_path):
        score = cds_scores.get(rec['id'], {})
        features.append({
            'seqid': rec['seqid'], 'source': rec['source'], 'kind': 'CDS',
            'strand': rec['strand'], 'start': rec['start'],
            'end': rec['end'], 'gene': score.get('gene', rec['gene']),
            'pident': score.get('pident'), 'qcovhsp': score.get('qcovhsp'),
            'bitscore': score.get('bitscore'),
            'exons': sorted(rec['cds']),
        })
    return features


def load_bin_metadata(bin_metadata_path) -> dict:
    return load_json(
        bin_metadata_path,
        'the genome length is estimated from the last feature, and plastid '
        'segments are not drawn')


def load_locus_panel(locus_panel_path, assembly_target) -> frozenset:
    """Upper-cased annotation names of ``assembly_target``'s barcode genes,
    or an empty set on any failure -- an unreadable panel file or a
    target with no panel entry means no labels, never an empty map or
    a non-zero exit (task 54 §5.4)."""
    if not locus_panel_path or not assembly_target:
        return frozenset()
    panel = load_json(locus_panel_path, 'barcode loci are not labelled')
    genes = annotation_names(panel.get(assembly_target))
    if not genes:
        LOG.info(
            'No barcode panel for %s: barcode loci are not labelled',
            assembly_target)
        return frozenset()
    return frozenset(g.upper() for g in genes)


# ── locus clustering ─────────────────────────────────────────────────

def _exons(feature: dict) -> list:
    return feature.get('exons') or [(feature['start'], feature['end'])]


def _exon_length(feature: dict) -> int:
    return sum(end - start + 1 for start, end in _exons(feature))


def _score_key(feature: dict):
    return (
        feature.get('pident') is not None,
        feature.get('bitscore') or 0,
        _exon_length(feature),
    )


def _cluster_group(group: list) -> list:
    """Same-strand features whose exons overlap, transitively. A call
    sitting inside another's intron is a separate cluster."""
    recs = [{'_exons': _exons(f), '_src': f} for f in group]
    clusters = [
        [rec['_src'] for rec in component]
        for component in exon_components(recs, '_exons')
    ]
    return sorted(clusters, key=lambda c: min(f['start'] for f in c))


def cluster_loci(
    cds_feats: list, other_feats: list, panel_genes: frozenset = frozenset(),
) -> list:
    """One drawn locus per singleton non-CDS feature, and one per
    exon-overlapping same-(seqid, strand) cluster of CDS features --
    see module docstring.

    ``is_barcode`` marks a locus whose *primary* gene (never an
    ``alt_genes`` entry -- an arc is labelled for what it was drawn as,
    task 54 §5.4) matches ``panel_genes``. A non-coding barcode is
    labelled at the gene it is named after, not at its own region."""
    loci = [
        {**f, 'alt_genes': [], 'is_barcode': f['gene'].upper() in panel_genes}
        for f in other_feats
    ]

    by_seqid_strand = {}
    for feature in cds_feats:
        by_seqid_strand.setdefault(
            (feature['seqid'], feature['strand']), []).append(feature)

    for group in by_seqid_strand.values():
        for cluster in _cluster_group(group):
            primary = max(cluster, key=_score_key)
            alt_genes = sorted({
                f['gene'] for f in cluster if f['gene'] != primary['gene']
            })
            is_barcode = primary['gene'].upper() in panel_genes
            loci.append({
                **primary, 'alt_genes': alt_genes, 'is_barcode': is_barcode,
            })

    return loci


# ── genome length + plastid path2 remap ─────────────────────────────

def genome_length(metadata: dict, loci: list):
    canon = metadata.get('plastid_canonicalisation') or {}
    if canon.get('substitution_applied') and canon.get('path1_len'):
        return canon['path1_len']

    contigs_selected = metadata.get('contigs_selected') or []
    contigs = {
        c['contig_id']: c for c in metadata.get('contigs', [])
        if c.get('contig_id')
    }
    if contigs_selected and contigs_selected[0] in contigs:
        length = contigs[contigs_selected[0]].get('length_bp')
        if length:
            return length

    if loci:
        return max(locus['end'] for locus in loci)
    return None


def plastid_segments(metadata: dict, length=None):
    """Returns (lsc_len, ir_len, ssc_len) if ``bin_metadata.json``
    records a canonical plastid substitution with integer segment
    lengths that sum (``lsc + 2*ir + ssc``) to the drawn genome length,
    else ``None``. This is the trigger for both the segment ring and
    the second, path2 panel (spec §3.6 step 5)."""
    canon = metadata.get('plastid_canonicalisation') or {}
    if not canon.get('substitution_applied'):
        return None
    lsc_len, ir_len, ssc_len = (
        canon.get('lsc_len'), canon.get('ir_len'), canon.get('ssc_len'))
    if not all(isinstance(v, int) for v in (lsc_len, ir_len, ssc_len)):
        return None
    if length is not None and lsc_len + 2 * ir_len + ssc_len != length:
        return None
    return lsc_len, ir_len, ssc_len


def segment_ring(segments: tuple, path: str) -> list:
    """The four segments in path order, each with 1-based inclusive
    coordinates. On path2 the SSC is flagged as inverted."""
    lsc_len, ir_len, ssc_len = segments
    bounds = [
        ('LSC', 0, lsc_len),
        ('IRb', lsc_len, lsc_len + ir_len),
        ('SSC', lsc_len + ir_len, lsc_len + ir_len + ssc_len),
        ('IRa', lsc_len + ir_len + ssc_len, lsc_len + 2 * ir_len + ssc_len),
    ]
    return [
        {
            'name': name, 'start': lo + 1, 'end': hi, 'seqid': path,
            'inverted': path == 'path2' and name == 'SSC',
        }
        for name, lo, hi in bounds
    ]


_STRAND_FLIP = {'+': '-', '-': '+'}


def remap_to_path2(loci: list, segments: tuple) -> list:
    """path2 = LSC + IR + revcomp(SSC) + revcomp(IR) -- identical to
    path1 outside the SSC segment, whose bases (and hence any feature
    inside it) are reversed in place (spec/plastid-canonicalisation.md).
    Every exon is mirrored. A locus with an exon straddling the SSC
    boundary, or exons both inside and outside the SSC, has no valid
    position in path2's coordinate frame and is dropped from this
    panel only."""
    lsc_len, ir_len, ssc_len = segments
    ssc_start = lsc_len + ir_len  # 0-based bp preceding the SSC segment
    ssc_end = ssc_start + ssc_len  # last 1-based SSC position
    mirror = 2 * ssc_start + ssc_len + 1

    remapped = []
    for locus in loci:
        exons = _exons(locus)
        outside = [e <= ssc_start or s > ssc_end for s, e in exons]
        if all(outside):
            remapped.append(locus)
            continue
        inside = [s > ssc_start and e <= ssc_end for s, e in exons]
        if not all(inside):
            continue
        flipped = {
            **locus, 'start': mirror - locus['end'],
            'end': mirror - locus['start'],
            'strand': _STRAND_FLIP.get(locus['strand'], locus['strand']),
        }
        if 'exons' in locus:
            flipped['exons'] = sorted(
                (mirror - e, mirror - s) for s, e in locus['exons'])
        remapped.append(flipped)
    return remapped


# ── SVG rendering ─────────────────────────────────────────────────────

def _point(cx, cy, r, theta):
    return cx + r * math.cos(theta), cy + r * math.sin(theta)


def _angle(pos, length):
    return -math.pi / 2 + 2 * math.pi * (pos / length)


def _wedge_path(cx, cy, r_inner, r_outer, theta1, theta2) -> str:
    if theta2 - theta1 < MIN_WEDGE_RADIANS:
        theta2 = theta1 + MIN_WEDGE_RADIANS
    large_arc = 1 if (theta2 - theta1) > math.pi else 0
    x1o, y1o = _point(cx, cy, r_outer, theta1)
    x2o, y2o = _point(cx, cy, r_outer, theta2)
    x2i, y2i = _point(cx, cy, r_inner, theta2)
    x1i, y1i = _point(cx, cy, r_inner, theta1)
    return (
        f'M {x1o:.2f} {y1o:.2f} '
        f'A {r_outer:.2f} {r_outer:.2f} 0 {large_arc} 1 {x2o:.2f} {y2o:.2f} '
        f'L {x2i:.2f} {y2i:.2f} '
        f'A {r_inner:.2f} {r_inner:.2f} 0 {large_arc} 0 {x1i:.2f} {y1i:.2f} '
        f'Z'
    )


def _ring_radii(strand: str) -> tuple:
    if strand == '-':
        return RING_RADIUS - FEATURE_RING_GAP - FEATURE_RING_WIDTH, \
            RING_RADIUS - FEATURE_RING_GAP
    return RING_RADIUS + FEATURE_RING_GAP, \
        RING_RADIUS + FEATURE_RING_GAP + FEATURE_RING_WIDTH


def _tooltip_text(locus: dict) -> str:
    exons = _exons(locus)
    head = (
        f"{locus['kind']} | {locus['seqid']}:{locus['start']}-"
        f"{locus['end']} ({locus['strand']})")
    lines = [locus['gene']]
    if len(exons) > 1:
        lines.append(f'{head} | {len(exons)} exons')
        lines.append(
            'exons: ' + ', '.join(f'{s}-{e}' for s, e in exons))
    else:
        lines.append(head)
    lines.append(f"source: {locus['source']}")
    if locus.get('alt_genes'):
        lines.append('also called: ' + ', '.join(locus['alt_genes']))
    if locus.get('pident') is not None:
        lines.append(
            f"pident={locus['pident']} qcovhsp={locus['qcovhsp']} "
            f"bitscore={locus['bitscore']}"
        )
    return '\n'.join(lines)


def _render_feature(cx, cy, locus: dict, length: int) -> str:
    theta1 = _angle(locus['start'] - 1, length)
    theta2 = _angle(locus['end'], length)
    r_inner, r_outer = _ring_radii(locus['strand'])
    colour = KIND_COLOURS.get(locus['kind'], DEFAULT_COLOUR)
    exons = sorted(_exons(locus))
    if len(exons) > 1:
        body = _exon_parts(cx, cy, exons, length, r_inner, r_outer, colour)
    else:
        path_d = _wedge_path(cx, cy, r_inner, r_outer, theta1, theta2)
        body = (
            f'<path d="{path_d}" fill="{colour}" stroke="#ffffff" '
            f'stroke-width="0.5"/>')
    gene = escape(locus['gene'])
    tooltip = escape(_tooltip_text(locus))
    barcode_attr = ' data-barcode="1"' if locus.get('is_barcode') else ''
    return (
        f'<g data-gene="{gene}" data-kind="{locus["kind"]}" '
        f'data-source="{escape(locus["source"])}"{barcode_attr}>'
        f'<title>{tooltip}</title>{body}</g>'
    )


def _exon_parts(cx, cy, exons, length, r_inner, r_outer, colour) -> str:
    """One wedge per exon, with a thin arc along the ring's mid-line
    across each intron. The arc ignores the pointer, so a hover over an
    intron reaches whatever lies beneath."""
    parts = []
    r_mid = (r_inner + r_outer) / 2
    for (_, prev_end), (next_start, _) in zip(exons, exons[1:]):
        join_d = _arc_path(
            cx, cy, r_mid, _angle(prev_end, length),
            _angle(next_start - 1, length))
        parts.append(
            f'<path d="{join_d}" fill="none" stroke="{colour}" '
            f'stroke-width="{EXON_JOIN_WIDTH}" pointer-events="none" '
            f'data-exon-join="1"/>')
    for start, end in exons:
        path_d = _wedge_path(
            cx, cy, r_inner, r_outer,
            _angle(start - 1, length), _angle(end, length))
        parts.append(
            f'<path d="{path_d}" fill="{colour}" stroke="#ffffff" '
            f'stroke-width="0.5" data-exon="1"/>')
    return ''.join(parts)


def _secondary_radii(strand: str, lane: int = 0) -> tuple:
    step = lane * (SECONDARY_TRACK_WIDTH + SECONDARY_TRACK_GAP)
    if strand == '-':
        r_outer = (
            RING_RADIUS - FEATURE_RING_GAP - FEATURE_RING_WIDTH
            - SECONDARY_TRACK_GAP - step)
        return r_outer - SECONDARY_TRACK_WIDTH, r_outer
    r_inner = OUTER_RING_EDGE + SECONDARY_TRACK_GAP + step
    return r_inner, r_inner + SECONDARY_TRACK_WIDTH


def _secondary_lanes(secondaries: list) -> list:
    """Lane per secondary: the first lane on its strand where none of
    its exons overlap an exon already placed there."""
    placed = {}
    lanes = []
    for locus in secondaries:
        strand_lanes = placed.setdefault(locus['strand'], [])
        lane = next(
            (
                i for i, exons in enumerate(strand_lanes)
                if not exons_overlap(exons, locus['exons'])
            ),
            len(strand_lanes),
        )
        if lane == len(strand_lanes):
            strand_lanes.append([])
        strand_lanes[lane].extend(locus['exons'])
        lanes.append(lane)
    return lanes


def _arc_path(cx, cy, r, theta1, theta2) -> str:
    large_arc = 1 if (theta2 - theta1) > math.pi else 0
    x1, y1 = _point(cx, cy, r, theta1)
    x2, y2 = _point(cx, cy, r, theta2)
    return (
        f'M {x1:.2f} {y1:.2f} '
        f'A {r:.2f} {r:.2f} 0 {large_arc} 1 {x2:.2f} {y2:.2f}'
    )


def _secondary_tooltip_text(locus: dict) -> str:
    gene = locus['gene']
    identity = locus.get('identity')
    identity_text = (
        f', identity {identity:.2f}' if identity is not None else '')
    lines = [
        f'Secondary hit for {gene}{identity_text}.',
        f"{locus['seqid']}:{locus['start']:,}-{locus['end']:,} "
        f"({locus['strand']})",
    ]
    primary = locus.get('primary')
    if primary is not None:
        primary_identity = primary.get('identity')
        primary_identity_text = (
            f' (identity {primary_identity:.2f})'
            if primary_identity is not None else '')
        lines.append(
            f"The annotated {gene} is at {primary['start']:,}-"
            f"{primary['end']:,}{primary_identity_text}.")
    lines.append(SECONDARY_NOTE)
    return '\n'.join(lines)


def _render_secondary(
    cx, cy, locus: dict, length: int, lane: int = 0,
) -> str:
    """One wedge per exon; the line joining them ignores the pointer,
    so a hover over an intron reaches whatever lies beneath."""
    r_inner, r_outer = _secondary_radii(locus['strand'], lane)
    exons = sorted(locus['exons'])
    parts = []
    if len(exons) > 1:
        join_d = _arc_path(
            cx, cy, (r_inner + r_outer) / 2,
            _angle(exons[0][1], length), _angle(exons[-1][0] - 1, length))
        parts.append(
            f'<path d="{join_d}" fill="none" stroke="{SECONDARY_COLOUR}" '
            f'stroke-width="{SECONDARY_JOIN_WIDTH}" '
            f'pointer-events="none"/>')
    for start, end in exons:
        path_d = _wedge_path(
            cx, cy, r_inner, r_outer,
            _angle(start - 1, length), _angle(end, length))
        parts.append(
            f'<path d="{path_d}" fill="{SECONDARY_COLOUR}" '
            f'fill-opacity="{SECONDARY_FILL_OPACITY}" '
            f'stroke="{SECONDARY_COLOUR}" stroke-width="1" '
            f'stroke-dasharray="{SECONDARY_DASH}"/>')
    gene = escape(locus['gene'])
    tooltip = escape(_secondary_tooltip_text(locus))
    return (
        f'<g class="secondary-locus" data-gene="{gene}" '
        f'data-secondary="1" data-lane="{lane}">'
        f'<title>{tooltip}</title>{"".join(parts)}</g>'
    )


def _render_secondary_group(cx, cy, secondaries: list, length: int) -> str:
    """Hidden by default; the report reveals it with CSS."""
    if not secondaries:
        return ''
    body = ''.join(
        _render_secondary(cx, cy, locus, length, lane)
        for locus, lane in zip(secondaries, _secondary_lanes(secondaries)))
    return (
        f'<g class="{SECONDARY_GROUP_CLASS}" display="none">{body}</g>')


def _segment_radii(secondaries: list) -> tuple:
    """Radii of the segment ring: just inside the - strand ring, and
    inside the innermost - strand secondary lane when there is one."""
    edge = RING_RADIUS - FEATURE_RING_GAP - FEATURE_RING_WIDTH
    minus_lanes = [
        lane for locus, lane in zip(
            secondaries, _secondary_lanes(secondaries))
        if locus['strand'] == '-'
    ]
    if minus_lanes:
        edge = _secondary_radii('-', max(minus_lanes))[0]
    r_outer = edge - SEGMENT_RING_GAP
    return r_outer - SEGMENT_RING_WIDTH, r_outer


def _segment_colour(name: str) -> str:
    return SEGMENT_COLOURS[name[:2] if name.startswith('IR') else name]


def _segment_tooltip_text(segment: dict) -> str:
    lines = [
        f"{segment['name']} ({SEGMENT_NAMES[segment['name']]})",
        f"{segment['seqid']}:{segment['start']}-{segment['end']}",
        f"{segment['end'] - segment['start'] + 1:,} bp",
    ]
    if segment['inverted']:
        lines.append(SSC_INVERTED_NOTE)
    return '\n'.join(lines)


def _render_segments(
    cx, cy, ring: list, length: int, secondaries=(),
) -> str:
    """One group per segment, marked ``data-segment`` (never
    ``data-gene``) so gene consumers ignore the ring."""
    r_inner, r_outer = _segment_radii(list(secondaries))
    r_mid = (r_inner + r_outer) / 2
    parts = []
    for segment in ring:
        name = segment['name']
        theta1 = _angle(segment['start'] - 1, length)
        theta2 = _angle(segment['end'], length)
        path_d = _wedge_path(cx, cy, r_inner, r_outer, theta1, theta2)
        text_x, text_y = _point(cx, cy, r_mid, (theta1 + theta2) / 2)
        text = name + (' (inverted)' if segment['inverted'] else '')
        tooltip = escape(_segment_tooltip_text(segment))
        parts.append(
            f'<g data-segment="{name}"><title>{tooltip}</title>'
            f'<path d="{path_d}" fill="{_segment_colour(name)}" '
            f'stroke="#ffffff" stroke-width="0.5"/>'
            f'<text x="{text_x:.2f}" y="{text_y:.2f}" '
            f'text-anchor="middle" dominant-baseline="middle" '
            f'font-size="{SEGMENT_LABEL_SIZE}" fill="#333333" '
            f'pointer-events="none">{text}</text></g>')
    return ''.join(parts)


def _label_angle(locus: dict, length: int) -> float:
    midpoint = (locus['start'] - 1 + locus['end']) / 2
    return _angle(midpoint, length)


def _label_offset(secondaries: list) -> int:
    """How far to push barcode labels out so they clear the outermost
    + strand secondary lane; the first lane already sits under the
    leader line."""
    plus_lanes = [
        lane for locus, lane in zip(
            secondaries, _secondary_lanes(secondaries))
        if locus['strand'] == '+'
    ]
    return max(plus_lanes, default=0) * (
        SECONDARY_TRACK_WIDTH + SECONDARY_TRACK_GAP)


def _render_barcode_labels(
    cx, cy, loci: list, length: int, offset: int = 0,
) -> str:
    """Barcode-panel labels outside the ring, at each labelled arc's
    mid-angle, with a short leader line (task 54 §5.4). Labels are
    placed in angular order so the simple radial collision nudge below
    only ever compares a label against its immediate neighbour.
    ``offset`` moves every label further out."""
    labelled = sorted(
        (locus for locus in loci if locus.get('is_barcode')),
        key=lambda locus: _label_angle(locus, length),
    )
    if not labelled:
        return ''

    parts = []
    prev_angle = None
    base_radius = LABEL_RADIUS + offset
    radius = base_radius
    for locus in labelled:
        angle = _label_angle(locus, length)
        if prev_angle is not None and (
                abs(angle - prev_angle) < MIN_LABEL_ANGLE_GAP):
            radius += LABEL_NUDGE
        else:
            radius = base_radius
        prev_angle = angle

        x1, y1 = _point(cx, cy, OUTER_RING_EDGE, angle)
        x2, y2 = _point(cx, cy, radius, angle)
        label_x, label_y = _point(cx, cy, radius + LABEL_TEXT_GAP, angle)
        anchor = 'start' if math.cos(angle) >= 0 else 'end'
        gene = escape(locus['gene'])
        parts.append(
            f'<g data-barcode-label="{gene}">'
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" '
            f'y2="{y2:.2f}" stroke="{BACKBONE_COLOUR}" '
            f'stroke-width="1"/>'
            f'<text x="{label_x:.2f}" y="{label_y:.2f}" '
            f'text-anchor="{anchor}" font-size="11" '
            f'font-weight="bold">{gene}</text></g>'
        )
    return ''.join(parts)


def _render_panel(
    cx, cy, loci: list, length: int, label: str, secondaries=(),
    label_offset: int = 0, ring=(),
) -> str:
    parts = [
        f'<circle cx="{cx}" cy="{cy}" r="{RING_RADIUS}" fill="none" '
        f'stroke="{BACKBONE_COLOUR}" stroke-width="1.5"/>',
        f'<text x="{cx}" y="{cy}" text-anchor="middle" '
        f'dominant-baseline="middle" font-size="13">{escape(label)}'
        f'<tspan x="{cx}" dy="16">{length:,} bp</tspan></text>',
    ]
    if ring:
        parts.append(_render_segments(cx, cy, ring, length, secondaries))
    for locus in loci:
        parts.append(_render_feature(cx, cy, locus, length))
    parts.append(_render_secondary_group(cx, cy, secondaries, length))
    parts.append(
        _render_barcode_labels(cx, cy, loci, length, label_offset))
    return ''.join(parts)


def _legend_extent(with_segments: bool = False) -> int:
    """Total vertical extent of the legend block: one row per gene
    kind (and per segment colour when the ring is drawn), plus the
    strand footnote -- computed from the legend's real content instead
    of a fixed row count (task 54 §5.3's clipping fix)."""
    n_rows = len(KIND_COLOURS) + 1
    if with_segments:
        n_rows += len(SEGMENT_COLOURS)
    return n_rows * LEGEND_ROW_HEIGHT + LEGEND_BOTTOM_PAD


def _render_legend(x, y, with_segments: bool = False) -> str:
    entries = list(KIND_COLOURS.items())
    if with_segments:
        entries += [
            (SEGMENT_LEGEND_LABELS[key], colour)
            for key, colour in SEGMENT_COLOURS.items()]
    rows = []
    for i, (kind, colour) in enumerate(entries):
        row_y = y + i * LEGEND_ROW_HEIGHT
        rows.append(
            f'<rect x="{x}" y="{row_y}" width="12" height="12" '
            f'fill="{colour}"/>'
            f'<text x="{x + 18}" y="{row_y + 10}" font-size="12">'
            f'{kind}</text>'
        )
    footnote_y = y + len(entries) * LEGEND_ROW_HEIGHT + 14
    rows.append(
        f'<text x="{x}" y="{footnote_y}"'
        f' font-size="11" fill="#666666">Outer/inner rings show +/-'
        ' strands</text>'
    )
    return ''.join(rows)


def render_svg(panels: list) -> str:
    """``panels`` is a list of ``(label, loci, length, secondaries)``
    -- one entry for the primary map, two when the plastid path2 panel
    applies. A fifth element, the segment ring from ``segment_ring``,
    is optional."""
    has_labels = any(
        locus.get('is_barcode')
        for _, loci, *_ in panels for locus in loci
    )
    label_offset = max(
        (_label_offset(panel[3]) for panel in panels), default=0)
    with_segments = any(len(panel) > 4 and panel[4] for panel in panels)
    margin = PANEL_MARGIN + (
        LABEL_MARGIN_EXTRA + label_offset if has_labels else 0)
    panel_width = 2 * (RING_RADIUS + margin)
    legend_extent = _legend_extent(with_segments)
    height = 2 * (RING_RADIUS + margin) + legend_extent
    width = panel_width * len(panels)

    body = []
    for i, (label, loci, length, secondaries, *ring) in enumerate(panels):
        cx = i * panel_width + panel_width / 2
        cy = RING_RADIUS + margin
        body.append(_render_panel(
            cx, cy, loci, length, label, secondaries, label_offset,
            ring[0] if ring else ()))
    body.append(_render_legend(
        10, height - legend_extent + 10, with_segments))

    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" '
        f'viewBox="0 0 {width} {height}" width="100%">'
        f'{"".join(body)}</svg>'
    )


# ── entry point ──────────────────────────────────────────────────────

def build_panels(
    gff_path, annotation_summary_path, bin_metadata_path,
    locus_panel_path=None, assembly_target=None,
):
    summary = load_summary(annotation_summary_path)
    cds_scores = cds_scores_by_id(summary)
    metadata = load_bin_metadata(bin_metadata_path)
    panel_genes = load_locus_panel(locus_panel_path, assembly_target)

    other_feats = parse_non_cds_features(gff_path)
    cds_feats = cds_features(gff_path, cds_scores)
    loci = cluster_loci(cds_feats, other_feats, panel_genes)
    secondaries = secondary_loci(summary, gff_path)

    LOG.info('Features to draw: %s', logs.fields(
        loci=len(loci), CDS=len(cds_feats), tRNA_rRNA=len(other_feats),
        secondary=len(secondaries),
        barcode_labels=sum(1 for locus in loci if locus['is_barcode'])))

    length = genome_length(metadata, loci)
    if not length:
        LOG.info(
            'The map is empty: the annotation has no features and the genome '
            'length is unknown')
        return []

    segments = plastid_segments(metadata, length)
    if segments is None:
        return [('path1', loci, length, secondaries)]
    path2_loci = remap_to_path2(loci, segments)
    if len(path2_loci) < len(loci):
        LOG.info(
            '%d feature(s) span a boundary of the small single-copy region '
            'and are left out of the path2 panel',
            len(loci) - len(path2_loci))
    return [
        ('path1', loci, length, secondaries,
         segment_ring(segments, 'path1')),
        ('path2', path2_loci, length,
         remap_to_path2(secondaries, segments),
         segment_ring(segments, 'path2')),
    ]


def run(
    gff_path, annotation_summary_path, bin_metadata_path, out_path,
    locus_panel_path=None, assembly_target=None,
):
    panels = build_panels(
        gff_path, annotation_summary_path, bin_metadata_path,
        locus_panel_path, assembly_target)
    if not panels:
        Path(out_path).write_text('')
        return
    Path(out_path).write_text(render_svg(panels))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gff', required=True, type=Path)
    parser.add_argument('--annotation-summary', type=Path)
    parser.add_argument('--bin-metadata', type=Path)
    parser.add_argument('--locus-panel', type=Path, default=None)
    parser.add_argument('--assembly-target', default=None)
    parser.add_argument('--sample-id', required=True)
    parser.add_argument('--out', required=True, type=Path)
    logs.add_arguments(parser)
    args = parser.parse_args()
    logs.configure('organelle_map', args.sample_id, args.log_file)
    LOG.info('Started: %s', logs.fields(
        gff=args.gff, annotation_summary=args.annotation_summary,
        bin_metadata=args.bin_metadata,
        assembly_target=args.assembly_target))

    run(
        args.gff, args.annotation_summary, args.bin_metadata, args.out,
        args.locus_panel, args.assembly_target)
    LOG.info('Finished: wrote %s', args.out)
    return 0


if __name__ == '__main__':  # pragma: no cover
    sys.exit(main())
