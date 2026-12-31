"""Render the per-sample `report.html` from `metadata.json`.

Single entry point, `render()`, called by `collate.py` (C6, task 42) —
wrapped there in a try/except so a rendering defect never takes the
sample's bundle down with it (task 43a §5.2).

`metadata.json` is the *only* JSON input (task 43a §3): sample_id,
kingdom, organelle, sample_status, coverage, assembly, homology,
barcodes, annotation and provenance all come from the parsed dict
passed in by the caller, never from globbing a result directory. The
handful of artefacts that are files rather than JSON fields — the
organelle map SVG, the Bandage graph PNG, the annotation GFF, the
recovered-barcode FASTA, the two NanoPlot HTML reports — are passed in
separately and inlined as base64 `data:` URIs (or raw SVG markup) so
the report stays a single self-contained file (spec §6a.1).

Four reader-perspective tabs (task 43b, spec §6a.2; reordered task 46
§4), not one tab per pipeline stage: Overview, Validation, Assembly,
Barcodes. Overview is the default and mirrors every warning raised on
any other tab, via a `warnings` list in the render context, so a
caveat is never visible only behind a tab a reader might not open.
"""

import json
import math
import os
import statistics
from datetime import datetime, timedelta
from pathlib import Path
from typing import Optional

from jinja2 import Environment, FileSystemLoader

import annotate_graph_svg
import contig_bucket
import organelle_map
from . import confidence
from .config import REPORT_SUBTITLE_HTML
from .filters.css_hash import css_hash
from .utils import (
    file_data_uri, format_bytes, get_img_src, unavailable_diagnostics)

# Coverage chart switches to a log axis below this min/max value ratio.
LOG_SCALE_RATIO = 0.05
OFF_TARGET_BUCKET = 'off-target'
OFF_TARGET_LABEL_FORMAT = '{label} ({n} {noun})'

# Organelle-specific H1 title (task 43b §2.1 item 1, spec §6a.1) — a
# constant here, not template logic, so "which organelle am I looking
# at" never has to be inferred from the body.
ORGANELLE_TITLES = {
    "mt": "Mitochondrial genome assembly",
    "pt": "Chloroplast genome assembly",
}
DEFAULT_TITLE = "Organelle genome assembly"

# Full organelle names (task 46 §5 item 3) — the single source of
# truth for "which organelle" wherever the report spells it out in
# prose, not just the Input params row it started from. "Mitochondrion"
# is the singular (one organelle genome per report), confirmed with
# the project owner over the review's plural "Mitochondria".
ORGANELLE_NAMES = {
    "mt": "Mitochondrion",
    "pt": "Chloroplast",
}

# Four reader-perspective tabs (spec §6a.2, task 46 §4) — the
# pipeline's stage boundaries are an implementation detail; a
# biosecurity officer asks "did it work / should I trust it / what did
# I get / which barcodes can I use", in that order. Validation precedes
# Assembly: trustworthiness precedes content, and on a soft-failed
# sample Validation is already the terminal tab (43b §3.3), so it sits
# where the reader arrives next after Overview.
TAB_NAMES = ["Overview", "Validation", "Assembly", "Barcodes"]

# One ordered list of pane templates, driven by `TAB_NAMES` itself
# (task 46 §4), so the tab-button strip and the pane markup cannot
# drift out of sync the way the previous hardcoded `tab-1`/`tab-2`
# includes did.
TAB_TEMPLATES = {
    "Overview": "components/overview.html",
    "Validation": "components/validation.html",
    "Assembly": "components/assembly.html",
    "Barcodes": "components/barcodes.html",
}

# The tab that shows each optional diagnostic.
DIAGNOSTIC_TABS = {
    "graph_svg": "Assembly",
    "organelle_map_svg": "Assembly",
    "depth_track": "Validation",
}

STATUS_LABELS = {
    "ok": "OK",
    "low_coverage": "Low coverage (warned partial result)",
    "no_assembly": "No assembly",
    "no_barcode": "No barcode recovered",
    "fail": "Failed coverage gate",
    "invalid_input": "Invalid input reads",
}

# A sample that never reached assembly — the Assembly and Barcodes
# tabs must say so rather than render empty tables (spec §6a.2, task
# 43b §3.3).
TERMINAL_STATUSES = ("fail", "no_assembly", "invalid_input")

# Species-level identity floor for the Validation tab's below-threshold
# flag (task 43b §5.2) — a commonly used COI/barcoding species-level
# convention. Provisional pending spec §9's benchmarking sweep; the
# tab only ever *flags* against it, never *assigns* a taxon.
SPECIES_IDENTITY_THRESHOLD = 97.0

BASES_PER_MB = 1_000_000

# Show the whole-read coverage estimate beside the aligned-base one when
# it is at least this many times larger.
WHOLE_READ_RATIO = 1.2

# How the gate's deciding estimate was counted, by `coverage_basis`.
COVERAGE_BASIS_TEXT = {
    'target_aligned': 'bases aligned to the target reference panel',
    'target_assigned': 'whole reads assigned to the target organelle',
    'total_recruited': 'all recruited reads, counted whole',
}

# NCBI genetic-code translation-table names, short form (task 54
# §4.4) — covers every table in params.genetic_code_tables (1, 2, 5,
# 11) plus 4 and 9. An ID outside this map still renders (as
# "NCBI table N" — see genetic_code_name()), never blank.
GENETIC_CODE_NAMES = {
    1: "Standard",
    2: "Vertebrate mitochondrial",
    4: "Mold, protozoan and coelenterate mitochondrial",
    5: "Invertebrate mitochondrial",
    9: "Echinoderm and flatworm mitochondrial",
    11: "Bacterial, archaeal and plant plastid",
}

ANNOTATOR_ONLY_REASONS = {
    "off_panel": (
        "A real gene call from the non-CDS annotator, but not one of "
        "this target's protein-coding barcode/annotation genes "
        "(e.g. a mitochondrial intron-encoded LAGLIDADG homing "
        "endonuclease) — miniprot was never going to call it, "
        "whatever its coordinates."
    ),
    "overlap": (
        "Conflicts positionally with a miniprot call for a different "
        "gene, so it was held back rather than merged in alongside it."
    ),
    "no_exon_data": (
        "No exon coordinate data was available to compare this call "
        "against miniprot's."
    ),
}

BARCODE_DROPOUT_REASONS = {
    "not_found": "Locus not found in the annotated CDS features.",
    "invalid_length": "Extracted sequence length is not a multiple of 3.",
    "identity_below_floor": (
        "Protein identity to the miniprot reference is below the "
        "validation floor."
    ),
    "internal_stop_codon": (
        "The extracted ORF carries an internal stop codon under every "
        "configured genetic-code table."
    ),
    "primer_site_not_found": (
        "At least one primer has no binding site on the assembly within "
        "the mismatch limit. The region may be missing from the assembly "
        "or too diverged for these primers."
    ),
    "primers_not_paired": (
        "Both primers have a binding site, but no two sites face each "
        "other on one contig, so there is no sequence between them to "
        "extract."
    ),
    "product_length_out_of_range": (
        "The sequence between the primer sites is outside the accepted "
        "length range for this locus."
    ),
    "multiple_products": (
        "The primers match more than one region equally well and the "
        "sequences differ, so no single barcode can be chosen."
    ),
}

# How much of the reference protein a CDS barcode must cover to be called
# full. Complete genes measure 0.97 or more; the ends of a protein vary.
BARCODE_FULL_CDS_MIN_COVERAGE = 0.9
BARCODE_CDS = "CDS"
BARCODE_FULL_CDS = "Full CDS"
BARCODE_PARTIAL_CDS = "Partial CDS"

BARCODE_METHOD_PRIMERS = "primers"
# Short button label for a primer-defined region, by a word in its name.
BARCODE_REGION_LABELS = {
    "spacer": "Intergenic barcode",
    "intron": "Intron barcode",
    "rRNA": "rRNA barcode",
}

# Shown for a barcode cut out between two primers rather than from the
# gene it is named after.
BARCODE_REGION_EXPLANATION = (
    "This barcode is the {region}: the sequence between two standard "
    "primers, not a whole gene. That is why its coordinates differ from "
    "the gene drawn on the genome map. Protein identity, genetic code and "
    "reading-frame checks do not apply."
)
BARCODE_NO_GENE_OVERLAP_EXPLANATION = (
    "The primer sites do not overlap an annotated {gene} gene. Check that "
    "this is the intended region before using the barcode."
)

# Explanatory text for a `partial` locus (task 51 §3.5) — distinct from
# BARCODE_DROPOUT_REASONS above, which only ever describes a true
# failure. A partial is not a dropout (CONSTITUTION principle 7): it
# ships a sequence, just a shorter one than the annotated feature.
BARCODE_PARTIAL_EXPLANATION = (
    "This locus is strongly supported but carries an internal stop "
    "codon in a short, isolated stretch — almost always an assembly "
    "artifact rather than a real premature stop. The longest "
    "stop-free stretch is shipped as an explicitly labelled partial "
    "barcode instead of dropping the locus outright."
)

BARCODE_FRAME_EXPLANATION = (
    "Length is not a whole number of codons; the assembly likely carries "
    "an uncorrected indel in this gene."
)

# Key-findings severity thresholds (Overview tab, spec §6a.1) — coarse,
# organism-agnostic cutoffs for the indicators below that have no
# existing pass/fail verdict elsewhere in metadata.json. Where a real
# per-target verdict already exists — the coverage gate's own
# `status`, the annotation stage's own `status` — that field drives
# severity directly instead of a second, differently-tuned numeric
# threshold, which would risk disagreeing with the pipeline's actual
# decision (rule 19). Provisional pending spec §9's benchmarking
# sweep, same caveat as SPECIES_IDENTITY_THRESHOLD above.
KEY_FINDING_THRESHOLDS = {
    # More contigs than this is worse (a more fragmented assembly).
    # Warning only, never danger: a fragmented assembly is a real,
    # usable result, not a failure, and the red/danger icon must not
    # imply one (CONSTITUTION principle 7).
    'contig_count': {'warning': 2},
    # Fewer than this fraction of panel loci passing is worse.
    'barcode_pass_fraction': {'warning': 0.95, 'danger': 0.5},
    # Lower identity than this is worse. `warning` reuses the
    # species-level convention the Validation tab already flags
    # against; `danger` is a coarser genus-level-ish floor.
    'top_hit_identity': {
        'warning': SPECIES_IDENTITY_THRESHOLD, 'danger': 80.0,
    },
}

# Cutoffs for the badges above each read-depth chart; more than this is
# worse. The median uses the coverage gate's own floors.
# Provisional, and they affect only the badge colours.
DEPTH_BADGE_THRESHOLDS = {
    # Larger of median / p5 and p95 / median.
    'spread': {'warning': 2.0, 'danger': 4.0},
    'low_depth_fraction': {'warning': 0.01, 'danger': 0.10},
    'uncovered_bp': {'warning': 0, 'danger': 100},
}


def genetic_code_name(table_id) -> str:
    """Human-readable name for an NCBI genetic-code table ID (task 54
    §4.4) — the auditability rule (CONSTITUTION rule 18) means the
    raw ID must stay reachable too, via `genetic_code_tooltip()`,
    never silently replaced. `None` renders as `-`; any other value
    that cannot be read as a table ID (or isn't in the map) renders as
    "NCBI table N" rather than blank."""
    if table_id is None:
        return '-'
    try:
        n = int(table_id)
    except (TypeError, ValueError):
        return f'NCBI table {table_id}'
    return GENETIC_CODE_NAMES.get(n, f'NCBI table {n}')


def genetic_code_tooltip(table_id) -> str:
    """Tooltip pairing a displayed genetic-code name back to its raw
    NCBI table number — empty when there is no number to show."""
    if table_id is None:
        return ''
    try:
        n = int(table_id)
    except (TypeError, ValueError):
        return ''
    return f'NCBI translation table {n}'


def _severity_above(
    value: Optional[float], warning: float, danger: float,
) -> str:
    """Severity for a metric where a *higher* value is worse."""
    if value is None:
        return 'secondary'
    if value > danger:
        return 'danger'
    if value > warning:
        return 'warning'
    return 'success'


def _severity_warn_above(value: Optional[float], warning: float) -> str:
    """Two-tier variant of `_severity_above()` for a metric where a
    higher value is worse but never bad enough to warrant the
    danger/failure icon (CONSTITUTION principle 7) — `contig_count`,
    where even a fragmented assembly is a real, usable result."""
    if value is None:
        return 'secondary'
    if value > warning:
        return 'warning'
    return 'success'


def _severity_below(
    value: Optional[float], warning: float, danger: float,
) -> str:
    """Severity for a metric where a *lower* value is worse."""
    if value is None:
        return 'secondary'
    if value <= danger:
        return 'danger'
    if value <= warning:
        return 'warning'
    return 'success'


def render(
    metadata: dict,
    template_dir: Path,
    static_dir: Path,
    out_path: Path,
    params: Optional[dict] = None,
    nanoplot_raw_dir: Optional[Path] = None,
    nanoplot_clean_dir: Optional[Path] = None,
    organelle_map_svg: Optional[Path] = None,
    graph_svg: Optional[Path] = None,
    depth_json: Optional[Path] = None,
    annotation_gff: Optional[Path] = None,
    barcodes_fasta: Optional[Path] = None,
    assembly_fasta: Optional[Path] = None,
    workflow_start: Optional[str] = None,
) -> None:
    """Render a self-contained HTML report to `out_path`."""
    j2 = Environment(loader=FileSystemLoader(str(template_dir)))
    j2.filters['css_hash'] = css_hash
    j2.filters['genetic_code_name'] = genetic_code_name
    j2.filters['genetic_code_tooltip'] = genetic_code_tooltip
    template = j2.get_template('index.html')

    context = build_context(
        metadata,
        params=params or {},
        nanoplot_raw_dir=nanoplot_raw_dir,
        nanoplot_clean_dir=nanoplot_clean_dir,
        organelle_map_svg=organelle_map_svg,
        graph_svg=graph_svg,
        depth_json=depth_json,
        annotation_gff=annotation_gff,
        barcodes_fasta=barcodes_fasta,
        assembly_fasta=assembly_fasta,
        workflow_start=workflow_start,
    )
    context['static'] = get_static_file_contents(static_dir)

    rendered_html = template.render(**context)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(rendered_html)


def get_static_file_contents(static_dir: Path) -> dict:
    """Return static file contents keyed for injection into the
    template — CSS/JS inlined as text, images as base64 `data:` URIs
    (spec §6a.1's self-containment requirement)."""
    static_files = {}
    for root, _, files in os.walk(static_dir):
        root = Path(root)
        if root.name == 'css':
            static_files['css'] = [
                f'/* {f} */\n' + (root / f).read_text()
                for f in sorted(files)
            ]
        elif root.name == 'js':
            static_files['js'] = [
                f'/* {f} */\n' + (root / f).read_text()
                for f in sorted(files)
            ]
        elif root.name == 'img':
            static_files['img'] = {
                f: get_img_src(root / f)
                for f in sorted(files)
            }
    return static_files


def build_context(
    metadata: dict,
    params: dict,
    nanoplot_raw_dir: Optional[Path],
    nanoplot_clean_dir: Optional[Path],
    organelle_map_svg: Optional[Path],
    graph_svg: Optional[Path],
    annotation_gff: Optional[Path],
    barcodes_fasta: Optional[Path],
    workflow_start: Optional[str],
    assembly_fasta: Optional[Path] = None,
    depth_json: Optional[Path] = None,
) -> dict:
    status = metadata.get('sample_status')
    title = ORGANELLE_TITLES.get(metadata.get('organelle'), DEFAULT_TITLE)
    return {
        'title': title,
        'doc': doc_context(),
        'subtitle_html': REPORT_SUBTITLE_HTML,
        'sample_id': metadata.get('sample_id'),
        'metadata': metadata,
        'organelle_name': ORGANELLE_NAMES.get(
            metadata.get('organelle'), metadata.get('organelle') or '-'),
        'sample_status': status,
        'sample_status_label': STATUS_LABELS.get(status, status),
        'terminal': status in TERMINAL_STATUSES,
        'key_findings': key_findings(metadata),
        'warnings': build_warnings(metadata),
        'dedup_notice': dedup_notice(metadata),
        'tab_names': TAB_NAMES,
        'tab_templates': [TAB_TEMPLATES[name] for name in TAB_NAMES],
        'parameters': params,
        'facility': params.get('facility') or '-',
        'analyst_name': params.get('analyst_name') or '-',
        'wall_time': wall_time_context(workflow_start),
        'versions': (metadata.get('provenance') or {}).get(
            'tool_versions', {}),
        'organelle_map_svg': _read_svg(organelle_map_svg),
        'graph_svg': _read_svg(graph_svg),
        'diagnostic_notices': unavailable_diagnostics(metadata),
        'annotation_gff_src': _file_src(annotation_gff, 'text/plain'),
        'barcodes_fasta_src': _file_src(barcodes_fasta, 'text/plain'),
        'assembly_fasta_src': _file_src(assembly_fasta, 'text/plain'),
        'nanoplot_raw_src': _nanoplot_report_src(nanoplot_raw_dir),
        'nanoplot_clean_src': _nanoplot_report_src(nanoplot_clean_dir),
        'assembly_view': assembly_view(metadata),
        'depth_view': depth_view(metadata, depth_json),
        'validation_view': validation_view(metadata),
        'barcodes_view': barcodes_view(metadata, barcodes_fasta),
    }


def doc_context() -> dict:
    """Constants the documentation modals quote, so that no number or
    label is typed into a template."""
    return {
        'status_labels': STATUS_LABELS,
        'species_identity_threshold': SPECIES_IDENTITY_THRESHOLD,
        'pident_threshold': confidence.PIDENT_THRESHOLD,
        'qcovhsp_threshold': confidence.QCOVHSP_THRESHOLD,
        'confidence': {
            quadrant: {
                'label': label,
                'completeness': confidence.axis_severity(
                    quadrant, confidence.COMPLETENESS),
                'completeness_tooltip': confidence.axis_tooltip(
                    quadrant, confidence.COMPLETENESS),
                'reference': confidence.axis_severity(
                    quadrant, confidence.REFERENCE),
                'reference_tooltip': confidence.axis_tooltip(
                    quadrant, confidence.REFERENCE),
            }
            for quadrant, label in confidence.LABELS.items()
        },
    }


def _read_svg(path: Optional[Path]) -> Optional[str]:
    """The organelle map is inlined into the DOM, not an `<img>`, so
    43b's per-feature tooltips can bind to it. A missing or zero-byte
    SVG (today's stub — task 44 is out of scope here) renders as "not
    yet available" rather than raising (task 43a §4.3)."""
    if not path:
        return None
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return None
    return p.read_text()


def _file_src(path: Optional[Path], mime: str) -> Optional[str]:
    if not path:
        return None
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return None
    return file_data_uri(p, mime)


def _nanoplot_report_src(nanoplot_dir: Optional[Path]) -> Optional[str]:
    if not nanoplot_dir:
        return None
    path = Path(nanoplot_dir) / 'NanoPlot-report.html'
    if not path.is_file() or path.stat().st_size == 0:
        return None
    return file_data_uri(path, 'text/html')


# ---------------------------------------------------------------------------
# Wall time (task 43b §2.1 item 3) — restored from the deleted
# boilerplate component with a real data source: `workflow.start`
# passed through COLLATE as a CLI argument, end time taken at render.
# ---------------------------------------------------------------------------


def wall_time_context(workflow_start: Optional[str]) -> dict:
    if not workflow_start:
        return {'start_time': None, 'end_time': None, 'duration': None}
    try:
        start = datetime.fromisoformat(workflow_start)
    except ValueError:
        return {'start_time': workflow_start, 'end_time': None,
                'duration': None}
    end = datetime.now()
    delta = max(end - start, timedelta(0))
    total_seconds = int(delta.total_seconds())
    hours, remainder = divmod(total_seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    return {
        'start_time': start.strftime('%Y-%m-%d %H:%M:%S'),
        'end_time': end.strftime('%Y-%m-%d %H:%M:%S'),
        'duration': f'{hours:02d}:{minutes:02d}:{seconds:02d}',
    }


# ---------------------------------------------------------------------------
# Key findings (spec §6a.1, CONSTITUTION.md principle 7) — the
# always-visible, negative-clarity-first summary. Every sample_status
# renders distinct text; no_assembly and no_barcode must never read as
# the same outcome, and low_coverage must never read as a failure
# (task 43a §7).
# ---------------------------------------------------------------------------


def key_findings(metadata: dict) -> list:
    status = metadata.get('sample_status')
    reason = metadata.get('sample_status_reason') or ''
    recovery = metadata.get('recovery') or {}
    completeness = recovery.get('completeness')

    input_size = _input_size_finding(metadata)

    if status == 'invalid_input':
        return [{
            'class': 'danger',
            'label': 'Outcome',
            'text': (
                'No analysis was run: the uploaded reads failed the '
                f'intake integrity check. {reason}'
            ),
        }, input_size]
    if status == 'fail':
        return [{
            'class': 'danger',
            'label': 'Outcome',
            'text': (
                'No organelle was assembled: the sample did not clear '
                f'the coverage gate’s hard minimum floor ({reason}).'
            ),
        }, input_size]
    if status == 'no_assembly':
        return [{
            'class': 'danger',
            'label': 'Outcome',
            'text': (
                'No organelle was assembled: recruited coverage cleared '
                'the gate, but no target contig was selected during '
                f'binning ({reason}).'
            ),
        }, input_size]

    findings = [
        input_size,
        *_assembly_outcome_finding(metadata),
        _coverage_finding(metadata),
        _annotation_finding(metadata),
        _barcode_count_finding(metadata),
    ]
    top_hit = _top_blast_hit_finding(metadata)
    if top_hit:
        findings.append(top_hit)

    if status == 'no_barcode':
        findings.append({
            'class': 'warning',
            'label': 'Outcome',
            'text': (
                'An organelle genome was assembled and annotated, but no '
                f'barcode locus passed validation ({reason}).'
            ),
        })
    elif status == 'low_coverage':
        text = (
            'This is a real recovery produced below the coverage '
            'warn floor — read it as a partial result with the '
            'caveats on the Validation tab, not as a degraded or '
            'failed one.'
        )
        if completeness == 'partial':
            text += ' ' + _partial_recovery_sentence(recovery)
        findings.append({'class': 'info', 'label': 'Outcome', 'text': text})
    elif completeness == 'partial':
        findings.append({
            'class': 'info', 'label': 'Outcome',
            'text': _partial_recovery_sentence(recovery) + (
                ' The recovered barcodes are real and usable. Read the '
                'result as incomplete, not failed.'),
        })
    elif completeness == 'unknown':
        findings.append({
            'class': 'secondary', 'label': 'Outcome',
            'text': (
                'Recovery completeness could not be assessed: '
                f"{recovery.get('unknown_reason')}."),
        })
    else:
        findings.append({
            'class': 'success', 'label': 'Outcome', 'text': 'Clean recovery.',
        })
    return findings


def _input_size_finding(metadata: dict) -> dict:
    files = (metadata.get('intake') or {}).get('files') or []
    sizes = [
        f['bytes'] for f in files
        if isinstance(f.get('bytes'), int)
        and not isinstance(f.get('bytes'), bool)
    ]
    text = '-'
    if sizes:
        text = format_bytes(sum(sizes))
        if len(files) > 1:
            text += f' ({len(files)} files)'
    return {'class': 'secondary', 'label': 'Input file size', 'text': text}


def _kb(bp: int) -> str:
    return f'{bp / 1000:g} kb'


LONG_TARGET = (
    'The organelle target is {length:,} bp, longer than the expected '
    '{expected}{collapsed}. It may be a chimera, an uncollapsed '
    'duplicate or a real expansion.'
)
LONG_TARGET_COLLAPSED = (
    ', even after its tandem copies were collapsed to one')


def expected_range_text(recovery: dict) -> str:
    low = recovery.get('expected_min_bp')
    high = recovery.get('expected_max_bp')
    if low is None:
        return 'unknown'
    if high is None:
        return f'≥ {_kb(low)}'
    return f'{low / 1000:g}–{_kb(high)}'


def long_target_text(metadata: dict) -> str:
    """One line saying the target is over-long, or '' when it is not.
    Mentions a tandem collapse, since the length is what remained after
    it."""
    recovery = metadata.get('recovery') or {}
    if 'target_long' not in (recovery.get('size_findings') or []):
        return ''
    contigs = (metadata.get('rotation') or {}).get('contigs') or []
    collapsed = any(
        (c.get('tandem') or {}).get('status') == 'collapsed'
        for c in contigs)
    return LONG_TARGET.format(
        length=recovery['target_length_bp'],
        expected=expected_range_text(recovery),
        collapsed=LONG_TARGET_COLLAPSED if collapsed else '')


def _partial_recovery_sentence(recovery: dict) -> str:
    clauses = []
    if 'target_short' in recovery['reasons']:
        clauses.append(
            f"the assembled target is {recovery['target_length_bp']:,} bp "
            f'against an expected {expected_range_text(recovery)}')
    missing = recovery['loci_not_found']
    if 'loci_not_found' in recovery['reasons']:
        clauses.append(
            f'{len(missing)} panel loci were not found '
            f"({', '.join(missing)})")
    return 'Partial recovery: ' + ', and '.join(clauses) + '.'


def _assembly_outcome_finding(metadata: dict) -> list:
    assembly = metadata.get('assembly') or {}
    n = assembly.get('contig_count')
    total_bp = assembly.get('total_bp')
    thresholds = KEY_FINDING_THRESHOLDS['contig_count']
    return [
        {
            'class': _severity_warn_above(n, thresholds['warning']),
            'label': 'Assembled contigs',
            'text': f'{n}' if n is not None else '-',
        },
        {
            'class': 'secondary',
            'label': 'Assembly size (all contigs)',
            'text': f'{total_bp:,} bp' if total_bp else '-',
        },
        *_target_length_finding(metadata),
    ]


def _target_length_finding(metadata: dict) -> list:
    recovery = metadata.get('recovery') or {}
    length = recovery.get('target_length_bp')
    if length is None:
        return []
    return [{
        'class': (
            'info' if 'target_short' in recovery.get('reasons', [])
            or long_target_text(metadata)
            else 'success'),
        'label': 'Organelle target length',
        'text': f'{length:,} bp (expected {expected_range_text(recovery)})',
    }]


def _coverage_finding(metadata: dict) -> dict:
    gate = (metadata.get('coverage') or {}).get('gate') or {}
    cov = gate.get('estimated_cov')
    severity = {
        'fail': 'danger', 'low_coverage': 'warning', 'ok': 'success',
    }.get(gate.get('status'), 'secondary')
    return {
        'class': severity,
        'label': 'Estimated coverage',
        'text': f'{cov}×' if cov is not None else '-',
    }


def _is_plant_mt_cds_only(annotation: dict) -> bool:
    """tRNA/rRNA calling exists for plant_pt (barrnap); only plant_mt
    still ships CDS-only."""
    return (
        annotation.get('assembly_target') == 'plant_mt'
        and annotation.get('status') == 'ok_cds_only'
    )


def _annotation_finding(metadata: dict) -> dict:
    annotation = metadata.get('annotation') or {}
    gene_n = (annotation.get('feature_counts') or {}).get('gene')
    severity = {
        'annotator_failed': 'danger',
        'no_features': 'danger',
        'ok_cds_only': 'warning',
        'ok': 'success',
    }.get(annotation.get('status'), 'secondary')
    return {
        'class': severity,
        'label': 'Annotated genes',
        'text': f'{gene_n}' if gene_n is not None else '-',
    }


def _barcode_count_finding(metadata: dict) -> dict:
    barcodes = metadata.get('barcodes') or {}
    loci = barcodes.get('loci') or []
    n_passed = barcodes.get('n_passed') or 0
    n_partial = barcodes.get('n_partial') or 0
    thresholds = KEY_FINDING_THRESHOLDS['barcode_pass_fraction']
    # Severity tracks full passes only — a partial is real but
    # incomplete, so it must not read as a full pass (§3.5).
    fraction = (n_passed / len(loci)) if loci else None
    text = f'{n_passed}/{len(loci)}' if loci else '-'
    if n_partial:
        text += f' (+{n_partial} partial)'
    return {
        'class': _severity_below(
            fraction, thresholds['warning'], thresholds['danger']),
        'label': 'Barcode loci passed',
        'text': text,
    }


def _top_blast_hit_finding(metadata: dict) -> Optional[dict]:
    hits = (metadata.get('homology') or {}).get('top_hits') or []
    if not hits:
        return None
    best = max(hits, key=lambda h: h.get('bitscore', 0))
    pident = best.get('pident')
    thresholds = KEY_FINDING_THRESHOLDS['top_hit_identity']
    return {
        'class': _severity_below(
            pident, thresholds['warning'], thresholds['danger']),
        'label': "Top BLAST hit",
        'text': (
            f'{pident:.2f}% — {best.get('stitle')}'
            if pident is not None
            else '-'
        ),
        # Presentation hint, not severity (§3.3) — the long stitle
        # value wraps over several lines at normal size; the template
        # applies a smaller font from this flag rather than matching
        # the label string.
        'compact': True,
    }


# ---------------------------------------------------------------------------
# Warnings mirror (task 43a §6, extended task 43b §3) — every entry
# carries text, severity and the tab it belongs to. Overview iterates
# this list so a warning never exists only behind the tab that owns
# it.
# ---------------------------------------------------------------------------


def dedup_notice(metadata: dict):
    """Plain-words notice that repeated read IDs were removed before
    analysis, or None when DEDUPLICATE did not run."""
    dedup = (metadata.get('intake') or {}).get('deduplication') or {}
    if not dedup.get('ran'):
        return None
    removed = dedup.get('removed') or 0
    total = dedup.get('records_in') or 0
    if total and total == 2 * removed:
        pattern = 'every read appeared twice'
    else:
        pattern = f'{removed:,} of {total:,} submitted reads'
    return (
        f'{removed:,} duplicate reads ({pattern}) were removed before '
        'analysis. Raw QC below describes the file as submitted.')


def build_warnings(metadata: dict) -> list:
    warnings = []
    status = metadata.get('sample_status')

    if status == 'low_coverage':
        warnings.append({
            'severity': 'warning',
            'tab': 'Validation',
            'text': (
                'This sample assembled below the coverage warn floor. '
                'Missing genes and fragmented contigs are expected, not '
                'a sign that something went wrong.'
            ),
        })

    recovery = metadata.get('recovery') or {}
    if 'target_short' in recovery.get('reasons', []):
        warnings.append({
            'severity': 'info',
            'tab': 'Assembly',
            'text': (
                f"The organelle target is {recovery['target_length_bp']:,} "
                f'bp, short of the expected '
                f'{expected_range_text(recovery)} — a partial recovery.'
            ),
        })
    long_target = long_target_text(metadata)
    if long_target:
        warnings.append({
            'severity': 'info',
            'tab': 'Assembly',
            'text': long_target,
        })
    if 'loci_not_found' in recovery.get('reasons', []):
        warnings.append({
            'severity': 'info',
            'tab': 'Validation',
            'text': (
                'Panel loci not found: '
                f"{', '.join(recovery['loci_not_found'])} — a partial "
                'recovery.'
            ),
        })

    gate = (metadata.get('coverage') or {}).get('gate') or {}
    if gate.get('coverage_basis') == 'total_recruited':
        # Task 46 §8 item 3 — 'warning', not 'info': this caveats a
        # number that is otherwise reported at face value, and the
        # Overview mirror must agree with the Validation tab it
        # mirrors (rule 18).
        warnings.append({
            'severity': 'warning',
            'tab': 'Validation',
            'text': (
                'The coverage estimate counts every recruited read in '
                'full, so it may over-state target depth '
                '(spec §2.1.6).'
            ),
        })

    unavailable = (metadata.get('read_qc') or {}).get('unavailable_reason')
    if unavailable:
        warnings.append({
            'severity': 'warning',
            'tab': 'Overview',
            'text': unavailable,
        })

    for name, text in unavailable_diagnostics(metadata).items():
        warnings.append({
            'severity': 'info',
            'tab': DIAGNOSTIC_TABS[name],
            'text': text,
        })

    annotation = metadata.get('annotation') or {}
    if annotation.get('status') == 'annotator_failed':
        warnings.append({
            'severity': 'danger',
            'tab': 'Assembly',
            'text': (
                f"The non-CDS annotator failed to run: "
                f"{annotation.get('reason')}"
            ),
        })
    if annotation.get('genetic_code_agreement') is False:
        warnings.append({
            'severity': 'warning',
            'tab': 'Validation',
            'text': (
                'ANNOTATE and EXTRACT_BARCODES selected different '
                'genetic-code tables for this sample — see the '
                'annotation cross-check section.'
            ),
        })
    crosscheck = annotation.get('cds_crosscheck') or {}
    if crosscheck.get('annotator_only'):
        warnings.append({
            'severity': 'warning',
            'tab': 'Validation',
            'text': (
                'miniprot and the non-CDS annotator disagree on one or '
                'more genes — see the cross-check table.'
            ),
        })

    if _is_plant_mt_cds_only(annotation):
        warnings.append({
            'severity': 'info',
            'tab': 'Assembly',
            'text': (
                'This annotation is CDS-only: tRNA/rRNA calling is not '
                'yet available for plant mitochondrial targets (spec §8 '
                'item 3).'
            ),
        })

    plastid = (
        (metadata.get('assembly') or {}).get('bin_metadata') or {}
    ).get('plastid_canonicalisation') or {}
    if plastid.get('branch') == 'canonical' and not plastid.get(
            'substitution_applied'):
        warnings.append({
            'severity': 'warning',
            'tab': 'Assembly',
            'text': (
                'The assembly graph shows a canonical quadripartite '
                'structure, but no taxonomic support — the substitution '
                'was withheld: '
                f"{plastid.get('substitution_withheld_reason')}"
            ),
        })

    for line in rotation_lines(metadata):
        if line['severity'] == 'warning':
            warnings.append({
                'severity': 'warning',
                'tab': 'Assembly',
                'text': line['text'],
            })

    if status == 'no_barcode':
        warnings.append({
            'severity': 'warning',
            'tab': 'Barcodes',
            'text': 'No barcode locus passed validation for this sample.',
        })

    top_hits = (metadata.get('homology') or {}).get('top_hits') or []
    if any(
        h.get('pident') is not None
        and h['pident'] < SPECIES_IDENTITY_THRESHOLD
        for h in top_hits
    ):
        warnings.append({
            'severity': 'info',
            'tab': 'Validation',
            'text': (
                'Top-hit identity is below the species-level threshold '
                f'({SPECIES_IDENTITY_THRESHOLD}%) — this flags a novel '
                'or under-represented taxon; it does not assign one.'
            ),
        })
    return warnings


# ---------------------------------------------------------------------------
# Assembly tab (task 43b §3.2)
# ---------------------------------------------------------------------------


ROTATION_ROTATED = 'Rotated to start at {gene}{rc}.'
ROTATION_FALLBACK = 'Rotated to start at {gene}{rc} \u2014 {first} not found.'
ROTATION_RC = ' (reverse-complemented)'
ROTATION_NO_ANCHOR = (
    'Not rotated: no anchor gene found; coordinates follow Flye\'s '
    'arbitrary origin.'
)
ROTATION_NOT_CIRCULAR = 'Not rotated: contig is linear.'
FRAME_LSC_NO_ANCHOR = (
    'LSC orientation not set: no anchor gene found; coordinates follow '
    'Flye\'s arbitrary choice.'
)
FRAME_BAD_JUNCTIONS = (
    'The assembly graph does not confirm how the plastome regions (LSC, '
    'IR, SSC) join. Sequence and genes at the region boundaries may be '
    'wrong; check the assembly graph.'
)
TANDEM_COLLAPSED = (
    'Flye assembled this contig as {copies} tandem copies of the genome '
    '({input_bp:,} bp). One copy was kept ({output_bp:,} bp){start}.'
)
TANDEM_COLLAPSED_START = ', starting at {gene}'
TANDEM_UNRESOLVED = (
    'This contig repeats itself (period {period:,} bp, {pct} % of '
    '{kmer}-mers) but the repeat does not tile the circle, so it was not '
    'collapsed. Length, gene order and barcodes may count some genes '
    'twice.'
)


def tandem_line(c: dict):
    """The report message for one contig's tandem result, or None."""
    tandem = c.get('tandem') or {}
    status = tandem.get('status')
    if status == 'collapsed':
        gene = c.get('anchor_gene')
        start = TANDEM_COLLAPSED_START.format(gene=gene) if gene else ''
        return {
            'text': TANDEM_COLLAPSED.format(
                copies=tandem.get('copies'),
                input_bp=c.get('input_length_bp') or 0,
                output_bp=c.get('length_bp') or 0,
                start=start),
            'severity': 'info',
        }
    if status == 'unresolved':
        params = tandem.get('params') or {}
        return {
            'text': TANDEM_UNRESOLVED.format(
                period=tandem.get('period_bp') or 0,
                pct=round((tandem.get('support') or 0) * 100),
                kmer=params.get('kmer')),
            'severity': 'warning',
        }
    return None


def frame_lines(frame: dict) -> list:
    """Warnings for a reoriented plastome: no LSC anchor gene, or graph
    links that do not support its junctions. Success adds no message."""
    texts = []
    if frame.get('lsc') == 'no_anchor':
        texts.append(FRAME_LSC_NO_ANCHOR)
    if frame.get('junctions') == 'link_inconsistent':
        texts.append(FRAME_BAD_JUNCTIONS)
    return [{'text': text, 'severity': 'warning'} for text in texts]


def rotation_lines(metadata: dict) -> list:
    """Messages per circular target contig: its rotation (task 76 §3.5)
    and any tandem collapse (task 75), or a plastome's orientation
    warnings; nothing for targets with none configured."""
    rotation = metadata.get('rotation') or {}
    if rotation.get('plant_pt_frame'):
        return frame_lines(rotation['plant_pt_frame'])
    multi = len(rotation.get('contigs') or []) > 1
    lines = []
    for c in rotation.get('contigs') or []:
        found = []
        status = c.get('status')
        if status == 'rotated':
            rc = ROTATION_RC if c.get('reverse_complemented') else ''
            gene = c.get('anchor_gene')
            if c.get('fallback'):
                anchors = c.get('anchors') or rotation.get('anchors') or []
                text = ROTATION_FALLBACK.format(
                    gene=gene, rc=rc, first=anchors[0] if anchors else '')
            else:
                text = ROTATION_ROTATED.format(gene=gene, rc=rc)
            found.append({'text': text, 'severity': 'info'})
        elif status == 'no_anchor':
            found.append(
                {'text': ROTATION_NO_ANCHOR, 'severity': 'warning'})
        elif status == 'not_circular':
            found.append(
                {'text': ROTATION_NOT_CIRCULAR, 'severity': 'info'})
        tandem = tandem_line(c)
        if tandem:
            found.append(tandem)
        for line in found:
            if multi:
                line['text'] = f"{c.get('contig_id')}: {line['text']}"
            lines.append(line)
    return lines


def assembly_view(metadata: dict) -> dict:
    assembly = metadata.get('assembly') or {}
    bin_metadata = assembly.get('bin_metadata') or {}
    classifications = {
        c.get('contig_id'): c.get('classification')
        for c in bin_metadata.get('contigs') or []
    }
    contigs = []
    for c in assembly.get('contigs') or []:
        cls = classifications.get(c.get('contig'))
        contigs.append({
            **c,
            'bucket': contig_bucket.contig_bucket(cls),
        })

    annotation = metadata.get('annotation') or {}
    cds_scores = sorted(
        annotation.get('cds_scores') or [],
        key=lambda s: (s.get('seqid') or '', s.get('start') or 0),
    )
    scored = [_score_row(s) for s in cds_scores]

    target_bp = sum(
        c.get('length') or 0 for c in contigs if c['bucket'] == 'target'
    )

    return {
        'contigs': contigs,
        'target_bp': target_bp or None,
        'coverage_chart': _coverage_chart_data(
            contigs, assembly.get('depth')),
        'bucket_legend': contig_bucket.bucket_legend(),
        # Assembly graph colour key (task 52 §3.7) — the three binning
        # buckets plus the graph-only 'mixed' and 'unknown' states, so
        # the template has no bucket hex of its own to hardcode.
        'graph_colour_key': contig_bucket.bucket_legend() + [
            {
                'key': 'mixed', 'name': 'Mixed (multiple buckets)',
                'color': contig_bucket.MIXED_COLOUR,
            },
            {
                'key': 'unknown', 'name': 'Unknown (unclassified)',
                'color': annotate_graph_svg.DISPLAY_COLOUR,
            },
        ],
        'rotation': rotation_lines(metadata),
        'long_target': long_target_text(metadata),
        'plastid': (bin_metadata or {}).get('plastid_canonicalisation'),
        'target_source': bin_metadata.get('target_source'),
        'cds_scores': scored,
        'cds_only': _is_plant_mt_cds_only(annotation),
        'known_gaps': annotation.get('non_cds_known_gaps') or [],
        'annotator_failed': annotation.get('status') == 'annotator_failed',
        'n_secondary_loci': len(annotation.get('secondary_loci') or []),
        'secondary_loci': secondary_rows(annotation),
    }


def secondary_rows(annotation: dict) -> list:
    """Secondary loci for the annotation statistics modal, each joined
    to its annotated primary's coordinates through ``cds_scores``."""
    primaries = {
        s['id']: s for s in annotation.get('cds_scores') or []
        if s.get('id')
    }
    rows = []
    for sec in annotation.get('secondary_loci') or []:
        primary = primaries.get(sec.get('primary_mrna_id'))
        rows.append({
            **sec,
            'primary_start': primary.get('start') if primary else None,
            'primary_end': primary.get('end') if primary else None,
        })
    return rows


def _read_depth_json(path: Optional[Path]) -> dict:
    """TARGET_DEPTH's depth.json, or {} when absent or unreadable."""
    if not path or not Path(path).is_file():
        return {}
    try:
        return json.loads(Path(path).read_text())
    except json.JSONDecodeError:
        return {}


def depth_view(
    metadata: dict, depth_json: Optional[Path],
) -> Optional[dict]:
    """The read-depth charts, one track per target contig, or None when
    there is no track to draw."""
    depth = _read_depth_json(depth_json)
    if not depth.get('contigs'):
        return None
    bin_metadata = (
        metadata.get('assembly') or {}).get('bin_metadata') or {}
    gate = (metadata.get('coverage') or {}).get('gate') or {}
    low_depth = depth.get('low_depth_threshold')
    fraction = depth.get('subsample_fraction')
    return {
        'tracks': [
            {
                **contig,
                'low_depth': low_depth,
                'badges': _depth_badges(contig, low_depth, gate),
                'bands': _plastome_bands(bin_metadata, contig['length']),
            }
            for contig in depth['contigs']
        ],
        'subsampled_pct': (
            round(100 * fraction, 1)
            if fraction is not None and fraction < 1 else None),
        'filters': depth.get('filters') or {},
    }


def _depth_badges(contig: dict, low_depth: float, gate: dict) -> list:
    """One contig's depth statistics as badges, each with a severity
    class and an explanation that states its cutoffs."""
    median, p5, p95 = contig['median'], contig['p5'], contig['p95']
    fail, warn = gate.get('hard_min_required'), gate.get('warn_threshold')
    runs = contig['zero_depth_runs']
    uncovered = sum(end - start + 1 for start, end in runs)
    low_fraction = contig['low_depth_fraction']
    spread = max(median / p5, p95 / median) if p5 else math.inf

    has_floors = fail is not None and warn is not None
    median_info = (
        'Half of the positions have at least this many reads.')
    if has_floors:
        median_info += (
            f' Yellow at {warn:g}× or less, red at {fail:g}× or less: the '
            'warn and fail floors of the coverage gate.')
    limits = DEPTH_BADGE_THRESHOLDS
    low, zero = limits['low_depth_fraction'], limits['uncovered_bp']
    uncovered_info = 'Positions that no counted read covers.'
    if runs:
        uncovered_info += (
            f' Here they form {len(runs)} '
            f"stretch{'es' if len(runs) != 1 else ''}, shaded red in the "
            'chart.')
    return [
        {
            'class': (
                _severity_below(median, warn, fail)
                if has_floors else 'secondary'),
            'text': f'Median: {median:g}×',
            'info': median_info,
        },
        {
            'class': _severity_above(spread, **limits['spread']),
            'text': f'90% range: {p5:g}–{p95:g}×',
            'info': (
                'The middle 90% of positions fall in this range (5th to '
                '95th percentile). A narrow range means even depth. Yellow '
                'when either end is more than '
                f"{limits['spread']['warning']:g} times above or below the "
                f"median, red for more than {limits['spread']['danger']:g} "
                'times. A wide range is normal at very low depth.'),
        },
        {
            'class': _severity_above(low_fraction, **low),
            'text': f'<{low_depth:g}×: {100 * low_fraction:.1f}%',
            'info': (
                f'Share of positions with fewer than {low_depth:g} reads, '
                'where the sequence is less reliable. Yellow above '
                f"{100 * low['warning']:g}%, red above "
                f"{100 * low['danger']:g}%."),
        },
        {
            'class': _severity_above(uncovered, **zero),
            'text': f'Zero coverage: {uncovered:,} bp',
            'info': (
                f'{uncovered_info} A gap may be a wrong join. Yellow above '
                f"{zero['warning']} bp, red above {zero['danger']} bp."),
        },
    ]


def _plastome_bands(bin_metadata: dict, length: int) -> list:
    """LSC / IRb / SSC / IRa spans in the organelle map's colours, or []
    unless this is a plastome with recorded region lengths."""
    segments = organelle_map.plastid_segments(bin_metadata, length)
    if segments is None:
        return []
    return [
        {
            'name': s['name'], 'start': s['start'], 'end': s['end'],
            'color': organelle_map.segment_colour(s['name']),
        }
        for s in organelle_map.segment_ring(segments, 'path1')
    ]


def _coverage_chart_data(contigs: list, depth: Optional[dict] = None) -> dict:
    """Bars for the per-contig coverage chart: one per target/secondary
    contig, then a single summary bar for all off-target contigs.

    `mapped` holds this workflow's own median depth per target contig. A
    plastome rebuilt from the graph has a name Flye never reported, so it
    gets a row with no Flye bar."""
    mapped = [
        {'label': c['contig'], 'median': c['median']}
        for c in (depth or {}).get('per_contig') or []
    ]
    contigs = [c for c in contigs if c.get('coverage') is not None]
    bars = []
    for bucket in contig_bucket.BUCKET_ORDER:
        members = [c for c in contigs if c['bucket'] == bucket]
        if bucket == OFF_TARGET_BUCKET:
            if members:
                bars.append(_off_target_summary(members))
            continue
        bars.extend(
            {
                'label': c.get('contig'),
                'bucket': bucket,
                'coverage': c['coverage'],
            }
            for c in members
        )
    return {
        'bars': bars,
        'mapped': mapped,
        'log_scale': _use_log_scale(
            bars + [{'coverage': m['median']} for m in mapped]),
    }


def _use_log_scale(bars: list) -> bool:
    """True when the smallest plotted value (including whiskers) is
    under LOG_SCALE_RATIO of the largest (so also when a value is 0)."""
    values = []
    for bar in bars:
        values.extend(
            bar[k] for k in ('coverage', 'min', 'max') if k in bar)
    if not values or max(values) <= 0:
        return False
    return min(values) / max(values) < LOG_SCALE_RATIO


def _off_target_summary(contigs: list) -> dict:
    """Summarises off-target contigs as one bar record: length-weighted
    mean (plain mean if any length is missing), min, max and median."""
    coverages = [c['coverage'] for c in contigs]
    lengths = [c.get('length') for c in contigs]
    weighted = all(length is not None for length in lengths)
    total_bp = sum(length or 0 for length in lengths)
    if weighted and total_bp > 0:
        mean = sum(c * n for c, n in zip(coverages, lengths)) / total_bp
    else:
        weighted = False
        mean = statistics.mean(coverages)
    n = len(contigs)
    return {
        'label': OFF_TARGET_LABEL_FORMAT.format(
            label=contig_bucket.BUCKET_LABELS[OFF_TARGET_BUCKET],
            n=n,
            noun='contig' if n == 1 else 'contigs',
        ),
        'bucket': OFF_TARGET_BUCKET,
        'coverage': mean,
        'min': min(coverages),
        'max': max(coverages),
        'median': statistics.median(coverages),
        'n': n,
        'total_bp': total_bp if weighted else None,
        'weighted': weighted,
    }


def _score_row(score: dict) -> dict:
    quadrant = confidence.classify(score.get('pident'), score.get('qcovhsp'))
    return {
        **score,
        'quadrant': quadrant,
        'quadrant_label': confidence.label(quadrant),
        'quadrant_description': confidence.description(quadrant),
        'completeness_severity': confidence.axis_severity(
            quadrant, confidence.COMPLETENESS),
        'completeness_tooltip': confidence.axis_tooltip(
            quadrant, confidence.COMPLETENESS),
        'reference_severity': confidence.axis_severity(
            quadrant, confidence.REFERENCE),
        'reference_tooltip': confidence.axis_tooltip(
            quadrant, confidence.REFERENCE),
    }


# ---------------------------------------------------------------------------
# Validation tab (task 43b §3.3)
# ---------------------------------------------------------------------------


def validation_view(metadata: dict) -> dict:
    coverage = metadata.get('coverage') or {}
    gate = coverage.get('gate') or {}
    estimate = coverage.get('estimate') or {}
    homology = metadata.get('homology') or {}
    annotation = metadata.get('annotation') or {}
    top_hits = [
        {**h, 'below_species_threshold': (
            h.get('pident') is not None
            and h['pident'] < SPECIES_IDENTITY_THRESHOLD
        )}
        for h in homology.get('top_hits') or []
    ]
    flye_depth = _flye_depth(metadata)
    mapped_depth = (metadata.get('assembly') or {}).get('depth') or {}
    raw_crosscheck = annotation.get('cds_crosscheck')
    return {
        'gate': gate,
        'coverage_basis_text': _coverage_basis_text(gate),
        'estimate': estimate,
        'top_hits': top_hits,
        'cds_crosscheck': _crosscheck_view(raw_crosscheck),
        'genetic_code_annotate': annotation.get('genetic_code_annotate'),
        'genetic_code_cds': annotation.get('genetic_code_cds'),
        'genetic_code_agreement': annotation.get('genetic_code_agreement'),
        'flye_depth': flye_depth,
        'charts': _validation_charts(
            gate, estimate, metadata.get('read_qc') or {}, flye_depth,
            mapped_depth.get('sample_median')),
    }


def _coverage_basis_text(gate: dict) -> Optional[str]:
    """One line naming what the deciding estimate counted. Where that is
    aligned bases and whole reads would read materially higher, both
    figures are given. `None` when the basis was not recorded."""
    basis = gate.get('coverage_basis')
    if basis not in COVERAGE_BASIS_TEXT:
        return None
    cov = gate.get('estimated_cov')
    text = f'Estimated {cov}× from {COVERAGE_BASIS_TEXT[basis]}'
    whole = (gate.get('estimated_cov_by_basis') or {}).get('target_assigned')
    if (
        basis == 'target_aligned'
        and whole
        and whole >= cov * WHOLE_READ_RATIO
    ):
        text += f'; {whole}× counting whole reads'
    return f'{text}.'


def _crosscheck_view(raw_crosscheck: Optional[dict]) -> Optional[dict]:
    """Normalises `cds_crosscheck`'s `agreed`/`miniprot_only`/
    `annotator_only` buckets into template-ready display names, so the
    template never has to branch on shape itself. `agreed`/
    `miniprot_only` are each either a flat raw-name list
    (`annotate_summary.cds_crosscheck()`'s own output, or what unit
    tests pass directly) or a `{'raw': [...], 'canonical': [...]}`
    pair (once `collate.py`'s `with_canonical_names()` has paired them
    up, §5.3) — rendering the dict itself (iterating its keys) is the
    "Raw"/"Canonical" badge bug this fixes."""
    if not raw_crosscheck:
        return None
    return {
        'agreed': _crosscheck_names(raw_crosscheck.get('agreed')),
        'miniprot_only': _crosscheck_names(
            raw_crosscheck.get('miniprot_only')),
        'annotator_only': _crosscheck_annotator_only(
            raw_crosscheck.get('annotator_only')),
        'coordinate_conflicts_count': len(
            raw_crosscheck.get('coordinate_conflicts') or []),
    }


def _crosscheck_names(bucket) -> list:
    """Flattens an `agreed`/`miniprot_only` bucket into
    `{'display', 'raw'}` dicts. `raw` is only set when it differs from
    the canonical display name, so the template only shows an "also
    called" tooltip when there's actually something to say."""
    if not bucket:
        return []
    if isinstance(bucket, dict):
        raw_names = bucket.get('raw') or []
        canonical_names = bucket.get('canonical') or raw_names
        return [
            {'display': canonical, 'raw': raw if raw != canonical else None}
            for raw, canonical in zip(raw_names, canonical_names)
        ]
    return [{'display': name, 'raw': None} for name in bucket]


def _crosscheck_annotator_only(entries) -> list:
    """Normalises `cds_crosscheck.annotator_only` entries — each is
    `{'gene', 'reason'}` from `rescue_annotator_only()`'s `held_back`,
    or additionally carries `'canonical'` once `collate.py`'s
    `with_canonical_names()` has run over it (§5.3)."""
    return [
        {
            'display': entry.get('canonical') or entry['gene'],
            'raw': (
                entry['gene']
                if entry.get('canonical')
                and entry['canonical'] != entry['gene'] else None
            ),
            'reason': entry['reason'],
            'reason_text': ANNOTATOR_ONLY_REASONS.get(
                entry['reason'],
                f"Unrecognised reason: {entry['reason']}."),
        }
        for entry in entries or []
    ]


def _validation_charts(
    gate: dict, estimate: dict, read_qc: dict,
    flye_depth: Optional[dict], mapped_median: Optional[float],
) -> dict:
    """Labelled bars for the Validation tab's two charts. A figure the
    sample lacks stays `None`, never a fabricated zero, so the chart
    leaves that bar out instead of drawing a confident zero-height bar
    (CONSTITUTION principle 7)."""
    return {
        'bases': _bases_bars(gate, read_qc),
        'coverage': {
            **_coverage_bars(gate, estimate, flye_depth, mapped_median),
            'floors': {
                'hard_min': gate.get('hard_min_required'),
                'warn': gate.get('warn_threshold'),
                'max': gate.get('max_allowed'),
            },
        },
    }


def _bases_bars(gate: dict, read_qc: dict) -> dict:
    """Raw → clean → recruited bases, in Mb. Each stage is a true
    subset of the one before (CHOPPER + FILTLONG, then RECRUIT), so
    each drop between bars is attributable to exactly one stage."""
    raw = (read_qc.get('raw') or {}).get('number_of_bases')
    clean = (read_qc.get('clean') or {}).get('number_of_bases')
    recruited = gate.get('total_recruited_bases')
    return {
        'labels': ['Raw', 'Clean', 'Recruited'],
        'values': [_to_mb(n) for n in (raw, clean, recruited)],
    }


def _to_mb(n) -> Optional[float]:
    return None if n is None else round(n / BASES_PER_MB, 2)


def _coverage_bars(
    gate: dict, estimate: dict, flye_depth: Optional[dict],
    mapped_median: Optional[float] = None,
) -> dict:
    """Recruited estimate, then the post-subsample estimate when
    subsampling ran (same basis, scaled by the realised fraction), then
    Flye's depth per selected target contig. A single target contig is
    labelled plainly "Assembled"; several keep their contig IDs so each
    contig's depth stays identifiable (task 54 §4.2). Last, the median
    depth of the assembled reads mapped back onto the target."""
    labels = ['Recruited']
    values = [gate.get('estimated_cov')]
    if estimate.get('subsampled'):
        labels.append('Subsampled')
        values.append(estimate.get('post_subsample_cov'))
    contigs = (flye_depth or {}).get('contigs') or []
    coverages = (flye_depth or {}).get('coverages') or []
    if len(contigs) == 1:
        labels.append('Assembled')
        values.append(coverages[0])
    else:
        for contig, cov in zip(contigs, coverages):
            labels.append(f'Assembled ({contig})')
            values.append(cov)
    if mapped_median is not None:
        labels.append('Mapped (median)')
        values.append(mapped_median)
    return {'labels': labels, 'values': values}


def _flye_depth(metadata: dict) -> Optional[dict]:
    """Flye's own mean coverage on the contig(s) actually selected as
    the target (task 46 §9) — read against `bin_metadata.
    contigs_selected`, distinct from the gate's recruited-read
    estimate above it. `None` for `fail` / `no_assembly`, which have
    no selected contig — the template renders that as `-`, never `0`
    (a measured zero depth would be a false claim)."""
    bin_metadata = (metadata.get('assembly') or {}).get(
        'bin_metadata') or {}
    selected = bin_metadata.get('contigs_selected') or []
    if not selected:
        return None
    coverage_by_contig = {
        c.get('contig'): c.get('coverage')
        for c in (metadata.get('assembly') or {}).get('contigs') or []
    }
    return {
        'contigs': selected,
        'coverages': [coverage_by_contig.get(cid) for cid in selected],
    }


# ---------------------------------------------------------------------------
# Barcodes tab (task 43b §3.4)
# ---------------------------------------------------------------------------


RECOVERED_STATUSES = ('pass', 'partial')


def barcodes_view(
    metadata: dict, barcodes_fasta: Optional[Path] = None,
) -> dict:
    barcodes = metadata.get('barcodes') or {}
    loci = barcodes.get('loci') or []
    sequences = _parse_fasta(barcodes_fasta)
    recovered = [
        {
            **locus,
            'sequence': sequences.get(_barcode_id(locus), ''),
            'is_partial': locus.get('status') == 'partial',
            'partial_explanation': (
                BARCODE_PARTIAL_EXPLANATION
                if locus.get('status') == 'partial' else ''
            ),
            'frame_explanation': (
                BARCODE_FRAME_EXPLANATION
                if locus.get('frame_ok') == 'false' else ''
            ),
            **_primer_locus_view(locus),
        }
        for locus in loci if locus.get('status') in RECOVERED_STATUSES
    ]
    dropped = [
        {
            **locus,
            'reason_text': BARCODE_DROPOUT_REASONS.get(
                locus.get('reason'), locus.get('reason') or 'Unknown.'),
            **_primer_locus_view(locus),
        }
        for locus in loci if locus.get('status') not in RECOVERED_STATUSES
    ]
    return {
        'recovered': recovered,
        'dropped': dropped,
        'n_passed': barcodes.get('n_passed'),
        'n_partial': barcodes.get('n_partial'),
        'n_total': len(loci),
    }


def _cds_label(locus: dict) -> str:
    """Whether a CDS barcode is the whole gene. Bundles written before
    ``reference_coverage`` was recorded read plain "CDS"."""
    if locus.get('status') == 'partial':
        return BARCODE_PARTIAL_CDS
    coverage = locus.get('reference_coverage')
    if not coverage:
        return BARCODE_CDS
    return (
        BARCODE_FULL_CDS
        if float(coverage) >= BARCODE_FULL_CDS_MIN_COVERAGE
        else BARCODE_PARTIAL_CDS)


def _primer_locus_view(locus: dict) -> dict:
    """Extra display fields for a primer-defined barcode. Bundles written
    before the panel had any carry no ``method``."""
    if locus.get('method') != BARCODE_METHOD_PRIMERS:
        return {
            'is_primer_defined': False, 'region_label': _cds_label(locus)}
    names = {'region': locus['region'], 'gene': locus['gene']}
    primers = [
        {
            'direction': side.capitalize(),
            'name': locus[f'{side}_primer'],
            'sequence': locus.get(f'{side}_primer_seq', ''),
            'start': locus[f'{side}_start'],
            'end': locus[f'{side}_end'],
            'mismatches': locus[f'{side}_mismatches'],
        }
        for side in ('forward', 'reverse')
    ]
    return {
        'is_primer_defined': True,
        'region_label': next(
            (label for word, label in BARCODE_REGION_LABELS.items()
             if word in locus['region']), locus['region']),
        'region_explanation': BARCODE_REGION_EXPLANATION.format(**names),
        'overlap_warning': (
            BARCODE_NO_GENE_OVERLAP_EXPLANATION.format(**names)
            if locus['gene_overlap'] == 'false' else ''),
        'primers': primers,
        'n_weaker': int(locus['weaker_products_ignored']),
    }


def _barcode_id(locus: dict) -> str:
    return (
        f"{locus.get('gene')}_{locus.get('seqid')}_"
        f"{locus.get('start')}_{locus.get('end')}"
    )


def _parse_fasta(path: Optional[Path]) -> dict:
    if not path:
        return {}
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return {}
    sequences = {}
    current_id = None
    chunks: list = []
    for line in p.read_text().splitlines():
        if line.startswith('>'):
            if current_id is not None:
                sequences[current_id] = ''.join(chunks)
            # Standard FASTA semantics: the ID is the first
            # whitespace-separated token; anything after it (e.g. a
            # partial's `partial=... source=...` description, §3.4) is
            # not part of the key.
            current_id = line[1:].strip().split()[0]
            chunks = []
        else:
            chunks.append(line.strip())
    if current_id is not None:
        sequences[current_id] = ''.join(chunks)
    return sequences
