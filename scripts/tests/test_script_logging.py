"""What the bin/ scripts log.

Cases:
  1. Every script logs a start and a finish line, and nothing on its
     stderr departs from the shared format.
  2. Input that is skipped or treated as absent gives a warning, and the
     returned data is the usable remainder.
  3. Submitter free text does not reach the log.
"""

import contextlib
import gzip
import json
import logging
import random
import re
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
BIN_DIR = REPO_ROOT / 'bin'
ASSETS = REPO_ROOT / 'assets'
sys.path.insert(0, str(BIN_DIR))

import annotate_graph_svg  # noqa: E402
import annotate_summary  # noqa: E402
import annotation_gff  # noqa: E402
import annotation_scores  # noqa: E402
import bin_target  # noqa: E402
import collate  # noqa: E402
import contig_bucket  # noqa: E402
import coverage_gate  # noqa: E402
import intake_reads  # noqa: E402
import locus_panel  # noqa: E402
import organelle_map  # noqa: E402
import parse_samplesheet  # noqa: E402
import plastid_canonicalise  # noqa: E402
import recruit_filter  # noqa: E402
import rotate_target  # noqa: E402
import run_report  # noqa: E402
import select_genetic_code  # noqa: E402
import target_depth  # noqa: E402
import translate_annotation_cds  # noqa: E402
import validate_barcodes  # noqa: E402
from report.utils import describe_schema_error  # noqa: E402
from src import logs  # noqa: E402

SAMPLE = 'S1'
CONTIG = 'contig_1'
SEQUENCE = 'ATG' + 'GCA' * 98 + 'TAA'
FREE_TEXT = 'submitter-free-text'
LOG_LINE = re.compile(
    r'\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ (INFO|WARNING|ERROR) '
    r'(?P<script>\w+) \[(?P<sample>\S+)\] \S.*')

MRNA = (
    f'{CONTIG}\tminiprot\tmRNA\t1\t{len(SEQUENCE)}\t500\t+\t.\t'
    'ID=MP1;Identity=0.9000;Target=NC_1_COX1 1 100')
CDS = (
    f'{CONTIG}\tminiprot\tCDS\t1\t{len(SEQUENCE)}\t500\t+\t0\tParent=MP1')


@pytest.fixture(autouse=True)
def restore_logging():
    """Undo a script's configure() after each test."""
    hook, level = sys.excepthook, logging.getLogger().level
    yield
    sys.excepthook = hook
    logging.getLogger().setLevel(level)
    while logs._handlers:
        handler = logs._handlers.pop()
        logging.getLogger().removeHandler(handler)
        handler.close()


@pytest.fixture
def write(tmp_path):
    """Write text, a list of lines or a JSON object to a named file."""
    def _write(name, content):
        if isinstance(content, dict):
            content = json.dumps(content)
        elif isinstance(content, list):
            content = '\n'.join(content) + '\n'
        path = tmp_path / name
        path.write_text(content)
        return path
    return _write


# ---------------------------------------------------------------------------
# 1. Every script
# ---------------------------------------------------------------------------

def locus_panel_args(write):
    return [ASSETS / 'loci.json']


def parse_samplesheet_args(write):
    return ['--samplesheet', write('s.csv', [
        'sample_id,assembly_target,reads,sample_info',
        f'S1,animal_mt,az://box/a.fastq.gz,{FREE_TEXT}',
    ]), '--out', 'out.json']


def intake_reads_args(write):
    return [
        '--reads', write('a.fastq', ['@r1', 'ACGT', '+', 'IIII']),
        '--out-reads', 'out.fastq.gz', '--out-status', 'intake.json']


def recruit_filter_args(write):
    return ['--paf', write('a.paf', ''), '--out', 'ids.txt']


def coverage_gate_args(write):
    write('animal_mt.mmi', '')
    with gzip.open(write('a.fastq.gz', ''), 'wt') as fh:
        fh.write('@r1\nACGT\n+\nIIII\n')
    return [
        '--reads', 'a.fastq.gz', '--assembly-target', 'animal_mt',
        '--ref-dir', '.', '--basis', 'read', '--nominal-size', '1',
        '--hard-min-cov', '1', '--warn-cov', '2', '--max-cov', '100',
        '--seed', '1', '--out-fastq', 'gated.fastq.gz']


def bin_target_args(write):
    rng = random.Random(1)
    seq = ''.join(rng.choice('ACGT') for _ in range(3000))
    write('animal_mt.mmi', ['>ref', seq])
    return [
        '--assembly', write('assembly.fasta', [f'>{CONTIG}', seq]),
        '--assembly-info', write('info.txt', [f'{CONTIG}\t3000\t50\tN']),
        '--gfa', write('a.gfa', 'H\tVN:Z:1.0\n'), '--ref-dir', '.',
        '--assembly-target', 'animal_mt', '--genetic-codes', '5',
        '--min-identity', '70', '--min-aligned-frac', '0.15',
        '--emit', 'all', '--max-contigs', '5',
        '--low-coverage-fraction', '0.1', '--sibling-warn-fraction', '0.3',
        '--out-target', 'target.fasta',
        '--out-secondaries', 'secondaries.tsv',
        '--out-metadata', 'bin_metadata.json']


def rotate_target_args(write):
    return [
        '--target-fasta', write('t.fasta', [f'>{CONTIG}', SEQUENCE]),
        '--bin-metadata', write('bin.json', {'contigs': [{
            'contig_id': CONTIG, 'circular': False,
            'circular_method': None}]}),
        '--out-fasta', 'rotated.fasta', '--out-json', 'rotation.json']


def select_genetic_code_args(write):
    return [
        '--candidate', f'5:{write("cds.5.gff", [MRNA, CDS])}',
        '--max-intron', '0', '--out-gff', 'cds.gff', '--out-json', 'gc.json']


def validate_barcodes_args(write):
    return [
        '--cds-gff', write('cds.gff', [MRNA, CDS]),
        '--target-fasta', write('t.fasta', [f'>{CONTIG}', SEQUENCE]),
        '--assembly-target', 'animal_mt',
        '--locus-panel', ASSETS / 'loci.json',
        '--gene-sets', ASSETS / 'organelle_gene_sets.json',
        '--genetic-codes', '5', '--min-identity', '0.5',
        '--out-fasta', 'barcodes.fasta', '--out-coords', 'coords.tsv',
        '--out-tsv', 'validation.tsv']


def annotate_summary_args(write):
    return [
        '--cds-gff', write('cds.gff', [MRNA, CDS]),
        '--assembly-target', 'animal_mt',
        '--gene-sets', ASSETS / 'organelle_gene_sets.json',
        '--out-gff', 'merged.gff', '--out-summary', 'summary.json']


def translate_annotation_cds_args(write):
    return [
        '--merged-gff', write('merged.gff', [MRNA, CDS]),
        '--target-fasta', write('t.fasta', [f'>{CONTIG}', SEQUENCE]),
        '--annotation-summary', write('s.json', {'genetic_code_cds': 5}),
        '--out-dir', 'queries']


def annotation_scores_args(write):
    return [
        '--merged-gff', write('merged.gff', [MRNA, CDS]),
        '--annotation-summary', write('s.json', {}),
        '--blast-tsv', write('blast.tsv', ''),
        '--out-gff', 'scored.gff', '--out-summary', 'scored.json']


def allocate_args(write):
    return [
        'allocate', '--gfa', write('a.gfa', 'S\tedge_1\t*\n'),
        '--out', 'sentinels.csv']


def annotate_args(write):
    return [
        'annotate', '--svg', write('raw.svg', '<svg></svg>'),
        '--sentinels', write('s.csv', 'name,color\n'), '--out', 'graph.svg']


def organelle_map_args(write):
    return ['--gff', write('a.gff', [MRNA, CDS]), '--out', 'map.svg']


def target_depth_args(write):
    return [
        '--reads', 'r.fq', '--coverage-json', write('coverage.json', {}),
        '--target-fasta', write('t.fasta', [f'>{CONTIG}', SEQUENCE]),
        '--bin-metadata', write('bin.json', {}),
        '--min-aligned-bp', 1000, '--min-read-fraction', 0.5,
        '--min-identity', 80, '--circular-overhang-bp', 10,
        '--low-depth', 10, '--windows', 10, '--out-json', 'depth.json']


def collate_args(write):
    return [
        '--meta-json', write('meta.json', {
            'sample_id': SAMPLE, 'assembly_target': 'animal_mt',
            'sample_info': FREE_TEXT, 'sample_type': '',
            'sample_receipt_date': '', 'storage_location': FREE_TEXT}),
        '--status-json', write('status.json', {'status': 'fail'}),
        # A schema that rejects the free text.
        '--schema', write('schema.json', {
            'additionalProperties': {'maxLength': 1}})]


def run_report_args(write):
    return ['--samplesheet', write('s.csv', [
        'sample_id,assembly_target,sample_info',
        f'S1,animal_mt,{FREE_TEXT}'])]


ENTRY_POINTS = [
    (locus_panel, locus_panel_args),
    (parse_samplesheet, parse_samplesheet_args),
    (intake_reads, intake_reads_args),
    (recruit_filter, recruit_filter_args),
    (coverage_gate, coverage_gate_args),
    (bin_target, bin_target_args),
    (rotate_target, rotate_target_args),
    (target_depth, target_depth_args),
    (select_genetic_code, select_genetic_code_args),
    (validate_barcodes, validate_barcodes_args),
    (annotate_summary, annotate_summary_args),
    (translate_annotation_cds, translate_annotation_cds_args),
    (annotation_scores, annotation_scores_args),
    (annotate_graph_svg, allocate_args),
    (annotate_graph_svg, annotate_args),
    (organelle_map, organelle_map_args),
    (collate, collate_args),
    (run_report, run_report_args),
]


def fake_seqkit(cmd, **kwargs):
    return subprocess.CompletedProcess(
        cmd, 0, stdout='file\tsum_len\na.fastq.gz\t4\n', stderr='')


@pytest.mark.parametrize(
    'module, make_args', ENTRY_POINTS,
    ids=[make_args.__name__[:-5] for _, make_args in ENTRY_POINTS])
def test_script_log(module, make_args, write, tmp_path, capsys):
    log_file = tmp_path / 'logs' / 'PROCESS.log'
    with contextlib.chdir(tmp_path):
        argv = [module.__name__, *map(str, make_args(write))]
        argv += ['--sample-id', SAMPLE, '--log-file', str(log_file)]
        with patch.object(sys, 'argv', argv), \
                patch('coverage_gate.subprocess.run', fake_seqkit):
            assert not module.main()

    stderr = capsys.readouterr().err
    assert log_file.read_text() == stderr
    lines = [LOG_LINE.fullmatch(line) for line in stderr.splitlines()]
    assert all(lines), stderr
    assert {line['script'] for line in lines} == {module.__name__}
    assert {line['sample'] for line in lines} == {SAMPLE}
    assert '] Started' in lines[0].string
    assert '] Finished' in lines[-1].string
    assert ' ERROR ' not in stderr
    assert FREE_TEXT not in stderr


def test_every_script_is_covered():
    """A script that sets up logging must be in ENTRY_POINTS."""
    configured = {
        path.stem for path in BIN_DIR.glob('*.py')
        if 'logs.configure(' in path.read_text()}
    assert configured == {module.__name__ for module, _ in ENTRY_POINTS}


# ---------------------------------------------------------------------------
# 2. Skipped and absent input
# ---------------------------------------------------------------------------

def warnings(caplog):
    return [r.getMessage() for r in caplog.records
            if r.levelname == 'WARNING']


@pytest.mark.parametrize('bad_line, reason', [
    ('too\tfew', 'line 3 skipped: expected 9 columns, got 2'),
    (CDS.replace('MP1', 'ghost'), 'no usable parent mRNA (ghost)'),
    (CDS.replace('\t1\t', '\tNA\t'), 'the exon is lost'),
    (MRNA.replace('ID=MP1;', ''), 'mRNA row has no ID'),
    (MRNA.replace('MP1', 'MP2').replace('\t1\t', '\tNA\t'),
     'the gene is lost'),
    (MRNA.replace('MP1', 'MP2'), 'mRNA MP2 (COX1) has no usable CDS row'),
])
def test_annotation_gff_reports_lost_rows(bad_line, reason, write, caplog):
    path = write('a.gff', [MRNA, CDS, bad_line])
    features = annotation_gff.parse_annotation_gff(path)
    assert [f['id'] for f in features] == ['MP1']
    assert features[0]['cds'] == [(1, len(SEQUENCE))]
    first, total = warnings(caplog)
    assert reason in first and str(path) in first
    assert '1 line(s) skipped in total' in total


@pytest.mark.parametrize('bad_line, reason', [
    (CDS.replace('MP1', 'ghost'), 'no usable parent mRNA (ghost)'),
    (MRNA.replace('MP1', 'MP2'), 'mRNA MP2 (COX1) has no usable CDS row'),
])
@pytest.mark.parametrize('parse', [
    annotate_summary.parse_cds_gff, validate_barcodes.parse_gff])
def test_cds_gff_reports_lost_rows(parse, bad_line, reason, write, caplog):
    records = parse(write('cds.gff', [MRNA, CDS, bad_line]))
    assert len(records) == 1
    assert reason in warnings(caplog)[0]


def test_mitos_exon_without_parent_reported(write, tmp_path, caplog):
    write('result.gff', [
        f'{CONTIG}\tmitos\texon\t1\t90\t.\t+\t.\tName=x'])
    annotate_summary.parse_mitos_gff(tmp_path)
    assert 'exon row has no Parent' in warnings(caplog)[0]


def test_organelle_map_reports_each_bad_line_once(write, tmp_path, caplog):
    gff = write('a.gff', [
        MRNA, CDS, 'too\tfew',
        f'{CONTIG}\tmitos\ttRNA\tNA\t90\t.\t+\t.\tName=trnL'])
    summary = write('summary.json', {'secondary_loci': [{
        'gene': 'COX1', 'seqid': CONTIG, 'strand': '+', 'start': 1,
        'end': 90, 'exons': [[1, 90]], 'identity': 0.2, 'mrna_id': 'MP9',
        'raw_label': 'NC_2_COX1', 'primary_mrna_id': 'MP1',
        'reason': 'single_copy_gene'}]})
    organelle_map.run(gff, summary, None, tmp_path / 'map.svg')
    reported = [m for m in warnings(caplog) if ' skipped: ' in m]
    assert len(reported) == 2
    assert any('line 3 skipped: expected 9 columns' in m for m in reported)
    assert any('line 4 skipped: tRNA row' in m for m in reported)


def test_organelle_map_reports_features_left_out_of_path2(write, caplog):
    caplog.set_level(logging.INFO)
    # The gene covers 1-300, so it crosses both ends of the 101-280 region.
    metadata = write('bin_metadata.json', {'plastid_canonicalisation': {
        'substitution_applied': True,
        'lsc_len': 80, 'ir_len': 20, 'ssc_len': 180}})
    panels = organelle_map.build_panels(
        write('a.gff', [MRNA, CDS]), None, metadata)
    assert [(panel[0], len(panel[1])) for panel in panels] == [
        ('path1', 1), ('path2', 0)]
    assert '1 feature(s) span a boundary' in caplog.text


@pytest.mark.parametrize('load', [
    organelle_map.load_bin_metadata,
    organelle_map.load_summary,
    lambda path: dict.fromkeys(
        organelle_map.load_locus_panel(path, 'animal_mt')),
    contig_bucket.load_bin_metadata,
], ids=['map_bins', 'map_summary', 'map_panel', 'contig_bucket'])
@pytest.mark.parametrize('content, level', [
    ('{not json', 'WARNING'), ('', 'INFO')], ids=['corrupt', 'empty'])
def test_unreadable_json_reported(load, content, level, write, caplog):
    caplog.set_level(logging.INFO)
    path = write('input.json', content)
    assert load(path) == {}
    assert caplog.records[0].levelname == level
    assert str(path) in caplog.messages[0]


@pytest.mark.parametrize('bad_line, reason', [
    ('too\tfew', 'expected 9 columns, got 2'),
    (MRNA.replace('Target=', 'Other='), 'no usable Target'),
    (MRNA.replace('\t+\t', '\t.\t'), "strand '.'"),
    (MRNA.replace('\t500\t', '\tNA\t'), 'could not convert'),
])
def test_rotate_target_reports_lost_hits(bad_line, reason, write, caplog):
    path = write('anchors.gff', [MRNA, bad_line])
    hits = rotate_target.parse_hits(path, 5, ['COX1'])
    assert [hit['score'] for hit in hits] == [500.0]
    assert f'{path} line 2 skipped' in warnings(caplog)[0]
    assert reason in warnings(caplog)[0]


def test_rotate_target_reports_uncut_tandem(caplog):
    contig = dict.fromkeys((
        'status', 'anchor_gene', 'fallback', 'reverse_complemented',
        'offset', 'input_length_bp', 'length_bp'))
    contig.update(contig_id=CONTIG, tandem={
        'status': rotate_target.TANDEM_UNRESOLVED, 'period_bp': 16000})
    rotate_target.log_rotation(
        {'contigs': [contig], 'plant_pt_frame': None})
    assert 'repeats every 16000 bp' in warnings(caplog)[0]


def test_graph_path_reports_bad_entries(write, caplog):
    path = write('assembly_info.txt', [
        'too\tfew',
        f'{CONTIG}\t500\t20\tY\tN\t1\t*\t1,oops',
    ])
    traversal = annotate_graph_svg.parse_graph_path_column(path)
    assert traversal == {'edge_1': {CONTIG}}
    assert 'line 1 skipped: expected 8 columns' in warnings(caplog)[0]
    assert "line 2 skipped: contig_1 graph_path entry 'oops'" \
        in warnings(caplog)[1]


def test_gfa_segment_without_name_reported(write, caplog):
    path = write('a.gfa', ['S', 'S\tedge_1\t*'])
    assert annotate_graph_svg.parse_gfa_segments(path) == ['edge_1']
    assert 'line 1 skipped: S row has no segment name' in warnings(caplog)[0]


def test_sentinel_csv_reports_bad_rows(write, caplog):
    path = write('s.csv', ['name,color', 'edge_1,#000001', 'edge_2'])
    assert annotate_graph_svg.read_sentinel_csv(path) == [
        ('edge_1', '#000001')]
    assert 'line 3 skipped' in warnings(caplog)[0]


def test_minimap2_error_output_reported(write, tmp_path, caplog):
    write('animal_mt.mmi', '')
    stderr = '\n'.join(f'line {n}' for n in range(9)) + '\nout of memory\n'
    error = subprocess.CalledProcessError(1, 'minimap2', stderr=stderr)
    with patch('coverage_gate.subprocess.run', side_effect=error):
        result = coverage_gate.score_panels(
            Path('reads.fq.gz'), tmp_path, 'animal_mt', 1)
    assert result == ([], {})
    assert '| out of memory)' in warnings(caplog)[0]
    assert 'line 0' not in warnings(caplog)[0]


def test_invalid_reads_reported(write, caplog):
    path = write('bad.fastq', ['@r1', 'ACGT', '+', 'II'])
    entry = intake_reads.check_file(path, intake_reads.DuplicateTracker())
    assert entry['error']['record'] == 1
    message = warnings(caplog)[0]
    assert 'bad.fastq is invalid at record 1' in message
    assert entry['error']['detail'] in message


def test_unreadable_edge_depth_reported(write, caplog):
    path = write('a.gfa', ['S\tedge_1\tACGT\tdp:f:1.2.3'])
    edge, = plastid_canonicalise.parse_gfa(path)
    assert edge.depth == 0.0
    assert 'edge_1 has an unreadable depth (1.2.3)' in warnings(caplog)[0]


@pytest.mark.parametrize('bad_line, reason', [
    ('L\tedge_1\t+', 'L row has 3 columns'),
    ('L\tedge_1\t?\tedge_2\t+\t0M', 'bad orientation')])
def test_lost_graph_links_reported(bad_line, reason, write, caplog):
    path = write('a.gfa', ['L\tedge_1\t+\tedge_2\t+\t0M', bad_line])
    assert len(plastid_canonicalise.parse_links(path)) == 2
    assert reason in warnings(caplog)[0]


# ---------------------------------------------------------------------------
# 3. Schema errors
# ---------------------------------------------------------------------------

def test_schema_error_names_the_field_not_its_value():
    import jsonschema
    with pytest.raises(jsonschema.ValidationError) as caught:
        jsonschema.validate(
            {'sample_info': FREE_TEXT},
            {'properties': {'sample_info': {'maxLength': 3}}})
    text = describe_schema_error(caught.value)
    assert text == '$.sample_info fails the "maxLength" rule'


def test_other_schema_failure_keeps_its_message():
    assert describe_schema_error(OSError('gone')) == 'OSError: gone'
