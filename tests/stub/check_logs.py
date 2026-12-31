#!/usr/bin/env python3
"""Assertions on the script logs published by a stub run.

Usage: check_logs.py OUTDIR

Every process that runs a bin/ script publishes its log, whether or not
params.publish_intermediates is set.
"""

import sys
from pathlib import Path

RUN_LOGS = {'VALIDATE_SAMPLESHEET', 'RUN_REPORT'}
SAMPLE_LOGS = {
    'PARSE_SAMPLESHEET', 'RECRUIT', 'COVERAGE_GATE', 'BIN_TARGET',
    'ROTATE_TARGET', 'TARGET_DEPTH', 'EXTRACT_BARCODES', 'ANNOTATE',
    'TRANSLATE_ANNOTATION_CDS', 'JOIN_ANNOTATION_SCORES',
    'ALLOCATE_GRAPH_SENTINELS', 'ANNOTATE_GRAPH_SVG', 'ORGANELLE_MAP',
    'COLLATE',
}
EXPECTED = {
    '.': RUN_LOGS,
    # The genetic code is only selected for animal_mt.
    'STUB-01': SAMPLE_LOGS | {'SELECT_GENETIC_CODE'},
    'STUB-02': SAMPLE_LOGS,
}


def main(outdir):
    errors = []
    out = Path(outdir)
    for folder, expected in EXPECTED.items():
        found = {p.stem for p in (out / folder / 'logs').glob('*.log')}
        if found != expected:
            errors.append(
                f'{folder}/logs: missing {sorted(expected - found)}, '
                f'unexpected {sorted(found - expected)}')
    copies = [
        str(p) for p in out.rglob('logs')
        if p.parent not in {out / folder for folder in EXPECTED}]
    if copies:
        errors.append(f'Logs also published to: {copies}')
    if errors:
        for e in errors:
            print(f'ERROR: {e}', file=sys.stderr)
        return 1
    print('Script logs OK')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
