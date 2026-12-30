#!/usr/bin/env python3
"""Reader for the barcode locus panel (``assets/loci.json``, schema
``wf5/loci-panel/v2``, spec §4.3).

Each target maps to a list of loci. A plain string is a gene whose CDS is
the barcode. An object is a non-coding barcode associated with a gene,
extracted by the ``method`` it names; ``primers`` is the only one so far.

Run as a script, it checks a panel file and exits non-zero on the first
malformed entry, so a bad panel stops a run at launch.
"""

import argparse
import json
import logging
import sys
from pathlib import Path

from src import logs

LOG = logging.getLogger(__name__)

METHOD_CDS = 'protein_alignment'
METHOD_PRIMERS = 'primers'
REGION_CDS = 'CDS'

METADATA_PREFIX = '$'
PRIMER_ALPHABET = set('ACGT')
PRIMER_KEYS = {'name', 'seq'}
PRIMER_LOCUS_KEYS = {
    'gene', 'region', 'method', 'forward', 'reverse', 'max_mismatches',
    'product_length', 'source',
}
# The name the genome annotation gives a locus's gene, where it differs
# (16S is annotated as rrnL).
OPTIONAL_KEY = 'annotated_as'


class PanelError(ValueError):
    """The locus panel is malformed."""


def _is_count(value) -> bool:
    return (
        isinstance(value, int) and not isinstance(value, bool) and value >= 0)


def _check_text(value, where: str) -> None:
    if not isinstance(value, str) or not value.strip():
        raise PanelError(f'{where} must be a non-empty string')


def _check_keys(
    entry: dict, expected: set, where: str, optional: frozenset = frozenset(),
) -> None:
    missing = sorted(expected - set(entry))
    unknown = sorted(set(entry) - expected - optional)
    if missing or unknown:
        raise PanelError(
            f'{where}: missing keys {missing}, unknown keys {unknown}')


def _check_primer(primer, where: str) -> None:
    if not isinstance(primer, dict):
        raise PanelError(f'{where} must be an object')
    _check_keys(primer, PRIMER_KEYS, where)
    _check_text(primer['name'], f'{where}.name')
    _check_text(primer['seq'], f'{where}.seq')
    if set(primer['seq']) - PRIMER_ALPHABET:
        raise PanelError(f'{where}.seq may only contain A, C, G and T')


def parse_locus(entry, where: str) -> dict:
    """One validated locus, with ``gene``, ``region`` and ``method``
    always present."""
    if isinstance(entry, str):
        _check_text(entry, where)
        return {'gene': entry, 'region': REGION_CDS, 'method': METHOD_CDS}
    if not isinstance(entry, dict):
        raise PanelError(f'{where} must be a gene symbol or an object')
    if entry.get('method') != METHOD_PRIMERS:
        raise PanelError(
            f"{where}: unsupported method {entry.get('method')!r}")
    _check_keys(entry, PRIMER_LOCUS_KEYS, where, frozenset({OPTIONAL_KEY}))
    for key in ('gene', 'region', 'source', OPTIONAL_KEY):
        _check_text(entry.get(key, entry['gene']), f'{where}.{key}')
    for key in ('forward', 'reverse'):
        _check_primer(entry[key], f'{where}.{key}')
    shortest = min(len(entry[key]['seq']) for key in ('forward', 'reverse'))
    limit = entry['max_mismatches']
    if not _is_count(limit) or limit >= shortest:
        raise PanelError(
            f'{where}.max_mismatches must be a whole number below the '
            'primer length')
    bounds = entry['product_length']
    if (
        not isinstance(bounds, list)
        or len(bounds) != 2
        or not all(_is_count(b) for b in bounds)
        or not 0 < bounds[0] <= bounds[1]
    ):
        raise PanelError(
            f'{where}.product_length must be [min, max] in nt')
    return dict(entry)


def parse_target(panel: dict, target: str) -> list:
    """Validated loci for one assembly target."""
    entries = panel.get(target)
    if not isinstance(entries, list):
        raise PanelError(f'{target} must be a list of loci')
    loci = [
        parse_locus(entry, f'{target}[{i}]')
        for i, entry in enumerate(entries)
    ]
    seen = set()
    for locus in loci:
        key = locus['gene'].upper()
        if key in seen:
            raise PanelError(f"{target}: {locus['gene']} is listed twice")
        seen.add(key)
    return loci


def load_panel(path) -> dict:
    """Every target's validated loci. Raises ``PanelError``."""
    try:
        panel = json.loads(Path(path).read_text())
    except json.JSONDecodeError as exc:
        raise PanelError(f'not valid JSON: {exc}') from exc
    if not isinstance(panel, dict):
        raise PanelError('the panel must be a JSON object')
    return {
        target: parse_target(panel, target)
        for target in panel if not target.startswith(METADATA_PREFIX)
    }


def gene_names(entries) -> list:
    """Gene symbols of raw panel entries, without validating them."""
    return [
        entry['gene'] if isinstance(entry, dict) else entry
        for entry in entries or []
    ]


def annotation_names(entries) -> list:
    """The names raw panel entries' genes carry in the annotation."""
    return [
        entry.get(OPTIONAL_KEY, entry['gene'])
        if isinstance(entry, dict) else entry
        for entry in entries or []
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panel', type=Path)
    logs.add_arguments(parser)
    args = parser.parse_args()
    logs.configure('locus_panel', args.sample_id, args.log_file)
    LOG.info('Started: panel=%s', args.panel)
    try:
        load_panel(args.panel)
    except PanelError as exc:
        LOG.error('Locus panel %s: %s', args.panel, exc)
        return 1
    LOG.info('Finished: the panel is valid')
    return 0


if __name__ == '__main__':  # pragma: no cover
    sys.exit(main())
