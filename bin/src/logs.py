"""Logging shared by the scripts in bin/.

An entry script calls ``add_arguments()`` on its parser and
``configure()`` once at the start of ``main()``. Everything else only
needs ``logging.getLogger(__name__)``, so importing a module never
changes the logging setup.

Each message is one line, in UTC, on stderr and optionally in a file:

    2026-12-30T10:15:02Z WARNING bin_target [INT-ANIMAL-01] message

Stdout is never used, because some scripts write data to it.
"""

import argparse
import logging
import sys
import time
from pathlib import Path

LINE_FORMAT = '%(asctime)s %(levelname)s {script} [{sample}] %(message)s'
TIME_FORMAT = '%Y-%m-%dT%H:%M:%SZ'
NO_SAMPLE = '-'
SKIP_LIMIT = 10

LOG = logging.getLogger(__name__)

# Handlers added by configure(), removed when it is called again.
_handlers = []


class _LineFormatter(logging.Formatter):
    """UTC timestamps, and line breaks in a message shown as ``\\n`` so
    one message stays on one line. Tracebacks keep their own lines."""

    converter = time.gmtime

    def formatMessage(self, record):
        record.message = '\\n'.join(record.message.splitlines())
        return super().formatMessage(record)


class _StderrHandler(logging.StreamHandler):
    """Writes to whatever ``sys.stderr`` is when a message is logged."""

    def __init__(self):
        logging.Handler.__init__(self)

    @property
    def stream(self):
        return sys.stderr


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Add ``--log-file``, and ``--sample-id`` unless the parser already
    has it. Call after the script's own arguments."""
    parser.add_argument(
        '--log-file', type=Path, default=None,
        help='Also write the log to this file (stderr is always used)')
    try:
        parser.add_argument(
            '--sample-id', default=None,
            help='Sample named in each log line')
    except argparse.ArgumentError:
        pass  # the script defines its own


def configure(script: str, sample_id=None, log_file=None) -> None:
    """Send log messages to stderr, and to ``log_file`` if given.
    Uncaught exceptions are logged with their traceback; the script
    still exits non-zero."""
    root = logging.getLogger()
    while _handlers:
        handler = _handlers.pop()
        root.removeHandler(handler)
        handler.close()

    _handlers.append(_StderrHandler())
    if log_file:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        _handlers.append(
            logging.FileHandler(log_file, mode='w', encoding='utf-8'))

    sample = str(sample_id or NO_SAMPLE).replace('%', '%%')
    formatter = _LineFormatter(
        LINE_FORMAT.format(script=script, sample=sample), TIME_FORMAT)
    for handler in _handlers:
        handler.setFormatter(formatter)
        root.addHandler(handler)
    root.setLevel(logging.INFO)
    sys.excepthook = _log_uncaught


def _log_uncaught(exc_type, exc, traceback) -> None:
    LOG.error(
        'Stopped by an uncaught %s', exc_type.__name__,
        exc_info=(exc_type, exc, traceback))


def fields(**values) -> str:
    """``name=value`` pairs for a log message, in the order given."""
    return ' '.join(f'{name}={value}' for name, value in values.items())


class SkippedRecords:
    """Reports records of one input that could not be used.

    The first ``limit`` are logged one by one and ``finish()`` logs the
    total, so a badly broken file cannot flood the log."""

    def __init__(self, source, limit: int = SKIP_LIMIT):
        self.source = source
        self.limit = limit
        self.count = 0

    def add(self, line_no: int, reason: str) -> None:
        self.count += 1
        if self.count <= self.limit:
            LOG.warning(
                '%s line %s skipped: %s', self.source, line_no, reason)

    def finish(self) -> None:
        if self.count:
            LOG.warning(
                '%s: %d line(s) skipped in total', self.source, self.count)
