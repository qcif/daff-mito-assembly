"""Unit tests for bin/src/logs.py, the logging shared by bin/ scripts.

Cases:
  1. Line format, with and without a sample.
  2. Destinations: stderr only, stderr and file, never stdout.
  3. Repeated configure() gives no duplicate lines.
  4. An uncaught exception is logged and the process exits non-zero.
  5. add_arguments() beside a script's own --sample-id.
  6. SkippedRecords: none, below the limit, above the limit.
"""

import argparse
import logging
import re
import subprocess
import sys
from pathlib import Path

import pytest

BIN_DIR = Path(__file__).resolve().parents[2] / 'bin'
sys.path.insert(0, str(BIN_DIR))

from src import logs  # noqa: E402

LOG = logging.getLogger('test_logs')
TIMESTAMP = r'\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ'


@pytest.fixture(autouse=True)
def restore_logging():
    """Undo configure() after each test."""
    hook, level = sys.excepthook, logging.getLogger().level
    yield
    sys.excepthook = hook
    logging.getLogger().setLevel(level)
    while logs._handlers:
        handler = logs._handlers.pop()
        logging.getLogger().removeHandler(handler)
        handler.close()


class TestConfigure:

    def test_line_with_sample(self, capsys):
        logs.configure('myscript', 'S1')
        LOG.warning('something %s', 'odd')
        assert re.fullmatch(
            TIMESTAMP + r' WARNING myscript \[S1\] something odd\n',
            capsys.readouterr().err)

    def test_line_without_sample(self, capsys):
        logs.configure('myscript')
        LOG.info('hello')
        assert re.fullmatch(
            TIMESTAMP + r' INFO myscript \[-\] hello\n',
            capsys.readouterr().err)

    def test_percent_sign_in_sample(self, capsys):
        logs.configure('myscript', '50%s')
        LOG.info('hello')
        assert '[50%s] hello' in capsys.readouterr().err

    def test_message_stays_on_one_line(self, capsys):
        logs.configure('myscript')
        LOG.info('first\nsecond')
        assert capsys.readouterr().err.endswith('first\\nsecond\n')

    def test_debug_not_shown(self, capsys):
        logs.configure('myscript')
        LOG.debug('detail')
        assert capsys.readouterr().err == ''

    def test_nothing_on_stdout(self, capsys):
        logs.configure('myscript')
        LOG.error('hello')
        assert capsys.readouterr().out == ''

    def test_file_gets_the_same_lines(self, tmp_path, capsys):
        log_file = tmp_path / 'logs' / 'MY_PROCESS.log'
        logs.configure('myscript', 'S1', log_file)
        LOG.info('hello')
        assert log_file.read_text() == capsys.readouterr().err != ''

    def test_no_file_by_default(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        logs.configure('myscript')
        LOG.info('hello')
        assert list(tmp_path.iterdir()) == []

    def test_repeated_configure_gives_no_duplicates(self, tmp_path, capsys):
        first, second = tmp_path / 'first.log', tmp_path / 'second.log'
        logs.configure('first', log_file=first)
        logs.configure('second', log_file=second)
        LOG.info('hello')
        assert capsys.readouterr().err.count('hello') == 1
        assert first.read_text() == ''
        assert second.read_text().count('hello') == 1


class TestUncaughtException:

    def test_process_logs_traceback_and_fails(self, tmp_path):
        log_file = tmp_path / 'out.log'
        code = (
            'import sys\n'
            f'sys.path.insert(0, {str(BIN_DIR)!r})\n'
            'from src import logs\n'
            f'logs.configure("myscript", "S1", {str(log_file)!r})\n'
            'raise ValueError("broken")\n'
        )
        result = subprocess.run(
            [sys.executable, '-c', code], capture_output=True, text=True)
        assert result.returncode != 0
        assert re.match(
            TIMESTAMP + r' ERROR myscript \[S1\] '
            r'Stopped by an uncaught ValueError\nTraceback ', result.stderr)
        assert 'ValueError: broken' in result.stderr
        assert log_file.read_text() == result.stderr

    def test_hook(self, capsys):
        logs.configure('myscript')
        exc = ValueError('broken')
        sys.excepthook(ValueError, exc, None)
        assert 'Stopped by an uncaught ValueError' in capsys.readouterr().err


class TestAddArguments:

    def test_defaults(self):
        parser = argparse.ArgumentParser()
        logs.add_arguments(parser)
        args = parser.parse_args([])
        assert (args.log_file, args.sample_id) == (None, None)

    def test_values(self):
        parser = argparse.ArgumentParser()
        logs.add_arguments(parser)
        args = parser.parse_args(['--log-file', 'a.log', '--sample-id', 'S1'])
        assert (args.log_file, args.sample_id) == (Path('a.log'), 'S1')

    def test_keeps_the_scripts_own_sample_id(self):
        parser = argparse.ArgumentParser()
        parser.add_argument('--sample-id', required=True)
        logs.add_arguments(parser)
        with pytest.raises(SystemExit):
            parser.parse_args([])


def test_fields():
    assert logs.fields(a=1, b=None, c='x') == 'a=1 b=None c=x'


class TestSkippedRecords:

    def _messages(self, caplog, n_skipped):
        skipped = logs.SkippedRecords('hits.gff', limit=2)
        for line_no in range(1, n_skipped + 1):
            skipped.add(line_no, 'bad row')
        skipped.finish()
        assert skipped.count == n_skipped
        assert all(r.levelname == 'WARNING' for r in caplog.records)
        return caplog.messages

    def test_none(self, caplog):
        assert self._messages(caplog, 0) == []

    def test_below_limit(self, caplog):
        assert self._messages(caplog, 1) == [
            'hits.gff line 1 skipped: bad row',
            'hits.gff: 1 line(s) skipped in total',
        ]

    def test_above_limit(self, caplog):
        assert self._messages(caplog, 5) == [
            'hits.gff line 1 skipped: bad row',
            'hits.gff line 2 skipped: bad row',
            'hits.gff: 5 line(s) skipped in total',
        ]
