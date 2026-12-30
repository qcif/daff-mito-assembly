"""General utility functions."""

import base64

# unavailable_reason of a picture the sample was never going to have.
DIAGNOSTIC_NOT_APPLICABLE = 'not_applicable'


def get_img_src(path):
    """Return the base64 encoded image source as an HTML img src property."""
    ext = path.suffix[1:]
    if ext.lower() == 'svg':
        return path.read_text()
    return (
        f"data:image/{ext};base64,"
        + base64.b64encode(path.read_bytes()).decode()
    )


def file_data_uri(path, mime: str) -> str:
    """Return a `data:` URI for an arbitrary file — the self-containment
    mechanism (spec §6a.1) for artefacts that are downloaded or opened
    in a new tab rather than rendered inline (bandage PNG, the
    NanoPlot HTML report, the annotation GFF)."""
    encoded = base64.b64encode(path.read_bytes()).decode()
    return f"data:{mime};base64,{encoded}"


BYTE_UNITS = (('GB', 10 ** 9), ('MB', 10 ** 6), ('KB', 10 ** 3))
SIG_FIGS = 3


def _three_sig_figs(value: float) -> str:
    """Format `value` to three significant figures."""
    digits = SIG_FIGS - len(str(int(value)))
    return f'{value:.{max(digits, 0)}f}'


def format_bytes(n: int) -> str:
    """Return a byte count as decimal (SI) units to three significant
    figures, e.g. `7.54 MB`. The unit is chosen after rounding, so
    999,950,000 reads `1.00 GB`, not `1000 MB`."""
    for i, (unit, factor) in enumerate(BYTE_UNITS):
        if n < factor:
            continue
        text = _three_sig_figs(n / factor)
        if float(text) >= 1000 and i > 0:
            unit, factor = BYTE_UNITS[i - 1]
            text = _three_sig_figs(n / factor)
        return f'{text} {unit}'
    return f'{n} B'


def describe_schema_error(exc: Exception) -> str:
    """Where and how a document failed its schema. The offending value is
    left out, because it can be submitter free text."""
    if hasattr(exc, 'json_path'):
        return f'{exc.json_path} fails the "{exc.validator}" rule'
    return f'{type(exc).__name__}: {exc}'


def unavailable_diagnostics(metadata: dict) -> dict:
    """Diagnostic name -> reason, for each picture that should exist for
    this sample but does not. Not-applicable pictures are left out."""
    return {
        name: record['unavailable_reason']
        for name, record in (metadata.get('diagnostics') or {}).items()
        if record.get('unavailable_reason')
        and record['unavailable_reason'] != DIAGNOSTIC_NOT_APPLICABLE
    }
