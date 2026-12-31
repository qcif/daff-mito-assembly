# bin/

Helper scripts invoked by Nextflow processes. Nextflow auto-stages this
directory onto every process `PATH`, so scripts placed here are callable
by name inside any container.

One file per custom-logic component (plan.md §2.2):

| Script | Component | Stage | Phase |
|---|---|---|---|
| `parse_samplesheet.py` | C1 | 0 PARSE_SAMPLESHEET | P1 |
| `coverage_gate.py` | C2 | 6 COVERAGE_GATE | P1 |
| `bin_target.py` | C3 | 9 BIN_TARGET | P3 |
| `plastid_canonicalise.py` | C4 | 9 BIN_TARGET (plant-cp) | P3 |
| `validate_barcodes.py` | C5 | 13 EXTRACT_BARCODES | P3 |
| `insilico_pcr.py` | C5 (imported) | 13 EXTRACT_BARCODES | P3 |
| `locus_panel.py` | C1, C5, C6 (imported); CLI check at stage 0 | 0 VALIDATE_SAMPLESHEET, 13–15 | P3 |
| `select_genetic_code.py` | C9 | 12 SELECT_GENETIC_CODE (animal_mt clade trial) | P4a |
| `target_depth.py` | C14 | 9b TARGET_DEPTH | P4 |
| `annotate_graph_svg.py` | C12 | 10 ALLOCATE_GRAPH_SENTINELS, ANNOTATE_GRAPH_SVG | P4a |
| `collate.py` | C6 | 15 COLLATE | P4 |
| `report/` | C6/C7 | 15 COLLATE, 16 RUN_REPORT | P4a |
| `render_report.py` | C6/C7 | 15 COLLATE, 16 RUN_REPORT | P4a |
| `run_report.py` | C7 | 16 RUN_REPORT | P4 |

`src/` holds code shared by the scripts that is not a component itself.

## Logging

All scripts log through `src/logs.py` (format and levels: spec §2.2). To
set it up in a new script:

```python
import logging

from src import logs

LOG = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser()
    # ... the script's own arguments first
    logs.add_arguments(parser)  # --log-file, --sample-id
    args = parser.parse_args()
    logs.configure('my_script', args.sample_id, args.log_file)
    LOG.info('Started: %s', logs.fields(threshold=args.threshold))
```

- Call `configure()` only in `main()`. Shared modules just get a logger.
- Use `logs.SkippedRecords` for input lines that cannot be used.
- In the module, pass `--log-file logs/<PROCESS>.log`, declare that file as
  an output (`emit: log`), create it in the stub, and publish it as the
  existing modules do.
- Add the script to `ENTRY_POINTS` in
  `scripts/tests/test_script_logging.py`.

Requirements are documented in ../scripts/requirements.txt
