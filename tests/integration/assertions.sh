#!/usr/bin/env bash
# Post-run assertions for integration tests.
# Run after: nextflow run . -profile integration
#
# Assertions are progressive — biology checks are commented out and
# uncommented as downstream stages become real.
#
# Progressive uncomment plan:
#   Stage lands (task)            | Uncomment block
#   ------------------------------|--------------------------------------------------
#   RECRUIT (real minimap2)       | Coverage gate status per sample [done — task 25 makes
#                                 |   the gate sibling-aware and asserts per-sample expected
#                                 |   status + the recruited-pool split (expected/*/coverage_bounds.json)]
#   METAFLYE (real assembler)     | Assembly-length bounds (expected/*/assembly_bounds.json) [done]
#   BIN_TARGET (real C3)          | Contig bp bounds + circularity (expected/*/bin_bounds.json) [done —
#                                 |   recalibrated by task 23: adds n_target_selected >= 1, no
#                                 |   sibling_organelle emitted, circular_method == flye_circ. Task 25
#                                 |   adds the sibling_carryover cross-check and drops the
#                                 |   INT-PLANT-01-mt plastid-contig check — that sample is left off
#                                 |   ASSEMBLING_SAMPLES (below) so this block isn't asserted over it,
#                                 |   though after task 35 the real pipeline does run it through
#                                 |   BIN_TARGET and beyond (it clears the hard floor as low_coverage)]
#   BANDAGE_NG (real renderer)    | Node-labelled graph SVG per sample [done — PNG -> SVG
#                                 |   + <svg>/data-node check by task 47; task 52 moves this stage
#                                 |   after BIN_TARGET and adds the data-bucket/fill colouring
#                                 |   invariants, checked against bin_metadata.json]
#   Plastid canonicalisation (C4) | Canonicalisation branch + isoform files (plant_pt) [done —
#                                 |   task 24 adds substitution_applied && n_target_selected >= 1
#                                 |   and target_source == c4_plastid_path1 on the canonical branch]
#   MINIPROT_CDS + EXTRACT_BARCODES | Barcode loci presence + cds.gff coherence
#                                 |   (expected/*/expected_loci.txt) [done — task 30]
#   ANNOTATE (real annotator)     | annotation_summary.json status/counts/crosscheck
#                                 |   (expected/animal_mt/annotation_bounds.json) [done — task 31]
#   REPORT (real Jinja render)    | run-report.html + run_manifest.json checks [done —
#                                 |   task 45: schema validation, per-sample links,
#                                 |   self-containment]
#   VALIDATE (real BLAST)         | Taxonomic-identification consistency checks [done — task 21]
#
# Each commented block carries a: # TODO(task-N): uncomment when <stage> lands
# Run: grep TODO tests/integration/assertions.sh  — to see outstanding work.
#
# Tandem-duplicate collapse (task 75): no fixture reproduces a doubled
# circular contig on demand (Flye is not deterministic, and building one
# by assembly would be fragile). The tandem.status checks below therefore
# assert only that a doubled contig, if one turns up, was collapsed
# rather than left unresolved. The real doubled contig is covered by the
# unit tests (scripts/tests/test_rotate_target.py).
#
# Usage: bash tests/integration/assertions.sh [outdir]
#
# NOTE: publishDir never deletes. If a sample stops producing an
# output an earlier run did produce (e.g. a gate-status change moves a
# sample across ASSEMBLING_SAMPLES membership — see below), a stale
# file from that earlier run will still be sitting in the outdir and
# the absence checks below will report on it rather than on this run.
# Clear the outdir and re-run with -resume (which republishes from the
# work cache) before trusting a result.

set -euo pipefail

OUTDIR="${1:-tests/integration/output}"
FAILED=0

SAMPLES=(INT-ANIMAL-01 INT-PLANT-01-pt INT-PLANT-01-mt)

declare -A SAMPLE_TARGET=(
    [INT-ANIMAL-01]=animal_mt
    [INT-PLANT-01-pt]=plant_pt
    [INT-PLANT-01-mt]=plant_mt
)

# Derived sample_status expected from COLLATE (task 42 §3.1). No fixture
# currently exercises the `fail` / `no_assembly` / `no_barcode` branches
# with real data (task 42 §9) — that gap is recorded, not silently
# skipped, by the absence of those samples from this map and from
# EXPECTED_TITLE_SUBSTR/ASSEMBLING_SAMPLES elsewhere in this file.
declare -A EXPECTED_SAMPLE_STATUS=(
    [INT-ANIMAL-01]=ok
    [INT-PLANT-01-pt]=ok
    [INT-PLANT-01-mt]=low_coverage
)

# Recovery completeness expected from COLLATE (task 69). All three
# fixtures are complete. No fixture exercises the `partial` branch: a
# deterministic partial fixture (a truncated read set) would be fragile
# under assembly, so that branch is covered by unit tests
# (test_collate.py, test_report.py, test_run_report.py) and by a real-data
# run (tasks/completed/69_partial_recovery_flag.md §4.3).
declare -A EXPECTED_RECOVERY=(
    [INT-ANIMAL-01]=complete
    [INT-PLANT-01-pt]=complete
    [INT-PLANT-01-mt]=complete
)

# Samples expected to clear the coverage gate and reach assembly.
# INT-PLANT-01-mt now clears the 10x hard floor (28.48x mitochondrial
# depth after task 28) and assembles as `low_coverage` (task 35) — it
# is deliberately left off this list anyway. The fixture only clears
# the *hard* floor, not the *warn* floor, so it can exercise the
# plant_mt assembly arm but not validate it; downstream assertions for
# the newly-reachable path are task 36's, not asserted over this list.
# The fixture is still under-sequenced for its declared target and
# cannot support mitogenome-quality assertions — see tasks/todo.md.
ASSEMBLING_SAMPLES=(INT-ANIMAL-01 INT-PLANT-01-pt)

# Mirrors nextflow.config's params.barcode_partial_min_nt default
# (task 51 §3.4) — the floor a rescued `partial` barcode's emitted
# length must clear. Kept in sync manually rather than parsed out of
# the config; if this drifts, the COX1 partial-length assertion below
# is the thing that will fail and point back here.
BARCODE_PARTIAL_MIN_NT=100

# How far from position 1 the winning COX1 miniprot feature may start after
# rotation. miniprot can start a few residues into COX1, and the rotation
# step extends upstream to compensate, so this is a safety margin rather than
# an expected offset.
ROTATION_COX1_TOLERANCE_BP=30

# psbA is the first protein gene of a conventionally written plastome. The
# window is wide so that assembly length variation cannot break the check.
PLASTOME_PSBA_WINDOW_BP=5000

# --- Per-sample structural checks (always applicable) ---
# Use -e (exists) not -s (non-empty): stub script blocks produce empty placeholder
# files until real tools land. Content checks are in the biology blocks below.
for sample in "${SAMPLES[@]}"; do
    for f in metadata.json report.html; do
        if [[ ! -e "$OUTDIR/$sample/$f" ]]; then
            echo "FAIL: $sample/$f missing"
            FAILED=1
        else
            echo "OK:   $sample/$f"
        fi
    done
done

# --- Run-level checks ---
for f in run_manifest.json run-report.html; do
    if [[ ! -e "$OUTDIR/$f" ]]; then
        echo "FAIL: $f missing"
        FAILED=1
    else
        echo "OK:   $f"
    fi
done

# --- COLLATE invocation-count check ---
# Ensure no duplicate outputs: exactly one COLLATE run per sample.
for sample in "${SAMPLES[@]}"; do
    if [[ -n "${NF_LOG_FILE:-}" ]]; then
        # `nextflow log` cannot read a cloud cache (Azure runs), so count
        # completed tasks from the run's own .nextflow.log instead.
        count=$(grep -c "name: COLLATE ($sample); status: COMPLETED" \
            "$NF_LOG_FILE" || true)
    else
        count=$(nextflow log last -f process,tag,status 2>/dev/null \
            | awk -F'\t' -v s="$sample" \
                '$1 == "COLLATE" && $2 == s && $3 == "COMPLETED"' \
            | wc -l)
    fi
    if [[ "$count" -ne 1 ]]; then
        echo "FAIL: COLLATE ran $count times for $sample (expected 1)"
        FAILED=1
    else
        echo "OK:   COLLATE ran exactly once for $sample"
    fi
done

# --- COLLATE bundle + metadata.json checks (task 42) ---
# metadata.json/report.html existence for every sample is already
# covered above (they exist on both bundle kinds). This block adds the
# task-42-specific checks: the derived sample_status against the
# fixture's expectation, the full-bundle file set when sample_status
# calls for one, and schema validity of every emitted metadata.json.
SCHEMA="assets/sample_metadata.schema.json"
for sample in "${SAMPLES[@]}"; do
    metadata="$OUTDIR/$sample/metadata.json"
    if [[ ! -s "$metadata" ]]; then
        echo "FAIL: $sample metadata.json missing or empty"
        FAILED=1
        continue
    fi

    if python3 -c "
import json, sys
import jsonschema
metadata = json.load(open('$metadata'))
schema = json.load(open('$SCHEMA'))
jsonschema.validate(metadata, schema)
" 2>/tmp/collate_schema_err.$$; then
        echo "OK:   $sample metadata.json validates against $SCHEMA"
    else
        echo "FAIL: $sample metadata.json failed schema validation:"
        cat /tmp/collate_schema_err.$$
        FAILED=1
    fi
    rm -f /tmp/collate_schema_err.$$

    want_status="${EXPECTED_SAMPLE_STATUS[$sample]:-}"
    if [[ -z "$want_status" ]]; then
        echo "SKIP: $sample has no expected sample_status fixture (task 42 §9)"
        continue
    fi
    status=$(jq -r '.sample_status // "missing"' "$metadata")
    if [[ "$status" != "$want_status" ]]; then
        echo "FAIL: $sample sample_status=$status (expected $want_status)"
        FAILED=1
    else
        echo "OK:   $sample sample_status=$status"
    fi

    want_recovery="${EXPECTED_RECOVERY[$sample]:-}"
    if [[ -n "$want_recovery" ]]; then
        recovery=$(jq -r '.recovery.completeness // "missing"' "$metadata")
        n_reasons=$(jq -r '.recovery.reasons | length' "$metadata")
        if [[ "$recovery" != "$want_recovery" || "$n_reasons" != "0" ]]; then
            echo "FAIL: $sample recovery.completeness=$recovery" \
                 "reasons=$n_reasons (expected $want_recovery, none)"
            FAILED=1
        else
            echo "OK:   $sample recovery.completeness=$recovery"
        fi
        if jq -e '.sample_status_reason | test("partial recovery")' \
                "$metadata" >/dev/null; then
            echo "FAIL: $sample sample_status_reason has a partial clause"
            FAILED=1
        fi
        if [[ "$want_status" == "low_coverage" ]] \
                && ! jq -e '.sample_status_reason | test("warn floor")' \
                    "$metadata" >/dev/null; then
            echo "FAIL: $sample lost its low-coverage reason text"
            FAILED=1
        fi
    fi

    bundle=$(jq -r '.bundle // "missing"' "$metadata")
    if [[ "$want_status" == "fail" || "$want_status" == "no_assembly" ]]; then
        want_bundle=minimal
    else
        want_bundle=full
    fi
    if [[ "$bundle" != "$want_bundle" ]]; then
        echo "FAIL: $sample bundle=$bundle (expected $want_bundle)"
        FAILED=1
    else
        echo "OK:   $sample bundle=$bundle"
    fi

    if [[ "$want_bundle" == "full" ]]; then
        for f in organelle_assembly.fasta organelle_annotation.gff \
                 barcodes.fasta; do
            if [[ ! -e "$OUTDIR/$sample/$f" ]]; then
                echo "FAIL: $sample/$f missing (full bundle expected)"
                FAILED=1
            else
                echo "OK:   $sample/$f present"
            fi
        done
    else
        for f in organelle_assembly.fasta organelle_annotation.gff \
                 barcodes.fasta; do
            if [[ -e "$OUTDIR/$sample/$f" ]]; then
                echo "FAIL: $sample/$f present (minimal bundle must not" \
                     "ship empty placeholders — rule 18)"
                FAILED=1
            else
                echo "OK:   $sample/$f absent (minimal bundle)"
            fi
        done
    fi
done

# --- report.html rendering checks (task 43a) ---
# Structure and content, not numbers (rule 19) — self-containment
# (no external asset fetch) and that the two always-visible facts
# (sample_id, sample_status) actually made it into the rendered file.
for sample in "${SAMPLES[@]}"; do
    report="$OUTDIR/$sample/report.html"
    if [[ ! -s "$report" ]]; then
        echo "FAIL: $sample/report.html missing or empty"
        FAILED=1
        continue
    fi

    if grep -qF "$sample" "$report"; then
        echo "OK:   $sample/report.html contains sample_id"
    else
        echo "FAIL: $sample/report.html does not contain its sample_id"
        FAILED=1
    fi

    metadata="$OUTDIR/$sample/metadata.json"
    status=$(jq -r '.sample_status // "missing"' "$metadata")
    if grep -qi "$status" "$report"; then
        echo "OK:   $sample/report.html contains sample_status ($status)"
    else
        echo "FAIL: $sample/report.html does not contain sample_status" \
             "($status)"
        FAILED=1
    fi

    if [[ "$status" != "error" ]]; then
        if grep -qF "Input file size" "$report"; then
            echo "OK:   $sample/report.html has the Input file size row"
        else
            echo "FAIL: $sample/report.html is missing the Input file size" \
                 "row"
            FAILED=1
        fi
    fi

    # The subtitle's link to the pipeline's own GitHub repo is the one
    # deliberate informational link (report.py's REPORT_SUBTITLE_HTML);
    # the plotly.com attribution link is a literal string baked into
    # the vendored, inert plotly-basic JS source, not a network fetch.
    # Everything else must be self-contained (spec §6a.1).
    external=$(grep -oE '(src|href)="http[^"]*"|url\(http[^)]*\)' "$report" \
        | grep -v -e 'github.com/qcif/daff-biosecurity-wf5' \
                  -e 'https://plotly.com/' || true)
    if [[ -n "$external" ]]; then
        echo "FAIL: $sample/report.html references an external asset" \
             "(self-containment broken — spec §6a.1): $external"
        FAILED=1
    else
        echo "OK:   $sample/report.html has no external asset references"
    fi
done

# --- report.html four-tab content checks (task 43b) ---
# Structure and status, not numbers (rule 19). INT-PLANT-01-mt is the
# only real low_coverage fixture (28.48x, task 36) — the only sample
# that exercises the warn-floor warning against real data.
report_plant_mt="$OUTDIR/INT-PLANT-01-mt/report.html"
if [[ -s "$report_plant_mt" ]]; then
    if grep -qi "below the coverage warn floor" "$report_plant_mt"; then
        echo "OK:   INT-PLANT-01-mt/report.html carries the warn-floor" \
             "warning"
    else
        echo "FAIL: INT-PLANT-01-mt/report.html missing the warn-floor" \
             "warning (task 43b §5.1)"
        FAILED=1
    fi
fi

report_plant_pt="$OUTDIR/INT-PLANT-01-pt/report.html"
if [[ -s "$report_plant_pt" ]]; then
    if grep -qi "plastid quadripartite structure" "$report_plant_pt"; then
        echo "OK:   INT-PLANT-01-pt/report.html carries the plastid" \
             "canonicalisation block"
    else
        echo "FAIL: INT-PLANT-01-pt/report.html missing the plastid" \
             "canonicalisation block (task 43b §5.6)"
        FAILED=1
    fi
fi

# task 51: COX1 on INT-ANIMAL-01 is a strongly-supported locus whose
# only miniprot hit fails purely on an internal stop close to its C
# terminus (a near-certain ONT assembly artifact, see task 51 §2) — it
# is rescued as a labelled `partial` instead of being dropped. This
# replaces the pre-task-51 assertion that the report carried COX1's
# `internal_stop_codon` drop-out reason (task 43b §5.8) — that
# behaviour was the bug this task fixes, not a contract to preserve.
# Coordinates are deliberately not pinned: the assembly is not stable
# across recruitment changes (tasks/todo.md, Recruitment).
animal_validation_tsv="$OUTDIR/INT-ANIMAL-01/barcodes/INT-ANIMAL-01.validation.tsv"
if [[ -s "$animal_validation_tsv" ]]; then
    cox1_row=$(awk -F'\t' '$1=="COX1"' "$animal_validation_tsv")
    if [[ -z "$cox1_row" ]]; then
        echo "FAIL: INT-ANIMAL-01 validation.tsv has no COX1 row"
        FAILED=1
    else
        cox1_status=$(awk -F'\t' '{print $2}' <<< "$cox1_row")
        cox1_length=$(awk -F'\t' '{print $10}' <<< "$cox1_row")
        cox1_source_start=$(awk -F'\t' '{print $11}' <<< "$cox1_row")
        cox1_source_end=$(awk -F'\t' '{print $12}' <<< "$cox1_row")
        cox1_start=$(awk -F'\t' '{print $5}' <<< "$cox1_row")
        cox1_end=$(awk -F'\t' '{print $6}' <<< "$cox1_row")
        if [[ "$cox1_status" != "partial" ]]; then
            echo "FAIL: INT-ANIMAL-01 COX1 status is '${cox1_status}'," \
                 "expected 'partial' (task 51)"
            FAILED=1
        elif (( cox1_length < BARCODE_PARTIAL_MIN_NT )); then
            echo "FAIL: INT-ANIMAL-01 COX1 partial length ${cox1_length}nt" \
                 "is below barcode_partial_min_nt (${BARCODE_PARTIAL_MIN_NT}nt)"
            FAILED=1
        elif (( cox1_start < cox1_source_start
                || cox1_end > cox1_source_end )); then
            echo "FAIL: INT-ANIMAL-01 COX1 emitted span" \
                 "${cox1_start}-${cox1_end} is not inside its source span" \
                 "${cox1_source_start}-${cox1_source_end}"
            FAILED=1
        else
            echo "OK:   INT-ANIMAL-01 COX1 is a ${cox1_length}nt partial," \
                 "inside its ${cox1_source_start}-${cox1_source_end}" \
                 "source span"
        fi
    fi

    animal_barcodes="$OUTDIR/INT-ANIMAL-01/barcodes/barcodes.fasta"
    if grep -q "^>COX1_.*partial=" "$animal_barcodes" 2>/dev/null; then
        echo "OK:   INT-ANIMAL-01 barcodes.fasta carries a COX1 record" \
             "labelled partial="
    else
        echo "FAIL: INT-ANIMAL-01 barcodes.fasta has no COX1 record" \
             "labelled partial="
        FAILED=1
    fi
fi

# --- run_manifest.json + run-report.html checks (task 45) ---
RUN_MANIFEST_SCHEMA="assets/run_manifest.schema.json"
run_manifest="$OUTDIR/run_manifest.json"
run_report="$OUTDIR/run-report.html"

if [[ -s "$run_manifest" ]]; then
    if python3 -c "
import json
import jsonschema
manifest = json.load(open('$run_manifest'))
schema = json.load(open('$RUN_MANIFEST_SCHEMA'))
jsonschema.validate(manifest, schema)
" 2>/tmp/run_manifest_schema_err.$$; then
        echo "OK:   run_manifest.json validates against $RUN_MANIFEST_SCHEMA"
    else
        echo "FAIL: run_manifest.json failed schema validation:"
        cat /tmp/run_manifest_schema_err.$$
        FAILED=1
    fi
    rm -f /tmp/run_manifest_schema_err.$$
else
    echo "FAIL: run_manifest.json missing or empty"
    FAILED=1
fi

if [[ -s "$run_report" ]]; then
    for sample in "${SAMPLES[@]}"; do
        if grep -qF "$sample/report.html" "$run_report"; then
            echo "OK:   run-report.html links to $sample/report.html"
        else
            echo "FAIL: run-report.html missing a link to" \
                 "$sample/report.html"
            FAILED=1
        fi
    done

    # Self-containment — same exceptions as the per-sample report.html
    # check above (spec §6a.1).
    external=$(grep -oE '(src|href)="http[^"]*"|url\(http[^)]*\)' \
        "$run_report" \
        | grep -v -e 'github.com/qcif/daff-biosecurity-wf5' \
                  -e 'https://plotly.com/' || true)
    if [[ -n "$external" ]]; then
        echo "FAIL: run-report.html references an external asset" \
             "(self-containment broken — spec §6a.1): $external"
        FAILED=1
    else
        echo "OK:   run-report.html has no external asset references"
    fi
else
    echo "FAIL: run-report.html missing or empty"
    FAILED=1
fi

# --- Biology checks (uncomment as stages land) ---

# COVERAGE_GATE is real (task 15; made sibling-aware by task 25):
for sample in "${SAMPLES[@]}"; do
    status_file="$OUTDIR/$sample/coverage_gate/sample_status.json"
    if [[ ! -s "$status_file" ]]; then
        echo "FAIL: $sample/coverage_gate/sample_status.json missing"
        FAILED=1
        continue
    fi
    target="${SAMPLE_TARGET[$sample]}"
    bounds="tests/integration/expected/${target}/coverage_bounds.json"

    status=$(jq -r .status "$status_file")
    want_status=$(jq -r .expected_status "$bounds")
    if [[ "$status" != "$want_status" ]]; then
        echo "FAIL: $sample coverage gate status=$status (expected $want_status)"
        FAILED=1
    else
        echo "OK:   $sample coverage gate status=$status"
    fi

    # The estimate must rest on the target's configured basis (spec
    # §2.1.2). A silent fallback to the whole recruited pool would
    # over-state depth.
    basis=$(jq -r '.coverage_basis // "missing"' "$status_file")
    want_basis=$(jq -r .coverage_basis "$bounds")
    if [[ "$basis" != "$want_basis" ]]; then
        echo "FAIL: $sample coverage_basis=$basis (expected $want_basis)"
        FAILED=1
    else
        echo "OK:   $sample coverage_basis=$basis"
    fi

    est=$(jq -r .estimated_cov "$status_file")
    min_cov=$(jq -r .min_estimated_cov "$bounds")
    max_cov=$(jq -r .max_estimated_cov "$bounds")
    if awk "BEGIN{exit !($est >= $min_cov && $est <= $max_cov)}"; then
        echo "OK:   $sample estimated_cov=${est}x in [${min_cov}, ${max_cov}]"
    else
        echo "FAIL: $sample estimated_cov=${est}x outside [${min_cov}, ${max_cov}]"
        FAILED=1
    fi

    # Pin which branch of the gate ran, so the real `seqtk sample | gzip`
    # path stays exercised by the fixture that expects it.
    cov_file="$OUTDIR/$sample/coverage_gate/coverage.json"
    subsampled=$(jq -r .subsampled "$cov_file" 2>/dev/null || echo missing)
    want_subsampled=$(jq -r .expected_subsampled "$bounds")
    if [[ "$subsampled" != "$want_subsampled" ]]; then
        echo "FAIL: $sample subsampled=$subsampled (expected $want_subsampled)"
        FAILED=1
    else
        echo "OK:   $sample subsampled=$subsampled"
    fi
    if [[ "$subsampled" == "true" ]]; then
        pre=$(jq -r .pre_subsample_cov "$cov_file")
        post=$(jq -r .post_subsample_cov "$cov_file")
        ceiling=$(jq -r .max_allowed "$status_file")
        # Sampling is random per read, so allow 20 % around the ceiling.
        if awk "BEGIN{exit !($pre == $est && $pre > $ceiling \
                && $post >= 0.8 * $ceiling && $post <= 1.2 * $ceiling)}"; then
            echo "OK:   $sample subsampled ${pre}x to ${post}x (ceiling ${ceiling}x)"
        else
            echo "FAIL: $sample subsampled ${pre}x to ${post}x (ceiling ${ceiling}x, estimate ${est}x)"
            FAILED=1
        fi
    fi

    # Sibling-organelle carry-over in the recruited pool. plant_mt is
    # plastid-dominated and plant_pt is not; asserting both directions
    # catches a regression that disabled the split as well as one that
    # mis-assigned reads.
    want_max_sib=$(jq -r '.max_sibling_organelle_fraction // empty' "$bounds")
    want_min_sib=$(jq -r '.min_sibling_organelle_fraction // empty' "$bounds")
    if [[ -n "$want_max_sib" || -n "$want_min_sib" ]]; then
        sib=$(jq -r '.sibling_organelle_fraction // "missing"' "$status_file")
        if [[ "$sib" == "missing" ]]; then
            echo "FAIL: $sample sibling_organelle_fraction not recorded"
            FAILED=1
        elif [[ -n "$want_max_sib" ]] \
             && awk "BEGIN{exit !($sib > $want_max_sib)}"; then
            echo "FAIL: $sample sibling fraction ${sib} > ${want_max_sib}"
            FAILED=1
        elif [[ -n "$want_min_sib" ]] \
             && awk "BEGIN{exit !($sib < $want_min_sib)}"; then
            echo "FAIL: $sample sibling fraction ${sib} < ${want_min_sib}"
            FAILED=1
        else
            echo "OK:   $sample sibling_organelle_fraction=${sib}"
        fi
    fi

    # low_coverage is "assembled, passed with a warning" (spec §2.1.3,
    # task 35) — under the old single-floor gate this status meant a
    # rejected sample and the gated FASTQ was empty by construction, so
    # a non-empty check here distinguishes the two regimes and would
    # have caught a §2-style regression that reused the `fail` branch's
    # empty-file write.
    if [[ "$status" == "low_coverage" ]]; then
        gated="$OUTDIR/$sample/coverage_gate/${sample}.gated.fastq.gz"
        if [[ -s "$gated" ]]; then
            echo "OK:   $sample low_coverage gated FASTQ is non-empty"
        else
            echo "FAIL: $sample low_coverage gated FASTQ is empty or missing"
            FAILED=1
        fi
    fi
done

# A gate-failed sample must not have run the assembler (spec §2.1.4).
# This is keyed on the parsed `fail` status, not on ASSEMBLING_SAMPLES:
# that list tracks which samples have downstream assertions ready
# (task 36), which is no longer the same thing as "the gate failed it"
# now that a low_coverage sample assembles too (task 35).
for sample in "${SAMPLES[@]}"; do
    status_file="$OUTDIR/$sample/coverage_gate/sample_status.json"
    status=$(jq -r .status "$status_file")
    if [[ "$status" != "fail" ]]; then
        continue
    fi
    if [[ -s "$OUTDIR/$sample/assembly/assembly.fasta" ]]; then
        echo "FAIL: $sample failed the gate but produced an assembly"
        FAILED=1
    else
        echo "OK:   $sample gate-failed, no assembly attempted"
    fi
done


# METAFLYE is real (task 16):
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    asm="$OUTDIR/$sample/assembly/assembly.fasta"
    if [[ ! -s "$asm" ]]; then
        echo "FAIL: $sample assembly missing or empty"
        FAILED=1
        continue
    fi

    asm_bp=$(grep -v '^>' "$asm" | tr -d '\n' | wc -c)
    target="${SAMPLE_TARGET[$sample]}"
    bounds="tests/integration/expected/${target}/assembly_bounds.json"
    min_bp=$(jq .min_bp "$bounds")
    max_bp=$(jq .max_bp "$bounds")
    if (( asm_bp < min_bp || asm_bp > max_bp )); then
        echo "FAIL: $sample assembly ${asm_bp} bp outside [${min_bp}, ${max_bp}]"
        FAILED=1
    else
        echo "OK:   $sample assembly ${asm_bp} bp in [${min_bp}, ${max_bp}]"
    fi
done

# BIN_TARGET is real (task 18; criteria recalibrated by task 23):
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    tgt="$OUTDIR/$sample/bin_target/target.fasta"
    meta="$OUTDIR/$sample/bin_target/bin_metadata.json"
    if [[ ! -s "$tgt" ]]; then
        echo "FAIL: $sample target.fasta missing or empty"
        FAILED=1
        continue
    fi
    n_contigs=$(grep -c '^>' "$tgt")
    tgt_bp=$(grep -v '^>' "$tgt" | tr -d '\n' | wc -c)
    # The deliverable can be shorter than BIN_TARGET's contig when a
    # tandem duplicate was collapsed, so bound the published length.
    published="$OUTDIR/$sample/organelle_assembly.fasta"
    if [[ -s "$published" ]]; then
        tgt_bp=$(grep -v '^>' "$published" | tr -d '\n' | wc -c)
    fi
    target="${SAMPLE_TARGET[$sample]}"
    bounds="tests/integration/expected/${target}/bin_bounds.json"
    min_bp=$(jq .target_min_bp "$bounds")
    max_bp=$(jq .target_max_bp "$bounds")
    max_contigs=$(jq .target_max_contigs "$bounds")
    if (( tgt_bp < min_bp || tgt_bp > max_bp )); then
        echo "FAIL: $sample target ${tgt_bp} bp outside [${min_bp}, ${max_bp}]"
        FAILED=1
    elif (( n_contigs > max_contigs )); then
        echo "FAIL: $sample $n_contigs contigs > max ${max_contigs}"
        FAILED=1
    else
        echo "OK:   $sample target ${tgt_bp} bp / ${n_contigs} contigs"
    fi
    # C3 must select on its own evidence — the assertion whose absence
    # let plant_pt pass while selecting nothing (task 23 §3).
    n_selected=$(jq -r '.n_target_selected // 0' "$meta")
    if (( n_selected < 1 )); then
        echo "FAIL: $sample n_target_selected=${n_selected} (expected >= 1)"
        FAILED=1
    else
        echo "OK:   $sample n_target_selected=${n_selected}"
    fi

    # No emitted contig may be a sibling organelle (spec §3.7.1).
    n_sibling=$(jq -r '
        [.contigs[]?
         | select(.classification == "sibling_organelle")
         | .contig_id] as $sib
        | [.contigs_selected[]? | select(. as $c | $sib | index($c))]
        | length' "$meta")
    if (( n_sibling > 0 )); then
        echo "FAIL: $sample emitted ${n_sibling} sibling_organelle contig(s)"
        FAILED=1
    else
        echo "OK:   $sample no sibling_organelle contigs emitted"
    fi

    # animal_mt: circularity must come from Flye's circ. column, not
    # from the end-overlap fallback (spec §3.7.4).
    if [[ "$target" == "animal_mt" ]]; then
        circular=$(jq -r '.circular' "$meta")
        circ_method=$(jq -r '.circular_method // "missing"' "$meta")
        if [[ "$circular" != "true" ]]; then
            echo "FAIL: $sample animal_mt target not detected circular"
            FAILED=1
        elif [[ "$circ_method" != "flye_circ" ]]; then
            echo "FAIL: $sample circular_method=${circ_method} (expected flye_circ)"
            FAILED=1
        else
            echo "OK:   $sample circular via ${circ_method}"
        fi
    fi

    # Post-assembly cross-check on the same signal the gate now uses
    # (spec §2.1.5, task 25 §3.1): how much assembled sequence binned as
    # the sibling organelle, and did that trip the report warning.
    # Note: jq's // treats `false` as empty, and sibling_carryover_warning
    # is legitimately false on a clean assembly — test for the key, not
    # for a truthy value.
    sib_frac=$(jq -r '
        if has("sibling_carryover")
           and (.sibling_carryover | has("sibling_organelle_fraction"))
        then .sibling_carryover.sibling_organelle_fraction
        else "missing" end' "$meta")
    sib_warn=$(jq -r '
        if has("sibling_carryover")
           and (.sibling_carryover | has("sibling_carryover_warning"))
        then .sibling_carryover.sibling_carryover_warning
        else "missing" end' "$meta")
    if [[ "$sib_frac" == "missing" || "$sib_warn" == "missing" ]]; then
        echo "FAIL: $sample sibling_carryover not recorded in bin_metadata.json"
        FAILED=1
    else
        echo "OK:   $sample sibling_carryover fraction=${sib_frac} warning=${sib_warn}"
    fi
done


# Every diagnostic must exist for every assembling fixture: a failure
# in one no longer fails the sample, so it is caught here.
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    metadata="$OUTDIR/$sample/metadata.json"
    for diagnostic in graph_svg organelle_map_svg depth_track; do
        if jq -e ".diagnostics.${diagnostic}.present == true" \
            "$metadata" > /dev/null; then
            echo "OK:   $sample $diagnostic present"
        else
            echo "FAIL: $sample $diagnostic missing:" \
                "$(jq -r ".diagnostics.${diagnostic}.unavailable_reason" "$metadata")"
            FAILED=1
        fi
    done
done

# Read depth (TARGET_DEPTH). The mapped median must agree with Flye's
# length-weighted mean over the selected contigs to within a broad ratio;
# a ratio survives run-to-run assembly variation. INT-ANIMAL-01 is
# circular, so its ends must not dip: that checks the circular fold.
DEPTH_RATIO_MIN=0.5
DEPTH_RATIO_MAX=2
DEPTH_END_BP=500
DEPTH_END_MIN_FRACTION=0.5
for sample in "${SAMPLES[@]}"; do
    metadata="$OUTDIR/$sample/metadata.json"
    depth_json="$OUTDIR/$sample/diagnostics/depth.json"
    if [[ ! -s "$depth_json" ]]; then
        echo "FAIL: $sample diagnostics/depth.json missing or empty"
        FAILED=1
        continue
    fi
    summary=$(jq -r \
        --argjson lo "$DEPTH_RATIO_MIN" --argjson hi "$DEPTH_RATIO_MAX" '
        .assembly as $a
        | ($a.bin_metadata.contigs_selected // []) as $sel
        | [$a.contigs[] | select(.contig as $c | $sel | index($c))] as $t
        | (($t | map(.length * .coverage) | add)
           / ($t | map(.length) | add)) as $flye
        | ($a.depth.sample_median / $flye) as $r
        | "\(if $r >= $lo and $r <= $hi then "OK" else "FAIL" end)"
          + " mapped median \($a.depth.sample_median)x, Flye \($flye)x,"
          + " gate_estimate_ratio \($a.depth.gate_estimate_ratio)"
        ' "$metadata" 2>&1) || summary="FAIL $summary"
    echo "${summary%% *}: $sample ${summary#* }"
    [[ "$summary" == OK* ]] || FAILED=1
done

depth_json="$OUTDIR/INT-ANIMAL-01/diagnostics/depth.json"
if ! jq -e --argjson bp "$DEPTH_END_BP" \
    --argjson min "$DEPTH_END_MIN_FRACTION" '
    def mean: add / length;
    .contigs[0]
    | ([1, ($bp / .window_size | floor)] | max) as $n
    | .circular
      and (.windows[:$n] | mean) >= $min * .median
      and (.windows[-$n:] | mean) >= $min * .median
    ' "$depth_json" > /dev/null; then
    echo "FAIL: INT-ANIMAL-01 depth dips at the ends of a circular contig"
    FAILED=1
else
    echo "OK:   INT-ANIMAL-01 depth holds across the circular origin"
fi

# BANDAGE_NG is real (task 17), and the graph ships as a node-labelled,
# hover-interactive SVG rather than a flat PNG (task 47). Checked via
# the COLLATE bundle's diagnostics/ copy, not the assembly/
# publish_intermediates copy — this is the only surface that can catch
# BandageNG changing its SVG output shape under a future container
# bump (task 47 §5.3). Task 52 moves this stage after BIN_TARGET and
# adds the colouring invariants below, cross-checked against the
# bin_metadata.json the loop above already read.
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    svg="$OUTDIR/$sample/diagnostics/graph.svg"
    meta="$OUTDIR/$sample/bin_target/bin_metadata.json"
    if [[ ! -s "$svg" ]]; then
        echo "FAIL: $sample graph SVG missing or empty"
        FAILED=1
        continue
    fi
    if ! grep -q '<svg' "$svg" || ! grep -q 'data-node=' "$svg"; then
        echo "FAIL: $sample graph SVG has no <svg> root or no data-node features"
        FAILED=1
    else
        echo "OK:   $sample graph SVG has node-labelled features"
    fi

    # BandageNG/annotate_graph_svg.py wrap each <g ...> opening tag
    # across several lines (attrs-per-line), so every multi-attribute
    # match below works on a single-line-flattened copy, not the file
    # as written.
    svg_flat=$(tr '\n' ' ' < "$svg")

    # Every *node* group's fill must be one of the five bucket/neutral
    # colours (task 52 §3.4) — no sentinel fill (#000001, ...) leaks
    # through now that the recolour path branches on bucket. Scoped to
    # <g data-node=...> wrappers specifically: background/stroke
    # elements (e.g. the white canvas rect) legitimately carry other
    # fills and were never sentinel-recoloured in the first place.
    bad_fills=$(grep -oP '<g\b[^>]*data-node="[^"]*"[^>]*>' <<< "$svg_flat" \
        | grep -oP 'fill="#[0-9a-fA-F]{6}"' | sort -u \
        | grep -v -E 'fill="#(2ca02c|ff7f0e|7f7f7f|9467bd|c8c8c8)"' || true)
    if [[ -n "$bad_fills" ]]; then
        echo "FAIL: $sample graph SVG has non-bucket node fill(s): ${bad_fills}"
        FAILED=1
    else
        echo "OK:   $sample graph SVG node fills are all bucket colours"
    fi

    # Every selected target contig's traversed node(s) must read as
    # target or mixed — never off-target/secondary/unknown. Parses
    # each node's data-contigs/data-bucket pair (data-contigs already
    # carries the parsed graph_path traversal — no edge numbers or
    # graph_path re-parsing needed here), splits the contig list on
    # commas and checks exact membership, not substring match (so
    # contig_1 doesn't false-match contig_10/contig_11).
    selected=$(jq -r '.contigs_selected[]? // empty' "$meta")
    node_count=0
    bad_target_nodes=0
    while IFS= read -r node_tag; do
        [[ -z "$node_tag" ]] && continue
        node_count=$((node_count + 1))
        contigs_csv=$(grep -oP 'data-contigs="\K[^"]*' <<< "$node_tag")
        bucket=$(grep -oP 'data-bucket="\K[^"]*' <<< "$node_tag")
        IFS=',' read -ra node_contigs <<< "$contigs_csv"
        while IFS= read -r contig; do
            [[ -z "$contig" ]] && continue
            for c in "${node_contigs[@]}"; do
                if [[ "$c" == "$contig" && "$bucket" != "target" \
                    && "$bucket" != "mixed" ]]; then
                    echo "FAIL: $sample node traversed by selected contig $contig has data-bucket=$bucket"
                    FAILED=1
                    bad_target_nodes=1
                fi
            done
        done <<< "$selected"
    done < <(grep -oP '<g\b[^>]*data-contigs="[^"]*"[^>]*data-bucket="[^"]*"[^>]*>' \
        <<< "$svg_flat")
    if (( node_count == 0 )); then
        echo "FAIL: $sample graph SVG has no data-contigs/data-bucket node to check"
        FAILED=1
    elif (( bad_target_nodes == 0 )); then
        echo "OK:   $sample all nodes traversed by selected target contig(s) are target/mixed"
    fi

    # The target must actually be visible in the picture.
    if grep -q 'data-bucket="target"' "$svg" || grep -q 'data-bucket="mixed"' "$svg"; then
        echo "OK:   $sample graph SVG shows at least one target/mixed node"
    else
        echo "FAIL: $sample graph SVG has no target or mixed node"
        FAILED=1
    fi
done


# Plastid canonicalisation (C4) is real (task 20):
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    meta="$OUTDIR/$sample/bin_target/bin_metadata.json"
    iso_dir="$OUTDIR/$sample/bin_target/plastid_isoforms"

    if [[ "$sample" != "INT-PLANT-01-pt" ]]; then
        if [[ -d "$iso_dir" ]]; then
            echo "FAIL: $sample unexpected plastid_isoforms/ directory"
            FAILED=1
        else
            echo "OK:   $sample no plastid_isoforms/ (not plant_pt)"
        fi
        continue
    fi

    if [[ ! -s "$meta" ]]; then
        echo "FAIL: $sample bin_metadata.json missing"
        FAILED=1
        continue
    fi

    branch=$(jq -r '.plastid_canonicalisation.branch // empty' "$meta")
    case "$branch" in
        canonical)
            tgt="$OUTDIR/$sample/bin_target/target.fasta"
            if [[ -s "$iso_dir/path1.fasta" && -s "$iso_dir/path2.fasta" ]]; then
                echo "OK:   $sample plastid_isoforms/path{1,2}.fasta present"
            else
                echo "FAIL: $sample plastid_isoforms/path1.fasta or path2.fasta missing"
                FAILED=1
            fi
            if cmp -s "$iso_dir/path1.fasta" "$tgt"; then
                echo "OK:   $sample target.fasta == plastid_isoforms/path1.fasta"
            else
                echo "FAIL: $sample target.fasta differs from plastid_isoforms/path1.fasta"
                FAILED=1
            fi
            # Task 24: the substitution is conditional on C3 having
            # selected a plant_pt contig. Assert both together so a
            # confident plastome can never again ship off a 3-edge
            # graph alone (spec §3.6 step 5).
            applied=$(jq -r '
                .plastid_canonicalisation.substitution_applied' "$meta")
            n_selected=$(jq -r '.n_target_selected // 0' "$meta")
            src=$(jq -r '.target_source // "missing"' "$meta")
            if [[ "$applied" == "true" && $n_selected -ge 1 ]]; then
                echo "OK:   $sample substitution_applied with n_target_selected=${n_selected}"
            else
                echo "FAIL: $sample substitution_applied=${applied} n_target_selected=${n_selected}"
                FAILED=1
            fi
            if [[ "$src" == "c4_plastid_path1" ]]; then
                echo "OK:   $sample target_source=${src}"
            else
                echo "FAIL: $sample target_source=${src} (expected c4_plastid_path1)"
                FAILED=1
            fi
            ;;
        resolved_circle)
            if [[ -d "$iso_dir" ]]; then
                echo "FAIL: $sample resolved_circle but plastid_isoforms/ exists"
                FAILED=1
            else
                echo "OK:   $sample resolved_circle, no plastid_isoforms/"
            fi
            ;;
        non_canonical)
            n=$(jq -r '.plastid_canonicalisation.edge_count // "?"' "$meta")
            echo "WARN: $sample plastid graph non_canonical (edge_count=$n)"
            ;;
        *)
            echo "FAIL: $sample plastid_canonicalisation branch missing or unrecognised ($branch)"
            FAILED=1
            ;;
    esac
done

# BLAST_VALIDATE is real (task 21). Asserted over ASSEMBLING_SAMPLES,
# not SAMPLES: a sample that soft-fails the coverage gate never
# reaches BIN_TARGET and so produces no blast.tsv at all.
declare -A EXPECTED_TITLE_SUBSTR=(
    [INT-ANIMAL-01]="Acyrthosiphon"
    [INT-PLANT-01-pt]="plastid|chloroplast"
)
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    tsv="$OUTDIR/$sample/blast_validate/${sample}.blast.tsv"
    tgt="$OUTDIR/$sample/bin_target/target.fasta"
    if [[ ! -e "$tsv" ]]; then
        echo "FAIL: $sample blast.tsv missing"
        FAILED=1
        continue
    fi
    # An empty target.fasta (no C3 selection, or a withheld C4
    # substitution) legitimately yields an empty TSV — only demand
    # hits when there was actually a query.
    if [[ ! -s "$tgt" ]]; then
        echo "SKIP: $sample target.fasta empty — no BLAST query expected"
        continue
    fi
    if [[ ! -s "$tsv" ]]; then
        echo "FAIL: $sample blast.tsv empty but target.fasta is non-empty"
        FAILED=1
        continue
    fi
    # Column 8 is stitle. Grep is line-wise; case-insensitive substr match.
    if ! head -n 5 "$tsv" | cut -f8 \
            | grep -qEi "${EXPECTED_TITLE_SUBSTR[$sample]}"; then
        echo "FAIL: $sample top-5 hits do not mention '${EXPECTED_TITLE_SUBSTR[$sample]}'"
        FAILED=1
    else
        echo "OK:   $sample BLAST top hits look on-target"
    fi
done

# MINIPROT_CDS + EXTRACT_BARCODES are real (task 30). Asserted over
# ASSEMBLING_SAMPLES, not SAMPLES — INT-PLANT-01-mt never reaches
# BIN_TARGET (see ASSEMBLING_SAMPLES above), so it has no cds.gff /
# barcodes.fasta at all (task 21 §4's standing consequence).
#
# expected_loci.txt carries a broader gene-completeness list than the
# barcode panel (assets/loci.json) — e.g. it names plant_pt tRNA genes
# that miniprot cannot recover at all. Only the intersection is a
# barcode candidate; even within that intersection, recovery depends
# on real assembly identity against a comprehensive, multi-species
# protein panel and is not guaranteed per-locus (task 29's own go/no-go
# measurement already flagged animal_mt CYTB as borderline under the
# broad panel — task 30 outcomes confirms it misses the identity floor
# on this fixture). So individual misses are WARN, not FAIL; only an
# empty barcodes.fasta (nothing recovered at all) is a hard failure.
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    cds_gff="$OUTDIR/$sample/cds/${sample}.cds.gff"
    barcodes="$OUTDIR/$sample/barcodes/barcodes.fasta"
    validation_tsv="$OUTDIR/$sample/barcodes/${sample}.validation.tsv"

    if [[ ! -s "$barcodes" ]]; then
        echo "FAIL: $sample barcodes.fasta missing or empty"
        FAILED=1
        continue
    fi

    target="${SAMPLE_TARGET[$sample]}"
    expected_loci="tests/integration/expected/${target}/expected_loci.txt"
    found=0; candidates=0; partial=0
    while IFS= read -r locus; do
        if ! jq -e --arg g "$locus" \
                "[.${target}[] | (.gene? // .) | ascii_downcase] | index(\$g | ascii_downcase)" \
                assets/loci.json >/dev/null; then
            continue  # not a barcode-panel locus — nothing to recover
        fi
        (( candidates++ )) || true
        if grep -q ">${locus}_" "$barcodes"; then
            (( found++ )) || true
            # A partial still counts as recovered (task 51 §3.5 —
            # never dropped from the count, only shown distinctly).
            if [[ -s "$validation_tsv" ]] && awk -F'\t' -v g="$locus" \
                    '$1==g && $2=="partial" {found=1} END{exit !found}' \
                    "$validation_tsv"; then
                (( partial++ )) || true
            fi
        else
            echo "WARN: $sample missing barcode $locus (not a hard fail — task 30 outcomes)"
        fi
    done < "$expected_loci"
    if (( found > 0 )); then
        partial_suffix=""
        (( partial > 0 )) && partial_suffix=" (${partial} partial)"
        echo "OK:   $sample ${found}/${candidates} barcode-panel loci" \
             "recovered${partial_suffix}"
    else
        echo "FAIL: $sample recovered 0/${candidates} barcode-panel loci"
        FAILED=1
    fi

    # validation.tsv carries one row per panel locus (found or not).
    if [[ ! -s "$validation_tsv" ]]; then
        echo "FAIL: $sample validation.tsv missing or empty"
        FAILED=1
    else
        n_loci=$(jq -r ".${target} | length" assets/loci.json)
        n_rows=$(( $(wc -l < "$validation_tsv") - 1 ))
        if (( n_rows < n_loci )); then
            echo "FAIL: $sample validation.tsv has ${n_rows} rows, expected >= ${n_loci} panel loci"
            FAILED=1
        else
            echo "OK:   $sample validation.tsv has ${n_rows} rows (>= ${n_loci} panel loci)"
        fi
        # The number of flagged barcodes depends on Flye's consensus, so
        # only the column and its values are checked. A primer-defined
        # barcode (method, col 18) has no reading frame.
        if awk -F'\t' '
                NR==1 {for (i=1; i<=NF; i++) if ($i=="frame_ok") c=i; next}
                c && $18=="primers" {if ($c!="not_applicable") bad=1; next}
                c && ($2=="pass" || $2=="partial") \
                    && $c!="true" && $c!="false" {bad=1}
                END {exit !(c && !bad)}' "$validation_tsv"; then
            echo "OK:   $sample validation.tsv has frame_ok on every" \
                 "recovered barcode"
        else
            echo "FAIL: $sample validation.tsv lacks frame_ok on a" \
                 "recovered barcode"
            FAILED=1
        fi
    fi

    # Coherence invariant (task 30 §3, relaxed by task 51 §3.3): every
    # barcodes.fasta record is either identical to a cds.gff row
    # (pass) or a contiguous sub-span of exactly one such row
    # (partial) — asserted in CI, not just unit tests. Read
    # seqid/start/end (emitted span, cols 4-6) and, for a partial,
    # source_start/source_end (cols 11-12) from validation.tsv rather
    # than parsing the FASTA header — both locus and seqid can
    # themselves contain underscores (e.g. "contig_10"), which makes
    # the <locus>_<seqid>_<start>_<end> header ambiguous to split back
    # apart. Primer-defined barcodes are the one exception: they are not
    # CDS, and are checked against their primer sites below.
    if [[ ! -s "$cds_gff" ]]; then
        echo "FAIL: $sample cds.gff missing or empty"
        FAILED=1
        continue
    fi
    mismatch=0
    while IFS=$'\t' read -r seqid start end; do
        if ! awk -F'\t' -v s="$seqid" -v a="$start" -v b="$end" \
                '$1==s && $3=="CDS" && $4==a && $5==b {found=1}
                 END{exit !found}' "$cds_gff"; then
            echo "FAIL: $sample pass barcode at ${seqid}:${start}-${end} has no matching cds.gff row"
            mismatch=1
            FAILED=1
        fi
    done < <(awk -F'\t' 'NR>1 && $2=="pass" && $18!="primers" {print $4"\t"$5"\t"$6}' "$validation_tsv")
    while IFS=$'\t' read -r seqid start end source_start source_end; do
        if ! awk -F'\t' -v s="$seqid" -v a="$source_start" -v b="$source_end" \
                '$1==s && $3=="CDS" && $4==a && $5==b {found=1}
                 END{exit !found}' "$cds_gff"; then
            echo "FAIL: $sample partial barcode's source span" \
                 "${seqid}:${source_start}-${source_end} has no matching" \
                 "cds.gff row"
            mismatch=1
            FAILED=1
        elif (( start < source_start || end > source_end )); then
            echo "FAIL: $sample partial barcode at ${seqid}:${start}-${end}" \
                 "is not inside its source span" \
                 "${source_start}-${source_end}"
            mismatch=1
            FAILED=1
        fi
    done < <(awk -F'\t' \
        'NR>1 && $2=="partial" {print $4"\t"$5"\t"$6"\t"$11"\t"$12}' \
        "$validation_tsv")
    if (( mismatch == 0 )); then
        echo "OK:   $sample all CDS barcodes match or lie within a" \
             "cds.gff row"
    fi
done

# Primer-defined barcodes: each is labelled as its panel region, has its
# primers cut off, and sits where it should relative to the annotation,
# never at fixed coordinates (rule 19).
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    [[ -s "$OUTDIR/$sample/barcodes/${sample}.validation.tsv" ]] || continue
    if ! python3 - "$OUTDIR/$sample" "$sample" "${SAMPLE_TARGET[$sample]}" <<'PY'
import csv
import json
import re
import sys
from pathlib import Path

root, sample, target = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
# Barcode -> the features its two ends must lie in, or (between) the
# features it must lie between.
ENDS_IN = {'psbA': ('trnH-GUG', 'psbA'), '12S': ('rrnS', 'rrnS'),
           '16S': ('rrnL', 'rrnL')}
BETWEEN = {'trnL': ('trnT-UGU', 'trnF-GAA')}

panel = json.loads(Path('assets/loci.json').read_text())
loci = [e for e in panel[target] if isinstance(e, dict)]
with open(root / 'barcodes' / f'{sample}.validation.tsv') as fh:
    all_rows = list(csv.DictReader(fh, delimiter='\t'))
records = [r.partition('\n') for r in
           (root / 'barcodes.fasta').read_text().split('>')[1:]]
features = {}
for line in (root / 'organelle_annotation.gff').read_text().splitlines():
    fields = line.split('\t')
    if len(fields) != 9 or fields[2] not in ('mRNA', 'tRNA', 'rRNA'):
        continue
    name = (re.search(r'Target=\S+_(\S+) ', fields[8])
            or re.search(r'(?:^|;)Name=([^;]+)', fields[8]))
    if name:
        features.setdefault((fields[0], name[1]), []).append(
            (int(fields[3]), int(fields[4])))
complement = str.maketrans('ACGT', 'TGCA')


def problem(locus):
    gene = locus['gene']
    rows = [r for r in all_rows if r['gene'] == gene]
    if len(rows) != 1 or rows[0]['status'] != 'pass':
        return f"not recovered once: {[(r['status'], r['reason']) for r in rows]}"
    row = rows[0]
    if (row['region'], row['method']) != (locus['region'], 'primers'):
        return 'not labelled as its panel region'
    if row['gene_overlap'] == 'false':
        return 'gene_overlap is false'
    # Neither test organism needs a fallback pair.
    if row['forward_primer'] != locus['forward']['name']:
        return f"used fallback primers {row['forward_primer']}"
    start, end = int(row['start']), int(row['end'])

    def spans(name):
        return features.get((row['seqid'], name), [])

    def inside(position, name):
        return any(a <= position <= b for a, b in spans(name))

    if gene in ENDS_IN:
        one, two = ENDS_IN[gene]
        placed = ((inside(start, one) and inside(end, two))
                  or (inside(end, one) and inside(start, two)))
    else:
        one, two = BETWEEN[gene]
        placed = any(min(a[1], b[1]) < start and end < max(a[0], b[0])
                     for a in spans(one) for b in spans(two))
    if not placed:
        return f'{start}-{end} is misplaced: {one} {spans(one)}, {two} {spans(two)}'
    found = [(h, q.replace('\n', '')) for h, _, q in records
             if h.startswith(f'{gene}_')]
    if len(found) != 1:
        return f'{len(found)} records in barcodes.fasta'
    header, seq = found[0]
    if f"region={locus['region'].replace(' ', '_')} method=primers" not in header:
        return f'FASTA header does not name the region: {header}'
    if not len(seq) == int(row['length_nt']) == end - start + 1:
        return 'length disagrees between barcodes.fasta and validation.tsv'
    if (locus['forward']['seq'] in seq
            or locus['reverse']['seq'].translate(complement)[::-1] in seq):
        return 'sequence still contains a primer'
    print(f"OK:   {sample} {gene} barcode is the {locus['region']},"
          f' {len(seq)} nt, correctly placed')
    return None


failed = False
for locus in loci:
    issue = problem(locus)
    if issue:
        failed = True
        print(f"FAIL: {sample} {locus['gene']} barcode {issue}")
sys.exit(failed)
PY
    then
        FAILED=1
    fi
done

# ROTATE_TARGET (task 76): animal_mt circular contigs are rotated to start
# at COX1 on the forward strand; plant_pt plastomes are turned to the
# conventional LSC and SSC orientations. Which way a contig or region was
# turned is not asserted — it follows Flye's output strand.
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    rotation_json="$OUTDIR/$sample/diagnostics/rotation.json"
    if [[ ! -s "$rotation_json" ]]; then
        echo "FAIL: $sample diagnostics/rotation.json missing or empty"
        FAILED=1
        continue
    fi
    rotation_status=$(jq -r '.status' "$rotation_json")
    if [[ "${SAMPLE_TARGET[$sample]}" != animal_mt ]]; then
        frame=$(jq -r '.plant_pt_frame
            | "\(.lsc) \(.lsc_anchor) \(.ssc) \(.ssc_anchor) \(.junctions)"' \
            "$rotation_json")
        frame_re='^(oriented|reversed) [A-Za-z0-9]+ (oriented|swapped)'
        frame_re+=' [A-Za-z0-9]+ link_consistent$'
        if [[ "$rotation_status" == framed && "$frame" =~ $frame_re \
                && "$frame" != *null* ]]; then
            echo "OK:   $sample plastome frame set ($frame)"
        else
            echo "FAIL: $sample plastome frame status='$rotation_status'" \
                 "frame='$frame'"
            FAILED=1
        fi

        if cmp -s "$OUTDIR/$sample/organelle_assembly.fasta" \
                "$OUTDIR/$sample/diagnostics/plastid_isoforms/path1.fasta"; then
            echo "OK:   $sample shipped assembly is the reoriented path1"
        else
            echo "FAIL: $sample organelle_assembly.fasta differs from" \
                 "diagnostics/plastid_isoforms/path1.fasta"
            FAILED=1
        fi

        psba=$(awk -F'\t' -v w="$PLASTOME_PSBA_WINDOW_BP" '
            $3=="mRNA" && $7=="-" && $5 <= w && $9 ~ /_psbA[ ;]/ {n++}
            END {print n+0}' "$OUTDIR/$sample/organelle_annotation.gff")
        if (( psba == 1 )); then
            echo "OK:   $sample psbA on - strand within the first" \
                 "${PLASTOME_PSBA_WINDOW_BP} bp"
        else
            echo "FAIL: $sample ${psba} psbA features on - strand within" \
                 "the first ${PLASTOME_PSBA_WINDOW_BP} bp, expected 1"
            FAILED=1
        fi

        bad_tandem=$(jq -r '
            [.contigs[] | select(.tandem.status != "not_tested")
             | .contig_id] | join(",")' "$rotation_json")
        if [[ -z "$bad_tandem" ]]; then
            echo "OK:   $sample every contig tandem.status not_tested"
        else
            echo "FAIL: $sample tandem.status not 'not_tested' for:" \
                 "$bad_tandem"
            FAILED=1
        fi
        continue
    fi

    bad_tandem=$(jq -r '
        [.contigs[] | select(.tandem.status != "single"
                             and .tandem.status != "collapsed")
         | "\(.contig_id)=\(.tandem.status)"] | join(",")' "$rotation_json")
    if [[ -z "$bad_tandem" ]]; then
        echo "OK:   $sample every contig tandem.status single or collapsed"
    else
        echo "FAIL: $sample tandem.status not single/collapsed: $bad_tandem"
        FAILED=1
    fi
    tandem_status=$(jq -r '.contigs[0].tandem.status' "$rotation_json")

    anchor_gene=$(jq -r '.contigs[0].anchor_gene' "$rotation_json")
    fallback=$(jq -r '.contigs[0].fallback' "$rotation_json")
    if [[ "$rotation_status" == rotated && "$anchor_gene" == COX1 \
            && "$fallback" == false ]]; then
        echo "OK:   $sample rotated to start at COX1 (no fallback)"
    else
        echo "FAIL: $sample rotation status='$rotation_status'" \
             "anchor_gene='$anchor_gene' fallback='$fallback'," \
             "expected rotated / COX1 / false"
        FAILED=1
    fi

    rotated_len=$(jq -r '.contigs[0].length_bp' "$rotation_json")
    rotated_id=$(jq -r '.contigs[0].contig_id' "$rotation_json")
    binned_len=$(jq -r --arg id "$rotated_id" \
        '.contigs[] | select(.contig_id == $id) | .length_bp' \
        "$OUTDIR/$sample/bin_target/bin_metadata.json")
    input_len=$(jq -r '.contigs[0].input_length_bp' "$rotation_json")
    if [[ "$input_len" == "$binned_len" ]]; then
        echo "OK:   $sample rotation input length matches binned" \
             "(${input_len} bp)"
    else
        echo "FAIL: $sample rotation input length ${input_len} != binned" \
             "length ${binned_len}"
        FAILED=1
    fi
    if [[ "$tandem_status" == collapsed ]]; then
        echo "OK:   $sample tandem duplicate collapsed:" \
             "${input_len} bp -> ${rotated_len} bp"
    elif [[ "$rotated_len" != "$input_len" ]]; then
        echo "FAIL: $sample length changed ${input_len} -> ${rotated_len}" \
             "without a collapse (tandem='${tandem_status}')"
        FAILED=1
    else
        echo "OK:   $sample rotation preserved contig length (${rotated_len} bp)"
    fi

    # Highest-scoring COX1 hit, picked in awk rather than `sort | head -1`:
    # head closing the pipe early makes sort exit 2 under pipefail.
    cox1_best=$(awk -F'\t' -v id="$rotated_id" '
        $1==id && $3=="mRNA" && $9 ~ /Target=[^ ;]*_COX1 / \
            && (!seen || $6+0 > best) {
            seen = 1; best = $6+0; line = $6 "\t" $4 "\t" $7 }
        END { if (seen) print line }' \
        "$OUTDIR/$sample/cds/$sample.cds.gff")
    cox1_start=$(cut -f2 <<<"$cox1_best")
    cox1_strand=$(cut -f3 <<<"$cox1_best")
    if [[ "$cox1_strand" == "+" && -n "$cox1_start" \
            && "$cox1_start" -le "$ROTATION_COX1_TOLERANCE_BP" ]]; then
        echo "OK:   $sample cds.gff COX1 on + strand starting at" \
             "${cox1_start} (<= ${ROTATION_COX1_TOLERANCE_BP})"
    else
        echo "FAIL: $sample cds.gff COX1 strand='${cox1_strand}'" \
             "start='${cox1_start}', expected + within" \
             "${ROTATION_COX1_TOLERANCE_BP} bp of position 1"
        FAILED=1
    fi
done

# ANNOTATE is real (task 31). animal_mt: cds.gff CDS + MITOS2 tRNA/rRNA
# merge, checked against expected/animal_mt/annotation_bounds.json.
# plant_pt: barrnap tRNA/rRNA merge (task 65).
annotation_summary="$OUTDIR/INT-ANIMAL-01/annotation/annotation_summary.json"
annotation_gff="$OUTDIR/INT-ANIMAL-01/annotation/INT-ANIMAL-01.gff"
bounds="tests/integration/expected/animal_mt/annotation_bounds.json"
if [[ ! -s "$annotation_summary" ]]; then
    echo "FAIL: INT-ANIMAL-01 annotation_summary.json missing or empty"
    FAILED=1
else
    status=$(jq -r '.status' "$annotation_summary")
    if [[ "$status" != "ok" ]]; then
        echo "FAIL: INT-ANIMAL-01 annotation status='$status', expected 'ok'"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 annotation status='ok'"
    fi

    # task 41: a configured annotator yielding zero features must
    # never publish as 'ok' — this is the plumbing-level guard behind
    # the tRNA/rRNA floors above (they test biology; this tests that
    # a real annotator failure names itself).
    if [[ "$status" == "annotator_failed" ]]; then
        echo "FAIL: INT-ANIMAL-01 annotation status='annotator_failed' — $(jq -r '.reason' "$annotation_summary")"
        mitos_log="$OUTDIR/INT-ANIMAL-01/annotation/mitos.log"
        [[ -s "$mitos_log" ]] && cat "$mitos_log"
        FAILED=1
    fi

    cds_source_miniprot=$(jq -r '.cds_source.miniprot' "$annotation_summary")
    if [[ "$cds_source_miniprot" == "null" || "$cds_source_miniprot" -le 0 ]]; then
        echo "FAIL: INT-ANIMAL-01 cds_source.miniprot='$cds_source_miniprot', expected > 0"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 cds_source.miniprot=$cds_source_miniprot"
    fi

    n_cds=$(jq -r '.feature_counts.CDS' "$annotation_summary")
    n_trna=$(jq -r '.feature_counts.tRNA' "$annotation_summary")
    n_rrna=$(jq -r '.feature_counts.rRNA' "$annotation_summary")
    min_cds=$(jq -r '.min_cds' "$bounds")
    min_trna=$(jq -r '.min_trna' "$bounds")
    min_rrna=$(jq -r '.min_rrna' "$bounds")

    for pair in "CDS:$n_cds:$min_cds" "tRNA:$n_trna:$min_trna" "rRNA:$n_rrna:$min_rrna"; do
        IFS=: read -r label n min <<< "$pair"
        if (( n < min )); then
            echo "FAIL: INT-ANIMAL-01 ${label} count ${n} below floor ${min}"
            FAILED=1
        else
            echo "OK:   INT-ANIMAL-01 ${label} count ${n} (>= ${min})"
        fi
    done

    while IFS= read -r gene; do
        if ! grep -qi "${gene}" "$annotation_gff"; then
            echo "FAIL: INT-ANIMAL-01 required gene '$gene' absent from annotation GFF"
            FAILED=1
        else
            echo "OK:   INT-ANIMAL-01 required gene '$gene' present in annotation GFF"
        fi
    done < <(jq -r '.required_genes[]' "$bounds")

    # Outcome assertion (task 39 §7): the counts above are floors, so a
    # run that silently stops rescuing ATP8 still passes them. Assert
    # the genes are reported *found* — keyed on absence from
    # protein_coding_genes_missing rather than presence in cds_rescued,
    # so this stays true if miniprot itself later calls them.
    while IFS= read -r gene; do
        if jq -e --arg g "$gene" \
                '.protein_coding_genes_missing | index($g)' \
                "$annotation_summary" >/dev/null; then
            echo "FAIL: INT-ANIMAL-01 '$gene' reported missing — it is present and should be found (task 39)"
            FAILED=1
        else
            echo "OK:   INT-ANIMAL-01 '$gene' not reported missing"
        fi
    done < <(jq -r '.required_protein_coding[]?' "$bounds")

    n_conflicts=$(jq -r '.cds_crosscheck.coordinate_conflicts | length' "$annotation_summary")
    max_conflicts=$(jq -r '.max_cds_crosscheck_conflicts' "$bounds")
    if (( n_conflicts > max_conflicts )); then
        echo "FAIL: INT-ANIMAL-01 cds_crosscheck conflicts ${n_conflicts} exceeds max ${max_conflicts}"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 cds_crosscheck conflicts ${n_conflicts} (<= ${max_conflicts})"
    fi

    # Provenance (task 31 §1, narrowed by task 39 §4): every CDS row
    # with source == miniprot traces exactly to a cds.gff row; every
    # CDS row that does not (source == mitos) must be a rescued
    # feature, i.e. its mRNA's Name appears in cds_rescued. This still
    # catches the original accident — MITOS2 silently supplanting a
    # miniprot call — while permitting the deliberate rescue.
    cds_gff="$OUTDIR/INT-ANIMAL-01/cds/INT-ANIMAL-01.cds.gff"
    mismatch=0
    while IFS=$'\t' read -r seqid start end; do
        if ! awk -F'\t' -v s="$seqid" -v a="$start" -v b="$end" \
                '$1==s && $3=="CDS" && $4==a && $5==b {found=1}
                 END{exit !found}' "$cds_gff"; then
            echo "FAIL: INT-ANIMAL-01 annotation CDS at ${seqid}:${start}-${end} (source=miniprot) has no matching cds.gff row"
            mismatch=1
            FAILED=1
        fi
    done < <(awk -F'\t' '$2=="miniprot" && $3=="CDS" {print $1"\t"$4"\t"$5}' "$annotation_gff")
    if (( mismatch == 0 )); then
        echo "OK:   INT-ANIMAL-01 all miniprot-sourced CDS features trace to cds.gff"
    fi

    # Rescue agreement (task 39 §7): cds_rescued and the GFF source
    # column must name exactly the same genes.
    # Split attributes on ';' and match the key exactly — a substring
    # match on 'Name=' also hits the rescued feature's OriginalName=.
    rescued_in_gff=$(awk -F'\t' '$2=="mitos" && $3=="mRNA" {
            n = split($9, a, ";")
            for (i = 1; i <= n; i++)
                if (a[i] ~ /^Name=/) { sub(/^Name=/, "", a[i]); print a[i] }
        }' "$annotation_gff" | sort -u)
    rescued_in_summary=$(jq -r '.cds_rescued[]?' "$annotation_summary" | sort -u)
    if [[ "$rescued_in_gff" != "$rescued_in_summary" ]]; then
        echo "FAIL: INT-ANIMAL-01 cds_rescued ($rescued_in_summary) disagrees with mitos-sourced GFF mRNA Names ($rescued_in_gff)"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 cds_rescued agrees with the GFF source column"
    fi

    # Single-copy genome (task 78): each canonical gene has at most one
    # CDS feature. Weaker loci belong in secondary_loci, never the GFF.
    if [[ "$(jq -r '.single_copy // false' "$bounds")" == "true" ]]; then
        multi_copy=$(awk -F'\t' '$3=="mRNA" {
                n = split($9, a, ";")
                for (i = 1; i <= n; i++)
                    if (a[i] ~ /^Name=/) { sub(/^Name=/, "", a[i]); print a[i] }
            }' "$annotation_gff" | sort | uniq -d | paste -sd, -)
        if [[ -n "$multi_copy" ]]; then
            echo "FAIL: INT-ANIMAL-01 single-copy genes with more than one CDS feature: ${multi_copy}"
            FAILED=1
        else
            echo "OK:   INT-ANIMAL-01 every gene has at most one CDS feature (single-copy)"
        fi
        if ! jq -e '.secondary_loci | type == "array"' "$annotation_summary" >/dev/null; then
            echo "FAIL: INT-ANIMAL-01 secondary_loci is not a list on a single-copy target"
            FAILED=1
        else
            echo "OK:   INT-ANIMAL-01 secondary_loci lists $(jq '.secondary_loci | length' "$annotation_summary") loci"
        fi
    fi

    # Confidence scoring (task 40 §7): every CDS feature carries a
    # score triplet — presence, type and plausible range, not exact
    # values (a BLAST version bump would make pinned values fragile).
    n_mrna=$(awk -F'\t' '$3=="mRNA"' "$annotation_gff" | wc -l)
    n_cds_scores=$(jq -r '.cds_scores | length' "$annotation_summary")
    if [[ "$n_cds_scores" != "$n_mrna" ]]; then
        echo "FAIL: INT-ANIMAL-01 cds_scores has ${n_cds_scores} entries, expected ${n_mrna} (one per CDS feature — count in == count out)"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 cds_scores count matches CDS feature count (${n_cds_scores})"
    fi

    bad_scores=$(jq -r '
        [.cds_scores[]
         | select(
             (.pident != null and (.pident < 0 or .pident > 100))
             or (.qcovhsp != null and .qcovhsp < 0)
             or (.bitscore != null and .bitscore < 0)
           )] | length
    ' "$annotation_summary")
    if (( bad_scores > 0 )); then
        echo "FAIL: INT-ANIMAL-01 cds_scores has ${bad_scores} entries outside a plausible range"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 all cds_scores entries are within a plausible range"
    fi

    n_gff_missing_attrs=$(awk -F'\t' '
        $3=="mRNA" && $9 !~ /pident=/ {c++} END{print c+0}
    ' "$annotation_gff")
    if (( n_gff_missing_attrs > 0 )); then
        echo "FAIL: INT-ANIMAL-01 ${n_gff_missing_attrs} mRNA rows in the annotation GFF carry no pident= attribute"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 every mRNA row in the annotation GFF carries a pident= attribute"
    fi
fi

# plant_pt: barrnap tRNA/rRNA (task 65), checked against
# expected/plant_pt/annotation_bounds.json.
plant_summary="$OUTDIR/INT-PLANT-01-pt/annotation/annotation_summary.json"
plant_gff="$OUTDIR/INT-PLANT-01-pt/annotation/INT-PLANT-01-pt.gff"
plant_bounds="tests/integration/expected/plant_pt/annotation_bounds.json"
if [[ ! -s "$plant_summary" ]]; then
    echo "FAIL: INT-PLANT-01-pt annotation_summary.json missing or empty"
    FAILED=1
else
    status=$(jq -r '.status' "$plant_summary")
    non_cds_source=$(jq -r '.non_cds_source' "$plant_summary")
    n_cds=$(jq -r '.feature_counts.CDS' "$plant_summary")
    n_trna=$(jq -r '.feature_counts.tRNA' "$plant_summary")
    n_rrna=$(jq -r '.feature_counts.rRNA' "$plant_summary")

    # task 41: a configured annotator yielding zero features, or
    # exiting non-zero, must name itself rather than publish as 'ok'.
    if [[ "$status" == "annotator_failed" ]]; then
        echo "FAIL: INT-PLANT-01-pt annotation status='annotator_failed' — $(jq -r '.reason' "$plant_summary")"
        barrnap_log="$OUTDIR/INT-PLANT-01-pt/annotation/barrnap.log"
        [[ -s "$barrnap_log" ]] && cat "$barrnap_log"
        FAILED=1
    elif [[ "$status" != "ok" ]]; then
        echo "FAIL: INT-PLANT-01-pt annotation status='$status', expected 'ok'"
        FAILED=1
    else
        echo "OK:   INT-PLANT-01-pt annotation status='ok'"
    fi
    if [[ "$non_cds_source" != "barrnap" ]]; then
        echo "FAIL: INT-PLANT-01-pt non_cds_source='$non_cds_source', expected 'barrnap'"
        FAILED=1
    else
        echo "OK:   INT-PLANT-01-pt non_cds_source='barrnap'"
    fi
    if (( n_cds > 0 )); then
        echo "OK:   INT-PLANT-01-pt annotation has ${n_cds} CDS features"
    else
        echo "FAIL: INT-PLANT-01-pt annotation has 0 CDS features"
        FAILED=1
    fi

    min_trna=$(jq -r '.min_trna' "$plant_bounds")
    min_rrna=$(jq -r '.min_rrna' "$plant_bounds")
    for pair in "tRNA:$n_trna:$min_trna" "rRNA:$n_rrna:$min_rrna"; do
        IFS=: read -r label n min <<< "$pair"
        if (( n < min )); then
            echo "FAIL: INT-PLANT-01-pt ${label} count ${n} below floor ${min}"
            FAILED=1
        else
            echo "OK:   INT-PLANT-01-pt ${label} count ${n} (>= ${min})"
        fi
    done

    # rRNA genes: each required gene present, and the inverted-repeat
    # pair means these appear at least twice.
    while IFS= read -r gene; do
        if ! jq -e --arg g "$gene" '.non_cds_completeness.rrna_found | index($g)' \
                "$plant_summary" >/dev/null; then
            echo "FAIL: INT-PLANT-01-pt required rRNA '$gene' not reported found"
            FAILED=1
        else
            echo "OK:   INT-PLANT-01-pt required rRNA '$gene' reported found"
        fi
    done < <(jq -r '.required_rrna[]' "$plant_bounds")
    while IFS= read -r gene; do
        n_copies=$(awk -F'\t' -v g="Name=$gene" '
            $3=="rRNA" { n = split($9, a, ";")
                for (i = 1; i <= n; i++) if (a[i] == g) c++ }
            END { print c+0 }' "$plant_gff")
        if (( n_copies < 2 )); then
            echo "FAIL: INT-PLANT-01-pt $gene has ${n_copies} copies in the GFF, expected >= 2 (inverted repeat)"
            FAILED=1
        else
            echo "OK:   INT-PLANT-01-pt $gene has ${n_copies} copies (IR pair)"
        fi
    done < <(jq -r '.ir_pair_rrna[]' "$plant_bounds")

    # Single-copy genes appear exactly once: a second copy is a phantom
    # gene from a mislabelled panel entry (task 64).
    while IFS= read -r gene; do
        n_copies=$(awk -F'\t' -v g="$gene" '
            $3=="mRNA" && match($9, /Target=[^ ;]+/) {
                t = substr($9, RSTART + 7, RLENGTH - 7)
                sub(/^.*_/, "", t)
                if (t == g) c++ }
            END { print c+0 }' "$plant_gff")
        if (( n_copies != 1 )); then
            echo "FAIL: INT-PLANT-01-pt single-copy gene $gene has ${n_copies} features in the GFF, expected exactly 1"
            FAILED=1
        else
            echo "OK:   INT-PLANT-01-pt single-copy gene $gene has exactly 1 feature"
        fi
    done < <(jq -r '.single_copy_genes[]' "$plant_bounds")

    # Inverted-repeat protein-coding genes appear at least twice: one
    # copy means locus clustering has merged the two IR copies.
    while IFS= read -r gene; do
        n_copies=$(awk -F'\t' -v g="$gene" '
            $3=="mRNA" && match($9, /Target=[^ ;]+/) {
                t = substr($9, RSTART + 7, RLENGTH - 7)
                sub(/^.*_/, "", t)
                if (t == g) c++ }
            END { print c+0 }' "$plant_gff")
        if (( n_copies < 2 )); then
            echo "FAIL: INT-PLANT-01-pt IR gene $gene has ${n_copies} features in the GFF, expected >= 2"
            FAILED=1
        else
            echo "OK:   INT-PLANT-01-pt IR gene $gene has ${n_copies} features (IR pair)"
        fi
    done < <(jq -r '.ir_pair_genes[]' "$plant_bounds")

    n_gaps=$(jq -r '.non_cds_known_gaps | length' "$plant_summary")
    if (( n_gaps > 0 )); then
        echo "OK:   INT-PLANT-01-pt non_cds_known_gaps lists ${n_gaps} entries"
    else
        echo "FAIL: INT-PLANT-01-pt non_cds_known_gaps is empty"
        FAILED=1
    fi

    # Normalisation actually ran: no tRNA row still carries barrnap's
    # raw 'tRNA-' name.
    n_raw=$(awk -F'\t' '$3=="tRNA" && $9 ~ /(^|;)Name=tRNA-/' "$plant_gff" | wc -l)
    if (( n_raw > 0 )); then
        echo "FAIL: INT-PLANT-01-pt ${n_raw} tRNA rows still carry a raw 'tRNA-' Name"
        FAILED=1
    else
        echo "OK:   INT-PLANT-01-pt tRNA names are normalised"
    fi
fi

# plant_mt has no non-CDS annotator (shelved task 37): CDS-only. Only
# checked when the sample reached annotation.
plant_mt_summary="$OUTDIR/INT-PLANT-01-mt/annotation/annotation_summary.json"
if [[ -s "$plant_mt_summary" ]]; then
    mt_status=$(jq -r '.status' "$plant_mt_summary")
    if [[ "$mt_status" != "ok_cds_only" ]]; then
        echo "FAIL: INT-PLANT-01-mt annotation status='$mt_status', expected 'ok_cds_only'"
        FAILED=1
    else
        echo "OK:   INT-PLANT-01-mt annotation status='ok_cds_only'"
    fi
fi

# One gene, one locus (task 77): no two CDS features with the same
# Name= overlap on the same contig and strand. Holds for any genome.
for sample in "${SAMPLES[@]}"; do
    gff="$OUTDIR/$sample/annotation/${sample}.gff"
    [[ -s "$gff" ]] || continue
    dup=$(awk -F'\t' '
        function attr(s, k,   m) {
            if (match(s, "(^|;)" k "=[^;]*")) {
                m = substr(s, RSTART, RLENGTH)
                sub(/^;?[^=]*=/, "", m)
                return m
            }
            return ""
        }
        $3 == "mRNA" {
            key[attr($9, "ID")] = attr($9, "Name") "|" $1 "|" $7
        }
        $3 == "CDS" {
            p = attr($9, "Parent")
            if (!(p in key) || key[p] ~ /^\|/) next
            n++; k[n] = key[p]; par[n] = p; s[n] = $4; e[n] = $5
        }
        END {
            for (i = 1; i <= n; i++)
                for (j = i + 1; j <= n; j++)
                    if (k[i] == k[j] && par[i] != par[j] \
                        && s[i] <= e[j] && s[j] <= e[i]) {
                        print k[i] " " par[i] " " par[j]
                        exit
                    }
        }' "$gff")
    if [[ -n "$dup" ]]; then
        echo "FAIL: $sample has overlapping CDS features with one Name= ($dup)"
        FAILED=1
    else
        echo "OK:   $sample has no same-Name overlapping CDS features"
    fi
done

# ORGANELLE_MAP is real (task 44). Every assembling sample gets an
# inline SVG with at least one annotated, tooltip-carrying feature.
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    svg="$OUTDIR/$sample/annotation/${sample}.map.svg"
    if [[ ! -s "$svg" ]]; then
        echo "FAIL: $sample organelle map SVG missing or empty"
        FAILED=1
        continue
    fi
    if ! grep -q '<svg' "$svg" || ! grep -q 'data-gene=' "$svg"; then
        echo "FAIL: $sample organelle map SVG has no <svg> root or no data-gene features"
        FAILED=1
    else
        echo "OK:   $sample organelle map SVG has annotated features"
    fi
done

# plant_pt's canonical plastid substitution (task 20/24) means
# ORGANELLE_MAP is the sole stage that renders path2 as well as path1
# (spec §3.6 step 5, task 44).
plant_map="$OUTDIR/INT-PLANT-01-pt/annotation/INT-PLANT-01-pt.map.svg"
if [[ -s "$plant_map" ]] && grep -q 'path2' "$plant_map"; then
    echo "OK:   INT-PLANT-01-pt organelle map renders a path2 panel"
else
    echo "FAIL: INT-PLANT-01-pt organelle map missing a path2 panel"
    FAILED=1
fi

# Barcode-panel labels on the genome map (task 54 §5.4): every
# assembling sample's map carries at least one data-barcode-label
# element, and every gene it names is a member of that sample's own
# target panel in assets/loci.json — asserted on panel membership, not
# a fixed count, so this does not drift with the reference data
# (CONSTITUTION rule 19).
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    svg="$OUTDIR/$sample/annotation/${sample}.map.svg"
    metadata="$OUTDIR/$sample/metadata.json"
    [[ -s "$svg" && -s "$metadata" ]] || continue
    target=$(jq -r '.assembly_target' "$metadata")
    if ! python3 -c "
import json, re, sys
svg = open('$svg').read()
panel = json.load(open('assets/loci.json')).get('$target', [])
panel_upper = {(g.get('annotated_as', g['gene']) if isinstance(g, dict) else g).upper() for g in panel}
labels = re.findall(r'data-barcode-label=\"([^\"]+)\"', svg)
if not labels:
    print('FAIL: $sample map has no data-barcode-label elements')
    sys.exit(1)
bad = [g for g in labels if g.upper() not in panel_upper]
if bad:
    print('FAIL: $sample map labels genes outside its own panel:', bad)
    sys.exit(1)
print('OK:   $sample map labels', len(labels), 'barcode panel loci, all in panel')
"; then
        FAILED=1
    fi
done

# INT-PLANT-01-pt's two-panel map (path1 + path2) both carry labels.
if [[ -s "$plant_map" ]]; then
    n_labels=$(grep -o 'data-barcode-label=' "$plant_map" | wc -l)
    if [[ "$n_labels" -ge 2 ]]; then
        echo "OK:   INT-PLANT-01-pt map labels both panels ($n_labels labels total)"
    else
        echo "FAIL: INT-PLANT-01-pt map has too few barcode labels ($n_labels) for both panels"
        FAILED=1
    fi
    if grep -q 'data-barcode-label="psbA"' "$plant_map"; then
        echo "OK:   INT-PLANT-01-pt map labels the psbA gene"
    else
        echo "FAIL: INT-PLANT-01-pt map does not label the psbA gene"
        FAILED=1
    fi
fi

# Plastid segment ring (task 66): INT-PLANT-01-pt draws four
# data-segment groups per panel (path1 + path2); INT-ANIMAL-01 has no
# quadripartite structure and draws none. Multi-exon genes are one
# data-gene group each.
if [[ -s "$plant_map" ]]; then
    n_segments=$(grep -o 'data-segment=' "$plant_map" | wc -l)
    if [[ "$n_segments" -eq 8 ]]; then
        echo "OK:   INT-PLANT-01-pt map has four segment groups per panel"
    else
        echo "FAIL: INT-PLANT-01-pt map has $n_segments data-segment groups, expected 8"
        FAILED=1
    fi
fi
animal_map="$OUTDIR/INT-ANIMAL-01/annotation/INT-ANIMAL-01.map.svg"
if [[ -s "$animal_map" ]]; then
    if grep -q 'data-segment=' "$animal_map"; then
        echo "FAIL: INT-ANIMAL-01 map draws a plastid segment ring"
        FAILED=1
    else
        echo "OK:   INT-ANIMAL-01 map has no plastid segment ring"
    fi
fi

# --- Intake integrity (task 61) ---
# Every valid fixture reports intake `valid` with the expected record
# count (expected/<target>/intake.json); INT-CORRUPT-01, a truncated
# gzip, stops at intake as `invalid_input` and leaves its siblings alone.
for sample in "${SAMPLES[@]}"; do
    metadata="$OUTDIR/$sample/metadata.json"
    expected="tests/integration/expected/${SAMPLE_TARGET[$sample]}/intake.json"
    [[ -s "$metadata" ]] || continue
    got_status=$(jq -r '.intake.status' "$metadata")
    got_records=$(jq -r '.intake.total_records' "$metadata")
    want_records=$(jq -r '.total_records' "$expected")
    if [[ "$got_status" == "valid" && "$got_records" == "$want_records" ]]; then
        echo "OK:   $sample intake valid, $got_records reads"
    else
        echo "FAIL: $sample intake status='$got_status' records=$got_records," \
             "expected valid/$want_records"
        FAILED=1
    fi
done

# INT-CORRUPT-01 is generated locally by fetch_fixtures.sh; the Azure
# launcher drops it from its sheet, so only assert it when it ran.
n_expected_samples=${#SAMPLES[@]}
corrupt_dir="$OUTDIR/INT-CORRUPT-01"
corrupt_meta="$corrupt_dir/metadata.json"
corrupt_ran=false
if [[ -s "$run_manifest" ]] && jq -e \
        '.samples[] | select(.sample_id == "INT-CORRUPT-01")' \
        "$run_manifest" > /dev/null; then
    corrupt_ran=true
    n_expected_samples=$(( n_expected_samples + 1 ))
fi

# INT-DUPID-01 (first DUPID_RECORDS reads of animal_mt, written twice) is
# generated by fetch_fixtures.sh and likewise dropped by the Azure launcher.
# It must deduplicate and reach the coverage gate's verdict.
DUPID_RECORDS=10
dupid_meta="$OUTDIR/INT-DUPID-01/metadata.json"
dupid_ran=false
if [[ -s "$run_manifest" ]] && jq -e \
        '.samples[] | select(.sample_id == "INT-DUPID-01")' \
        "$run_manifest" > /dev/null; then
    dupid_ran=true
    n_expected_samples=$(( n_expected_samples + 1 ))
fi

if [[ "$dupid_ran" == true ]]; then
    if [[ ! -s "$dupid_meta" ]]; then
        echo "FAIL: INT-DUPID-01 metadata.json missing or empty"
        FAILED=1
    else
        got=$(jq -r '[.intake.duplicates.identical,
                      .intake.duplicates.conflicting,
                      .intake.deduplication.ran,
                      .intake.deduplication.records_in,
                      .intake.deduplication.records_out,
                      .sample_status,
                      .coverage.gate.status] | @tsv' "$dupid_meta")
        want=$(printf '%s\t0\ttrue\t%s\t%s\tfail\tfail' \
            "$DUPID_RECORDS" "$(( DUPID_RECORDS * 2 ))" "$DUPID_RECORDS")
        if [[ "$got" == "$want" ]]; then
            echo "OK:   INT-DUPID-01 deduplicated $(( DUPID_RECORDS * 2 ))" \
                 "-> $DUPID_RECORDS reads and reached the gate verdict (fail)"
        else
            echo "FAIL: INT-DUPID-01 identical/conflicting/ran/in/out/status/gate"
            echo "      got:  $got"
            echo "      want: $want"
            FAILED=1
        fi
    fi
fi

if [[ "$corrupt_ran" == true ]]; then
    if [[ ! -s "$corrupt_meta" ]]; then
        echo "FAIL: INT-CORRUPT-01 metadata.json missing or empty"
        FAILED=1
    else
        corrupt_status=$(jq -r '.sample_status' "$corrupt_meta")
        corrupt_reason=$(jq -r '.sample_status_reason' "$corrupt_meta")
        if [[ "$corrupt_status" == "invalid_input" ]]; then
            echo "OK:   INT-CORRUPT-01 sample_status=invalid_input"
        else
            echo "FAIL: INT-CORRUPT-01 sample_status='$corrupt_status', expected invalid_input"
            FAILED=1
        fi
        if [[ "$corrupt_reason" == *"INT-CORRUPT-01.fastq.gz"* ]]; then
            echo "OK:   INT-CORRUPT-01 reason names the file"
        else
            echo "FAIL: INT-CORRUPT-01 reason does not name the file: $corrupt_reason"
            FAILED=1
        fi
        for f in organelle_assembly.fasta organelle_annotation.gff barcodes.fasta; do
            if [[ -e "$corrupt_dir/$f" ]]; then
                echo "FAIL: INT-CORRUPT-01 unexpectedly has $f"
                FAILED=1
            fi
        done
    fi
fi

if [[ -s "$run_manifest" ]]; then
    want_invalid=0
    [[ "$corrupt_ran" == false ]] || want_invalid=1
    n_invalid=$(jq -r '.status_breakdown.invalid_input' "$run_manifest")
    n_samples=$(jq -r '.sample_count' "$run_manifest")
    n_error=$(jq -r '.status_breakdown.error' "$run_manifest")
    if [[ "$n_invalid" == "$want_invalid" && "$n_error" == 0 \
            && "$n_samples" == "$n_expected_samples" ]]; then
        echo "OK:   run_manifest.json counts $n_invalid invalid_input, 0 error, $n_samples samples"
    else
        echo "FAIL: run_manifest.json invalid_input=$n_invalid (want $want_invalid)" \
             "error=$n_error samples=$n_samples (want $n_expected_samples)"
        FAILED=1
    fi
fi

# Every script log of a completed sample is published, has content and
# reports no error.
SCRIPT_LOGS=(PARSE_SAMPLESHEET RECRUIT COVERAGE_GATE BIN_TARGET ROTATE_TARGET
    TARGET_DEPTH EXTRACT_BARCODES ANNOTATE TRANSLATE_ANNOTATION_CDS
    JOIN_ANNOTATION_SCORES
    ALLOCATE_GRAPH_SENTINELS ANNOTATE_GRAPH_SVG ORGANELLE_MAP COLLATE)
script_logs=("$OUTDIR/logs/VALIDATE_SAMPLESHEET.log" "$OUTDIR/logs/RUN_REPORT.log")
for sample in "${ASSEMBLING_SAMPLES[@]}"; do
    for process in "${SCRIPT_LOGS[@]}"; do
        script_logs+=("$OUTDIR/$sample/logs/$process.log")
    done
    if [[ "${SAMPLE_TARGET[$sample]}" == animal_mt ]]; then
        script_logs+=("$OUTDIR/$sample/logs/SELECT_GENETIC_CODE.log")
    fi
done
bad_logs=0
for script_log in "${script_logs[@]}"; do
    if [[ ! -s "$script_log" ]]; then
        echo "FAIL: script log missing or empty: $script_log"
        bad_logs=1
    elif grep -q ' ERROR ' "$script_log"; then
        echo "FAIL: script log has an ERROR line: $script_log"
        bad_logs=1
    fi
done
if [[ "$bad_logs" -eq 0 ]]; then
    echo "OK:   ${#script_logs[@]} script logs present, none with an ERROR"
else
    FAILED=1
fi

if [[ -e "$OUTDIR/errors" ]]; then
    echo "FAIL: $OUTDIR/errors exists but no task should have failed"
    FAILED=1
else
    echo "OK:   no errors/ directory (no task failed)"
fi

if [[ "$FAILED" -eq 0 ]]; then
    echo "All assertions passed."
fi
exit "$FAILED"
