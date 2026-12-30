// C1 preflight — runs once per invocation before per-sample fan-out.
// Validates the CSV holistically and emits a normalised JSON array.
// A non-zero exit from parse_samplesheet.py aborts the whole run cleanly.

process VALIDATE_SAMPLESHEET {
    label      'process_low'
    publishDir "${params.outdir}", mode: 'copy', pattern: 'logs/*.log'

    input:
    path samplesheet
    val data_dir_set

    output:
    path 'samples.normalised.json', emit: json
    path "logs/VALIDATE_SAMPLESHEET.log", emit: log

    script:
    """
    parse_samplesheet.py \\
        --log-file logs/VALIDATE_SAMPLESHEET.log \\
        --samplesheet ${samplesheet} \\
        ${data_dir_set ? '--data-dir-set' : ''} \\
        --out         samples.normalised.json
    """

    stub:
    // ext.stub_failure: a shell command injected by the failure tests.
    """
    ${task.ext.stub_failure ?: ''}
    mkdir -p logs
    touch logs/VALIDATE_SAMPLESHEET.log
    echo '[{"sample_id":"STUB-01","assembly_target":"animal_mt","reads":[],"sample_info":"","sample_type":"","sample_receipt_date":"","storage_location":""},{"sample_id":"STUB-02","assembly_target":"plant_pt","reads":[],"sample_info":"","sample_type":"","sample_receipt_date":"","storage_location":""}]' \
        > samples.normalised.json
    """
}
