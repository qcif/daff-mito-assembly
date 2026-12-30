// C1 preflight — runs once per invocation before per-sample fan-out.
// Validates the CSV holistically and emits a normalised JSON array.
// Also checks the barcode locus panel, which every sample shares.
// A non-zero exit from either check aborts the whole run cleanly.

process VALIDATE_SAMPLESHEET {
    label 'process_low'

    input:
    path samplesheet
    val data_dir_set
    path locus_panel

    output:
    path 'samples.normalised.json', emit: json

    script:
    """
    locus_panel.py ${locus_panel}
    parse_samplesheet.py \\
        --samplesheet ${samplesheet} \\
        ${data_dir_set ? '--data-dir-set' : ''} \\
        --out         samples.normalised.json
    """

    stub:
    """
    echo '[{"sample_id":"STUB-01","assembly_target":"animal_mt","reads":[],"sample_info":"","sample_type":"","sample_receipt_date":"","storage_location":""},{"sample_id":"STUB-02","assembly_target":"plant_pt","reads":[],"sample_info":"","sample_type":"","sample_receipt_date":"","storage_location":""}]' \
        > samples.normalised.json
    """
}
