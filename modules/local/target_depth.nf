// Stage 9b — C14 (bin/target_depth.py): maps the reads METAFLYE assembled
// back onto the final target contigs and records depth per position. Runs
// on ROTATE_TARGET's output so positions match the published FASTA and GFF.
// Diagnostic only: nothing but COLLATE reads it. See spec §2 stage 9b,
// §2.2 C14.

process TARGET_DEPTH {
    tag          "${meta.sample_id}"
    label        'process_low'
    publishDir   "${params.outdir}/${meta.sample_id}",
                 mode: 'copy', pattern: 'logs/*.log'
    publishDir   "${params.outdir}/${meta.sample_id}/target_depth",
                 mode: 'copy', enabled: params.publish_intermediates,
                 saveAs: { fn -> fn.startsWith('logs/') ? null : fn }

    input:
    tuple val(meta), path(target_fasta), path(bin_metadata), path(reads),
          path(coverage_json)

    output:
    tuple val(meta), path("depth.json"), emit: depth
    path "logs/TARGET_DEPTH.log", emit: log

    script:
    def cfg = params.depth_track
    """
    target_depth.py \\
        --log-file logs/TARGET_DEPTH.log \\
        --sample-id ${meta.sample_id} \\
        --reads ${reads} \\
        --target-fasta ${target_fasta} \\
        --bin-metadata ${bin_metadata} \\
        --coverage-json ${coverage_json} \\
        --min-aligned-bp ${cfg.min_aligned_bp} \\
        --min-read-fraction ${cfg.min_read_fraction} \\
        --min-identity ${cfg.min_identity} \\
        --circular-overhang-bp ${cfg.circular_overhang_bp} \\
        --low-depth ${cfg.low_depth} \\
        --windows ${cfg.windows} \\
        --threads ${task.cpus} \\
        --out-json depth.json
    """

    stub:
    // ext.stub_failure: a shell command injected by the failure tests.
    """
    ${task.ext.stub_failure ?: ''}
    mkdir -p logs
    touch logs/TARGET_DEPTH.log
    echo '{"\$schema": "wf5/target-depth/v1", "status": "no_target", "contigs": []}' > depth.json
    """
}
