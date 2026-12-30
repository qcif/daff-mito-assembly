// Stage 6 — coverage estimation + subsample/soft-fail gate.
// C2 custom logic — see plan.md §2.2 and §2.1.
// Recruited reads are mapped to the declared panel (and any sibling
// organelle panel) so the estimate can count only target bases (spec
// §2.1.2, §2.1.5) — hence the organelle_refs input.
// Always exits 0; gate decision is written to sample_status.json (data, not error).
// Per-sample errorStrategy 'ignore' now defaults from conf/base.config (task 49).

process COVERAGE_GATE {
    tag            "${meta.sample_id}"
    label          'process_low'
    publishDir     "${params.outdir}/${meta.sample_id}",
                   mode: 'copy', pattern: 'logs/*.log'
    // sample_status.json always published — needed by integration assertions
    // and later re-bundled by COLLATE.
    publishDir     "${params.outdir}/${meta.sample_id}/coverage_gate",
                   mode: 'copy', pattern: 'sample_status.json'
    publishDir     "${params.outdir}/${meta.sample_id}/coverage_gate",
                   mode: 'copy', enabled: params.publish_intermediates,
                   pattern: '{*.fastq.gz,coverage.json}'

    input:
    tuple val(meta), path(reads)
    path organelle_refs

    output:
    tuple val(meta), path("${meta.sample_id}.gated.fastq.gz"),
          path("sample_status.json"), path("coverage.json"), emit: gated
    path "logs/COVERAGE_GATE.log", emit: log

    script:
    def limits = params.coverage_limits[meta.assembly_target]
    """
    coverage_gate.py \\
        --log-file logs/COVERAGE_GATE.log \\
        --reads ${reads} \\
        --sample-id ${meta.sample_id} \\
        --assembly-target ${meta.assembly_target} \\
        --ref-dir ${organelle_refs} \\
        --basis ${limits.basis} \\
        --nominal-size ${limits.nominal_size} \\
        --hard-min-cov ${limits.hard_min_cov} \\
        --warn-cov ${limits.warn_cov} \\
        --max-cov ${limits.max_cov} \\
        --seed ${params.seqtk_seed} \\
        --threads ${task.cpus} \\
        --out-fastq ${meta.sample_id}.gated.fastq.gz
    """

    stub:
    // Status vocabulary is {fail, low_coverage, ok} (spec §2.1.3, task
    // 35) — stub runs default to the assembling path ("ok"); a stub
    // config may set `ext.stub_status` to any status in the vocabulary
    // to exercise the other branch. Do not invent a fourth status here.
    def stubStatus = task.ext.stub_status ?: 'ok'
    """
    mkdir -p logs
    touch logs/COVERAGE_GATE.log
    touch ${meta.sample_id}.gated.fastq.gz
    echo '{"status": "${stubStatus}", "estimated_cov": 150.0}' > sample_status.json
    echo '{"pre_subsample_cov": 150.0, "post_subsample_cov": 150.0}' > coverage.json
    """
}
