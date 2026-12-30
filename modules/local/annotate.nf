// Stage 13a — CDS + non-CDS annotation merge (C8).
// CDS features come from cds.gff (MINIPROT_CDS), always. Non-CDS
// (tRNA/rRNA) features come from a target-appropriate specialist
// annotator where one exists — MITOS2 for animal_mt (run here) and
// barrnap for plant_pt (run upstream by BARRNAP, its GFF and exit code
// arrive as staged files). See spec §2 stage 13a, §2.2 C8.
//
// genetic_code_json (MINIPROT_CDS's own output) is passed straight
// through to annotate_summary.py rather than parsed here — the table
// MINIPROT_CDS actually selected/used for this sample (task 38 §4)
// replaces a config-constant proxy that could not see C9's per-run
// clade-trial choice and so always agreed with itself.

process ANNOTATE {
    tag          "${meta.sample_id}"
    label        'process_medium'
    publishDir   "${params.outdir}/${meta.sample_id}",
                 mode: 'copy', pattern: 'logs/*.log'
    publishDir   "${params.outdir}/${meta.sample_id}/annotation",
                 mode: 'copy', enabled: params.publish_intermediates,
                 saveAs: { fn -> fn.startsWith('logs/') ? null : fn }

    input:
    tuple val(meta), path(target_fasta), path(cds_gff), path(genetic_code_json),
          path(non_cds_gff, stageAs: 'non_cds.gff'),
          path(non_cds_exit, stageAs: 'non_cds_exit.txt')
    path annotate_refs
    path gene_sets

    output:
    tuple val(meta),
          path("${meta.sample_id}.gff"),
          path("annotation_summary.json"), emit: annotation
    path "mitos.log", optional: true, emit: mitos_log
    path "logs/ANNOTATE.log", emit: log

    script:
    def cfg = params.annotate[meta.assembly_target]
    def single_copy = cfg.single_copy ? '--single-copy' : ''
    """
    if [[ "${cfg.non_cds_tool}" == "mitos2" && -s ${cds_gff} ]]; then
        mkdir -p mitos_out
        # Principle 8: a non-zero annotator exit is a status, not a
        # pipeline abort. It still has to leave a trace — a silent
        # MITOS2 failure is indistinguishable from a genome with no
        # tRNAs, so the exit code and output go to a published log.
        set +e
        runmitos --input ${target_fasta} --outdir mitos_out \\
            --code ${cfg.genetic_code} \\
            --refdir ${annotate_refs} --refseqver mitos/${cfg.refseqver} \\
            > mitos.log 2>&1
        MITOS_EXIT=\$?
        set -e
        {
            echo "--- runmitos exit code: \${MITOS_EXIT}"
            echo "--- result.gff files under mitos_out/:"
            find mitos_out -name result.gff -printf '%p (%s bytes)\\n' || true
        } >> mitos.log
        NONCDS="--mitos-dir mitos_out --genetic-code-annotate ${cfg.genetic_code} --reference-data ${cfg.refseqver} --annotator-exit \${MITOS_EXIT}"
    elif [[ "${cfg.non_cds_tool}" == "barrnap" ]]; then
        NONCDS="--barrnap-gff ${non_cds_gff} --annotator-exit \$(cat ${non_cds_exit})"
    else
        NONCDS=""
    fi

    annotate_summary.py \\
        --log-file logs/ANNOTATE.log \\
        --cds-gff ${cds_gff} \\
        --sample-id ${meta.sample_id} \\
        --assembly-target ${meta.assembly_target} \\
        --gene-sets ${gene_sets} \\
        --genetic-code-json ${genetic_code_json} \\
        --out-gff ${meta.sample_id}.gff \\
        --out-summary annotation_summary.json \\
        ${single_copy} \$NONCDS
    """

    stub:
    """
    mkdir -p logs
    touch logs/ANNOTATE.log
    touch ${meta.sample_id}.gff annotation_summary.json
    """
}
