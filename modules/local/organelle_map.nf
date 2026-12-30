// Stage 14 — annotated organelle map (diagnostic visualisation).
// In-house Jinja+SVG renderer — see plan.md §8 item 4 and task
// 44_organelle_map.md §1 for the tool-choice decision.
// Input: GFF3 + annotation_summary.json from ANNOTATION_SCORING (task 40),
// plus bin_metadata.json (C3/C4) for genome length and, on the plant_pt
// canonical branch, the LSC/IR/SSC segment lengths needed to remap
// features onto the plastid's second isoform (spec §3.6 step 5). Also
// reads the locus panel (params.locus_panel) to label barcode-panel loci by name, the
// same match EXTRACT_BARCODES uses (task 54 §5.4).
// Output: inline-ready SVG.

process ORGANELLE_MAP {
    tag          "${meta.sample_id}"
    label        'process_low'
    publishDir   "${params.outdir}/${meta.sample_id}",
                 mode: 'copy', pattern: 'logs/*.log'
    publishDir   "${params.outdir}/${meta.sample_id}/annotation",
                 mode: 'copy', enabled: params.publish_intermediates,
                 saveAs: { fn -> fn.startsWith('logs/') ? null : fn }

    input:
    tuple val(meta), path(gff), path(annotation_summary), path(bin_metadata)
    path locus_panel

    output:
    tuple val(meta), path("${meta.sample_id}.map.svg"), emit: map
    path "logs/ORGANELLE_MAP.log", emit: log

    script:
    """
    organelle_map.py \\
        --log-file logs/ORGANELLE_MAP.log \\
        --gff ${gff} \\
        --annotation-summary ${annotation_summary} \\
        --bin-metadata ${bin_metadata} \\
        --locus-panel ${locus_panel} \\
        --assembly-target ${meta.assembly_target} \\
        --sample-id ${meta.sample_id} \\
        --out ${meta.sample_id}.map.svg
    """

    stub:
    // ext.stub_failure: a shell command injected by the failure tests.
    """
    ${task.ext.stub_failure ?: ''}
    mkdir -p logs
    touch logs/ORGANELLE_MAP.log
    touch ${meta.sample_id}.map.svg
    """
}
