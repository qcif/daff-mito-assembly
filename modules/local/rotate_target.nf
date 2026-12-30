// Stage 9a — C13 (bin/rotate_target.py): rotates each circular animal_mt
// target contig to start at its anchor gene (COX1, then fallbacks) on the
// forward strand, so every run lands in the same coordinate frame.
// A circular contig that holds the genome twice in a row is cut back to
// one copy when the target has tandem_collapse params.
// With [lsc, ssc] anchors (plant_pt) it instead turns C4's plastome to the
// conventional LSC and SSC orientations and rewrites both isoforms.
// Targets with no configured anchors pass through unchanged. Runs in the
// wf5/scripts image because the miniprot biocontainer has no Python
// (rules 11, 12). See spec §2 stage 9a, §2.2 C13, §3.6, §3.8.

process ROTATE_TARGET {
    tag          "${meta.sample_id}"
    label        'process_low'
    publishDir   "${params.outdir}/${meta.sample_id}",
                 mode: 'copy', pattern: 'logs/*.log'
    publishDir   "${params.outdir}/${meta.sample_id}/rotate",
                 mode: 'copy', enabled: params.publish_intermediates,
                 saveAs: { fn -> fn.startsWith('logs/') ? null : fn }

    input:
    tuple val(meta), path(target_fasta), path(secondaries),
          path(bin_metadata), path(anchor_gffs),
          path(isoforms, stageAs: 'c4_isoforms/*'), val(anchors), val(tandem)

    output:
    tuple val(meta), path("rotated/target.fasta"), path(secondaries), emit: binned
    tuple val(meta), path("rotation.json"), emit: rotation
    tuple val(meta), path("plastid_isoforms/"), emit: isoforms
    path "logs/ROTATE_TARGET.log", emit: log

    script:
    def gffArgs = anchor_gffs.collect { f ->
        "--gff ${f.name.replaceAll(/^anchors\.(\d+)\.gff$/, '$1')}:${f}"
    }.join(' ')
    def strandList = { list -> list.collect { a -> "${a.gene}:${a.strand}" }.join(',') }
    def anchorArgs = anchors instanceof Map
        ? "--lsc-anchors '${strandList(anchors.lsc)}' --ssc-anchors '${strandList(anchors.ssc)}'"
        : "--anchors '${anchors.join(',')}'"
    def isoformArg = isoforms ? "--isoforms-in ${isoforms}" : ''
    def tandemArgs = tandem ? (
        "--tandem-kmer ${tandem.kmer} "
        + "--tandem-min-support ${tandem.min_support} "
        + "--tandem-tolerance-bp ${tandem.tolerance_bp} "
        + "--tandem-min-period-bp ${tandem.min_period_bp}") : ''
    """
    mkdir -p rotated plastid_isoforms
    touch plastid_isoforms/.keep
    rotate_target.py \\
        --log-file logs/ROTATE_TARGET.log \\
        --sample-id ${meta.sample_id} \\
        --target-fasta ${target_fasta} \\
        --bin-metadata ${bin_metadata} \\
        ${anchorArgs} \\
        ${isoformArg} \\
        --out-isoforms plastid_isoforms \\
        ${gffArgs} \\
        ${tandemArgs} \\
        --out-fasta rotated/target.fasta \\
        --out-json rotation.json
    """

    stub:
    """
    mkdir -p logs
    touch logs/ROTATE_TARGET.log
    mkdir -p rotated plastid_isoforms
    touch rotated/target.fasta rotation.json plastid_isoforms/.keep
    """
}
