// Stage 13 — barcode locus extraction + ORF validation (C5).
// Subsets MINIPROT_CDS's cds.gff to the loci named in assets/loci.json
// (params.locus_panel) and validates each: length, protein-identity
// floor, ORF/internal-stop check under the target-appropriate NCBI
// genetic code (clade trial on animal_mt). Never re-aligns; a locus
// that fails only on a short, isolated internal stop may ship a
// verbatim, contiguous sub-span of its own coordinates as a labelled
// `partial` (task 51) rather than being dropped outright — see spec
// §2 stage 13, §2.2 C5. Loci declared with primers (the trnH-psbA
// spacer) are extracted by in-silico PCR; bin_metadata.json says which
// contigs are circular.

process EXTRACT_BARCODES {
    tag          "${meta.sample_id}"
    label        'process_low'
    publishDir   "${params.outdir}/${meta.sample_id}",
                 mode: 'copy', pattern: 'logs/*.log'
    publishDir   "${params.outdir}/${meta.sample_id}/barcodes",
                 mode: 'copy', enabled: params.publish_intermediates,
                 saveAs: { fn -> fn.startsWith('logs/') ? null : fn }

    input:
    tuple val(meta), path(target_fasta), path(cds_gff), path(genetic_code_json),
          path(bin_metadata)
    path locus_panel
    path gene_sets

    output:
    tuple val(meta),
          path("barcodes.fasta"),
          path("${meta.sample_id}.coords.gff"),
          path("${meta.sample_id}.validation.tsv"), emit: barcodes
    path "logs/EXTRACT_BARCODES.log", emit: log

    script:
    def codes = params.genetic_code_tables[meta.assembly_target].join(',')
    def min_identity = params.barcode_min_identity[meta.assembly_target]
    def single_copy = params.annotate[meta.assembly_target].single_copy ? '--single-copy' : ''
    """
    validate_barcodes.py \\
        --log-file logs/EXTRACT_BARCODES.log \\
        --sample-id ${meta.sample_id} \\
        --cds-gff ${cds_gff} \\
        --target-fasta ${target_fasta} \\
        --assembly-target ${meta.assembly_target} \\
        --locus-panel ${locus_panel} \\
        --gene-sets ${gene_sets} \\
        --bin-metadata ${bin_metadata} \\
        --genetic-codes ${codes} \\
        --min-identity ${min_identity} \\
        --partial-min-nt ${params.barcode_partial_min_nt} \\
        ${single_copy} \\
        --out-fasta barcodes.fasta \\
        --out-coords ${meta.sample_id}.coords.gff \\
        --out-tsv ${meta.sample_id}.validation.tsv
    """

    stub:
    """
    mkdir -p logs
    touch logs/EXTRACT_BARCODES.log
    touch barcodes.fasta ${meta.sample_id}.coords.gff ${meta.sample_id}.validation.tsv
    """
}
