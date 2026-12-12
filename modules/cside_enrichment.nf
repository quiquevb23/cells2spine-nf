// modules/cside_enrichment.nf
//
// GSEA / ORA on the CSIDE cell-type DE tables of one contrast (CSIDE/<area>/DEA_<area>_<celltype>_*.csv).
// Same scripts as the other enrichment steps: GSEA.R / ORA.R read the CSIDE tables directly
// (they rename Z -> logFC and padj -> adj.P.Val). The result is the CSIDE side of
// COMPARE_CELL2LOC_RCTD's enrichment comparison (compare_FE.py).
process CSIDE_ENRICHMENT {
    tag "${cid} GSEA/ORA - CSIDE"
    label 'process_medium'
    container params.container_enrichment
    publishDir "${params.outdir}/contrasts/${cid}/CSIDE", mode: 'copy'

    input:
    tuple val(cid), path(deg_dir)       // "CSIDE" dir of this contrast

    output:
    tuple val(cid), path("FunctionalEnrichment"), emit: results

    script:
    """
    mkdir -p FunctionalEnrichment/GSEA FunctionalEnrichment/ORA
    Rscript /usr/local/bin/GSEA.R --deg_dir ${deg_dir} --output_dir FunctionalEnrichment/GSEA --organism ${params.organism}
    Rscript /usr/local/bin/ORA.R  --deg_dir ${deg_dir} --output_dir FunctionalEnrichment/ORA --organism ${params.organism}
    """

    stub:
    """
    mkdir -p FunctionalEnrichment/GSEA FunctionalEnrichment/ORA
    touch FunctionalEnrichment/GSEA/placeholder FunctionalEnrichment/ORA/placeholder
    """
}
