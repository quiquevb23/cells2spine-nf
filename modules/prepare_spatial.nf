// modules/prepare_spatial.nf
//
// One task per sample (samplesheet input): Space Ranger outs/ or an h5ad, plus an
// optional delineation CSV (barcode, area) -> <sample>/outs/matrices/<sample>.h5ad
// with raw counts, coordinates and obs['manual_delineation']. Downstream steps stage
// all sample dirs together as ./spatial_input/<sample>.
process PREPARE_SPATIAL {
    tag "${sample}"
    label 'process_low'
    container params.container_cell2loc
    publishDir "${params.outdir}/prepared_spatial", mode: 'copy'

    input:
    tuple val(sample), path(spaceranger, stageAs: 'spaceranger_outs'), path(h5ad, stageAs: 'input.h5ad'), path(delineation, stageAs: 'delineation.csv')
    val obs_key                 // h5ad input: obs column with the areas ('' = none)

    output:
    path "${sample}", emit: sample_dir

    script:
    def src   = spaceranger ? "--spaceranger_dir ${spaceranger}" : "--h5ad ${h5ad}"
    def delin = delineation ? "--delineation ${delineation}" : (obs_key ? "--obs_key ${obs_key}" : "")
    def qc = [
        params.qc_min_counts   != null ? "--min_counts ${params.qc_min_counts}"     : "",
        params.qc_max_counts   != null ? "--max_counts ${params.qc_max_counts}"     : "",
        params.qc_min_genes    != null ? "--min_genes ${params.qc_min_genes}"       : "",
        params.qc_max_pct_mito != null ? "--max_pct_mito ${params.qc_max_pct_mito}" : "",
        params.qc_mad          != null ? "--mad ${params.qc_mad}"                   : ""
    ].findAll { it }.join(' ')
    """
    python3 /usr/local/bin/prepare_spatial.py \
        --sample ${sample} \
        ${src} \
        ${delin} \
        ${qc} \
        --out_dir .
    """

    stub:
    """
    mkdir -p ${sample}/outs/matrices
    touch ${sample}/outs/matrices/${sample}.h5ad
    """
}
