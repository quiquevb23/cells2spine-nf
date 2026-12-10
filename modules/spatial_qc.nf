// modules/spatial_qc.nf
//
// Spot-level QC report + plots for all prepared spatial samples (one light task).
// Report only: nothing is filtered here and nothing downstream reads its output, so it
// cannot change results or invalidate cached tasks. Optional filtering is set with
// qc_min_counts / qc_max_counts / qc_min_genes / qc_max_pct_mito / qc_mad (PREPARE_SPATIAL).
process SPATIAL_QC {
    label 'process_low'
    container params.container_cell2loc
    publishDir "${params.outdir}", mode: 'copy'   // the output dir is already named spatial_qc

    input:
    path spatial_dirs, stageAs: 'spatial_input/*'
    path design                // sample,condition,time,group (orders and colours the summary plots)

    output:
    path "spatial_qc", emit: report

    script:
    """
    python3 /usr/local/bin/spatial_qc.py \
        --spatial_dirs spatial_input/* \
        --out_dir spatial_qc \
        --design ${design} \
        --low_umi ${params.qc_low_umi}
    """

    stub:
    """
    mkdir -p spatial_qc/plots
    touch spatial_qc/qc_per_sample.csv
    """
}
