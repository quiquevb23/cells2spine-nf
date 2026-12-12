// One task per pairwise contrast, condition_order = [test, ref].
process DEG_AREA_PIPELINE {
    tag "${cid}"
    label 'process_medium'
    container params.container_rpy2
    publishDir "${params.outdir}/contrasts/${cid}", mode: 'copy'

    input:
    tuple val(cid), val(samples), val(conditions_map), val(condition_order)
    path spatial_dirs, stageAs: 'spatial_input/*'   // <sample>/outs/matrices/<glob>, one dir per sample
    val  h5ad_glob
    val  ref_level
    path delineation_dir      // "delineation" directory, or [] when not configured
    val  regions              // params.areas list, or [] for whole-sample

    output:
    tuple val(cid), path("DEA_areas_good"), emit: deg_dir

    script:
    def delin_arg   = delineation_dir ? "--delineation_dir ${delineation_dir}" : "--delineation_dir NO_DELINEATION"
    def regions_arg = regions         ? "--regions ${regions.join(',')}"        : "--regions ALL_SPOTS"
    // no replicates in a condition: fixed BCV (params.deg_bcv) or, with deg_bcv = null, skip that area
    def bcv_arg     = params.deg_bcv != null ? "--bcv ${params.deg_bcv}" : "--no_fixed_bcv"
    """
    python3 /usr/local/bin/DEG_areas_pipeline.py \\
        --ref_level         ${ref_level} \\
        --output_base_dir   . \\
        --spatial_input     spatial_input \\
        --spatial_h5ad_glob "${h5ad_glob}" \\
        --samples           ${samples.join(' ')} \\
        --conditions_map    ${conditions_map.join(' ')} \\
        --condition_order   ${condition_order.join(' ')} \\
        ${delin_arg} \\
        ${bcv_arg} \\
        ${regions_arg}

    python3 /usr/local/bin/VolcanoPlot_DEG_pipeline.py \\
        --output_base_dir . \\
        --samples         ${samples.join(' ')}
    """

    stub:
    """
    mkdir -p DEA_areas_good/stub
    touch DEA_areas_good/stub/placeholder
    """
}
