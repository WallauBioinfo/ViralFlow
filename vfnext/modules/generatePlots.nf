process coveragePlot {
    tag "${meta.id}"
    publishDir { "${params.outDir}/${meta.id}_results/" }, mode: "copy", pattern: "*_coveragePlot.*"

    input:

      tuple val(meta), path(bam), path(bai)
      // the mode's consensus depth, used as bamdash -c (see GENPLOTS)
      val(depth)

    output:
        // not "*coveragePlot*", which also matches coveragePlot_result.txt
        path("${meta.id}_coveragePlot.{html,png,svg}"), optional: true, emit: plots
        path("coveragePlot_result.txt"), optional: true, emit: result
    script:

    // A missing HTML fails the task; a missing PNG or SVG is only reported in
    // coveragePlot_result.txt (see the coverage_plot.py docstring).
    """
    coverage_plot.py \\
        --bam ${bam} \\
        --sample ${meta.id} \\
        --threshold ${depth} \\
        --result-file coveragePlot_result.txt
    """
}

process snpPlot {
    tag "${meta.id}"
    publishDir { "${params.outDir}/${meta.id}_results/" }, mode: "copy"

    input:

      tuple val(meta), path("${meta.id}.depth${params.depth}.fa.algn")


    output:
        path("*snpPlot*")

    script:

    plot_name = "${meta.id}_snpPlot"


    """

    snipit ${meta.id}.depth${params.depth}.fa.algn -o ${plot_name} --solid-background
    snipit ${meta.id}.depth${params.depth}.fa.algn -o ${plot_name} -f svg --solid-background

    """
}
