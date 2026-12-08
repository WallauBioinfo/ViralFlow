
process runPorechop {
    label "NP_basecontainer"
    publishDir { "${params.outDir}/${meta.id}_results/" }, mode: 'copy', overwrite: true, pattern: "*.fastq.gz"
    tag "${meta.id}"

    input:
        tuple val(meta), path(fastq)

    output:
        tuple val(meta), path("${meta.id}.chopped.fastq.gz")

    script:
    // bgzip a plain output file rather than piping stdout: -abi prints progress
    // to stdout ahead of the reads. minimap2 reads the BGZF output directly.
    """
    set -euo pipefail

    porechop_abi -abi -i ${fastq} -t ${task.cpus} -o ${meta.id}.chopped.fastq
    bgzip -@ ${task.cpus} ${meta.id}.chopped.fastq
    """
}
