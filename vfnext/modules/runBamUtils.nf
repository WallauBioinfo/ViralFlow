
process runBamUtils {
    label "NP_basecontainer"
    publishDir { "${params.outDir}/${meta.id}_results/" }, mode: 'copy', overwrite: true
    tag "${meta.id}"

    input:
        tuple val(meta), path(bam), path(bai)
        val(trim_len)

    output:
        tuple val(meta),
              path("${meta.id}.trim.sorted.bam"),
              path("${meta.id}.trim.sorted.bam.bai"), emit: bams

    script:
    """
    set -euo pipefail

    # --clip soft-clips the trimmed bases. The default masks them to N in place,
    # which inflated the masking depth and crashed Clair3's pileup. Reads are
    # single-end, so no samtools fixmate pass is needed.
    bam trimBam ${bam} ${meta.id}.trim.bam -L ${trim_len} -R ${trim_len} --clip

    # Soft clipping shifts start positions, so the output must be re-sorted.
    samtools sort ${meta.id}.trim.bam -o ${meta.id}.trim.sorted.bam
    samtools index ${meta.id}.trim.sorted.bam
    """
}
