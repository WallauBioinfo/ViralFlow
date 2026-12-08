process getUnmappedReads {
    tag "${meta.id}"
    publishDir { "${params.outDir}/${meta.id}_results/" }, mode: "copy"
    label "singlethread"
    input:
        tuple val(meta), path(bam), val(is_paired_end)

    output:
        tuple val(meta), path("*.unmapped.*.fq.gz")

    script:
    """
    # Nextflow's shell has no pipefail, so a failing samtools sort went unnoticed.
    set -euo pipefail

    samtools view -b -f 4 ${bam} > unmapped.bam
    if [[ ${is_paired_end}  == true ]]; then
      samtools sort -n unmapped.bam | \
      samtools fastq -f 4 -1 ${meta.id}.unmapped.R1.fq.gz -2 ${meta.id}.unmapped.R2.fq.gz
    else
      samtools sort -n unmapped.bam | \
      samtools fastq -f 4 -0 ${meta.id}.unmapped.SE.fq.gz
    fi
    """
}

/*
// --- DOCUMENTATION ----
The mirror of getMappedReads, keeping the reads that did not align. See
getMappedReads.nf for "-0" vs "-s", the .gz output and the paired-branch
limitation.
*/
