process getMappedReads{
  tag "${meta.id}"
  publishDir { "${params.outDir}/${meta.id}_results/" }, mode: "copy"
  label "singlethread"
  input:
    tuple val(meta), path(bam), val(is_paired_end)

  output:
    tuple val(meta), path("*.mapped.*.fq.gz")
  script:
    """
    # Nextflow's shell has no pipefail, so a failing samtools sort went unnoticed.
    set -euo pipefail

    if [[ ${is_paired_end}  == true ]]; then
      samtools sort -n ${bam} | \
      samtools fastq -F 4 -1 ${meta.id}.mapped.R1.fq.gz -2 ${meta.id}.mapped.R2.fq.gz
    else
      samtools sort -n ${bam} | \
      samtools fastq -F 4 -0 ${meta.id}.mapped.SE.fq.gz
    fi
    """
}

/*
// --- DOCUMENTATION ----
Writes the mapped reads as FASTQ: "samtools sort -n" groups them by name,
"samtools fastq -F 4" keeps the mapped ones.

Single-end uses "-0", not "-s": "-s" only takes singletons (paired reads whose
mate is gone), so on single-end data it writes an empty file. "-0" gzips by
file extension; "> out.fq.gz" would write plain text under a .gz name.

Known limitation: the paired branch has no "-s", so R1 and R2 can fall out of
step (TODO.md, section 4).
*/
