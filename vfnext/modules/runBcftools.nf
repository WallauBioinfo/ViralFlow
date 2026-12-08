
process runBcftools {
    label "NP_basecontainer"
    publishDir { "${params.outDir}/${meta.id}_results/" }, mode: 'copy', overwrite: true
    tag "${meta.id}"

    input:
        tuple val(meta), path(vcf)
        path(ref)
        val(af_threshold) // 0.51

    output:
        tuple val(meta),
              path("${meta.id}.filtered.vcf.gz"),
              path("${meta.id}.filtered.vcf.gz.tbi")

    script:
    // FILTER="PASS" too: Clair3's --qual labels low calls LowQual rather than
    // dropping them, so without it they reached the consensus.
    """
    set -euo pipefail

    bcftools norm -m - -f ${ref} ${vcf} -Ou \
        | bcftools filter -i 'FILTER="PASS" && FORMAT/AF >= ${af_threshold}' -Oz \
            -o ${meta.id}.filtered.vcf.gz

    bcftools index --tbi ${meta.id}.filtered.vcf.gz
    """
}

process runBcftoolsConsensus {
    label "NP_basecontainer"
    publishDir { "${params.outDir}/${meta.id}_results/" }, mode: 'copy', overwrite: true
    tag "${meta.id}"

    input:
        tuple val(meta), path(vcf), path(tbi), path(bam), path(bai)
        path(ref)
        val(min_depth) // 3

    output:
        tuple val(meta), path("${meta.id}.consensus.fa"), path("${meta.id}.low_cov.bed"), path("${meta.id}.cov.bed")

    script:
    """
    set -euo pipefail

    # low-coverage regions, masked in the consensus. -aa, not -a: -a skips
    # contigs no read reached, so an empty sample's consensus was the reference.
    samtools depth -J -aa ${bam} > ${meta.id}.cov.bed
    awk '\$3 <= int(${min_depth}) {print \$1 "\t" \$2-1 "\t" \$2}' ${meta.id}.cov.bed > ${meta.id}.low_cov.bed

    # call consensus sequence and rename it
    bcftools consensus -f ${ref} --mask ${meta.id}.low_cov.bed ${vcf} > ${meta.id}.consensus.fa
    sed -i -e 's/>.*/>${meta.id}/' ${meta.id}.consensus.fa
    """
}
