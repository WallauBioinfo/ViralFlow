
process runFaidx {
    label "NP_basecontainer"
    tag "${ref}"

    input:
        path(ref)

    output:
        path("${ref}.fai"), emit: fai

    script:
    """
    set -euo pipefail

    samtools faidx ${ref}
    """
}

/*
Indexes the reference once per run, rather than inside every Clair3 task.
Separate from genFaIdx.nf, which runs in ILLUMINA's generate_consensus image
(configs/containers.config); NANOPORE should not need that image.
*/
