nextflow.enable.dsl = 2

include { captureToolVersion } from '../../modules/metadata.nf'

// `echo` stands in for each tool, printing the version line the real tool
// prints, so the parsing is tested without the tools installed.
workflow TOOLVERSION_FIXTURE {
    main:
        def container = params.base_container.toString()

        channel.of(
            tuple("NANOPORE", "clair3", 'echo "Clair3 v1.2.0"', container),
            tuple("NANOPORE", "porechop_abi", 'echo "0.5.1"', container),
            tuple("NANOPORE", "minimap2", 'echo "2.28-r1209"', container),
            tuple("NANOPORE", "bcftools", 'echo "bcftools 1.21"', container),
            tuple("ILLUMINA", "fastp", 'echo "fastp 0.23.2"', container),
            tuple("ILLUMINA", "ivar", 'echo "iVar version 1.3.1"', container),
            tuple("ILLUMINA", "mafft", 'echo "v7.505 (2022/Apr/10)"', container),
            tuple("ILLUMINA", "nextclade", 'echo "nextclade 3.18.0"', container),
            tuple("ILLUMINA", "unversioned", 'echo "no version here"', container)
        )
        .set { specsCh }

        captureToolVersion(specsCh)

    emit:
        captureToolVersion.out
}
