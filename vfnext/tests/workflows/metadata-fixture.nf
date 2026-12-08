nextflow.enable.dsl = 2

include {
    METADATA
    captureContainerMetadata
    captureContainerMetadata as capture_missing_container
} from '../../modules/metadata.nf'
include {
    localContainerSpec
    normalizeMetadata
    referenceMetadataChannel
    containerSpecChannel
    toolSpecChannel
} from '../../modules/metadata_helpers.nf'
include { processInputs } from '../../workflows/step0-input-handling.nf'

// Pinned by params, not read from workflow.containerEngine, so tests assert the
// same thing under docker in CI as under singularity elsewhere.
def fixtureEngine() {
    params.getOrDefault('engine', 'singularity')
}

workflow METADATA_FIXTURE {
    main:
        def inputFile = file("${projectDir}/tests/data/bcftools/ref.fa")
        // From the parameter, so this runs under whichever profile is active.
        def containerPath = params.base_container

        checksum_inputs = channel.of(
            tuple(
                "reference",
                "reference_fasta",
                inputFile.toAbsolutePath().normalize().toString(),
                inputFile
            )
        )
        tool_specs = channel.of(
            tuple(
                "NANOPORE",
                "bcftools",
                "bcftools --version | head -n 1",
                containerPath.toString()
            )
        )
        container_specs = channel.of(
            tuple("test_remote", "remote_uri", "docker://example/test:1.0"),
            tuple(
                "test_sandbox",
                "local_sandbox",
                file("${projectDir}/tests/data/metadata/sandbox-container")
                    .toAbsolutePath()
                    .normalize()
                    .toString()
            ),
            tuple(
                "test_sif",
                "local_sif",
                inputFile.toAbsolutePath().normalize().toString()
            )
        )

        METADATA(
            checksum_inputs,
            tool_specs,
            container_specs,
            channel.of([["sample", 1, "single", inputFile.toString(), ""]]),
            params.metadataDir
        )

    emit:
        checksums = METADATA.out.input_checksums
        versions = METADATA.out.software_versions
        containers = METADATA.out.container_manifest
}

workflow MISSING_CONTAINER_FIXTURE {
    main:
        missing_spec = localContainerSpec(
            "missing",
            file("${projectDir}/tests/data/metadata/missing.sif")
        )
        missingContainerCh = channel.of(
            tuple(
                missing_spec.name,
                missing_spec.kind,
                missing_spec.identity
            )
        )

        capture_missing_container(missingContainerCh)
}

workflow CLASSIFY_LOCAL_CONTAINERS_FIXTURE {
    main:
        specs = [
            localContainerSpec(
                "sandbox",
                file("${projectDir}/tests/data/metadata/sandbox-container")
            ),
            localContainerSpec(
                "sif",
                file("${projectDir}/tests/data/bcftools/ref.fa")
            )
        ]
        specsCh = channel.value(specs)

    emit:
        specsCh
}

workflow NORMALIZE_METADATA_FIXTURE {
    main:
        normalized = normalizeMetadata([
            null_value: null,
            enabled: true,
            count: 3,
            memory: 4.GB,
            values: ["a", 2],
            path: file("${projectDir}/tests/data/bcftools/ref.fa")
        ])
        normalizedCh = channel.value(normalized)

    emit:
        normalizedCh
}

// Drives the real builder into the real process, so a field reorder in the
// tuple cannot corrupt container_manifest.tsv unnoticed.
workflow CONTAINER_SPECS_FIXTURE {
    main:
        captureContainerMetadata(containerSpecChannel(params, fixtureEngine()))

    emit:
        rows = captureContainerMetadata.out
}

// Tuples only: captureContainerMetadata would checksum the ILLUMINA .sif files,
// which `viralflow build-containers` fetches and the test machines lack.
workflow CONTAINER_SPECS_TUPLES_FIXTURE {
    main:
        containerSpecsCh = containerSpecChannel(params, fixtureEngine())

    emit:
        containerSpecsCh
}

// Tuples only: captureToolVersion needs each tool's container. METADATA_FIXTURE
// covers the execution path.
workflow TOOL_SPECS_FIXTURE {
    main:
        toolSpecsCh = toolSpecChannel(params, workflow, fixtureEngine())

    emit:
        toolSpecsCh
}

// Real processInputs outputs through the same helper main.nf uses.
workflow OPTIONAL_GFF_METADATA_FIXTURE {
    main:
        processInputs()

        fastaMetadataCh = referenceMetadataChannel(
            "reference_fasta",
            processInputs.out.refFa
        )
        gffMetadataCh = params.mode == "ILLUMINA"
            ? referenceMetadataChannel(
                "referenceGff",
                processInputs.out.refGff
            )
            : channel.empty()

    emit:
        gffMetadataCh
        fastaMetadataCh
}
