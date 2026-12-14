include {normalizeTrimLen} from './param_helpers.nf'

def metadataDir(outputDir) {
    java.nio.file.Path.of(outputDir.toString()).toAbsolutePath().normalize()
        .resolve('RUN_METADATA')
}

def normalizeMetadata(value) {
    if (value == null || value instanceof Boolean || value instanceof Number || value instanceof String) {
        return value
    }
    if (value instanceof Path || value instanceof File) {
        return absoluteMetadataPath(value)
    }
    if (value instanceof Date) {
        return value.toInstant().toString()
    }
    if (value instanceof Map) {
        return value.collectEntries { key, item -> [(key.toString()): normalizeMetadata(item)] }
    }
    if (value instanceof Collection) {
        return value.collect { item -> normalizeMetadata(item) }
    }
    if (value.getClass().isArray()) {
        return value.toList().collect { item -> normalizeMetadata(item) }
    }
    return value.toString()
}

def absoluteMetadataPath(value) {
    if (value == null) {
        return null
    }
    try {
        return java.nio.file.Path.of(value.toString()).toAbsolutePath().normalize().toString()
    }
    catch (Exception _ignored) {
        return value.toString()
    }
}

def safeMetadataValue(closure) {
    try {
        return closure.call()
    }
    catch (Exception _ignored) {
        return null
    }
}

def gitMetadataValue(projectDir, arguments) {
    try {
        def command = ['git', '-C', projectDir.toString()] + arguments
        def process = new ProcessBuilder(command).redirectErrorStream(true).start()
        def output = process.inputStream.text.trim()
        return process.waitFor() == 0 ? output : null
    }
    catch (Exception _ignored) {
        return null
    }
}

def metadataFailureMessage(workflow) {
    safeMetadataValue { -> workflow.errorMessage } ?: safeMetadataValue { -> workflow.errorReport }
}

// Where Nextflow writes its `trace`, `report` or `timeline`, or null when off.
// Read from the session, not derived from params.outDir: nextflow.config builds
// these paths before a -c config is merged, and the -with-* options can move
// them anywhere.
def nextflowReportPath(workflow, scope) {
    safeMetadataValue { ->
        def options = nextflow.Global.session.config[scope] as Map
        options?.enabled && options.file
            ? absoluteMetadataPath(workflow.launchDir.resolve(options.file.toString()))
            : null
    }
}

// The default executor, resolved as Nextflow does: process.executor, then
// executor.name, then NXF_EXECUTOR, then local.
def configuredExecutor() {
    safeMetadataValue { ->
        def config = nextflow.Global.session.config
        def processExecutor = (config.process as Map)?.executor
        def executorName = (config.executor as Map)?.name
        (processExecutor ?: (executorName instanceof String ? executorName : null)
            ?: System.getenv('NXF_EXECUTOR') ?: 'local').toString()
    }
}

def writeRunManifest(workflow, params, configuredOutputDir, status, failureMessage = null) {
    def metadataOutputDir = metadataDir(configuredOutputDir)
    java.nio.file.Files.createDirectories(metadataOutputDir)

    def profile = safeMetadataValue { -> workflow.profile }?.toString() ?: ''
    def gitStatus = gitMetadataValue(workflow.projectDir, ['status', '--porcelain'])
    def manifest = [
        schema_version: 1,
        pipeline: [
            name: safeMetadataValue { -> workflow.manifest.name },
            version: safeMetadataValue { -> workflow.manifest.version },
            repository: safeMetadataValue { -> workflow.manifest.homePage },
            revision: gitMetadataValue(workflow.projectDir, ['rev-parse', '--abbrev-ref', 'HEAD']),
            commit_id: gitMetadataValue(workflow.projectDir, ['rev-parse', 'HEAD']),
            git_dirty: gitStatus == null ? null : !gitStatus.isEmpty()
        ],
        execution: [
            status: status,
            failure_message: failureMessage,
            session_id: safeMetadataValue { -> workflow.sessionId },
            run_name: safeMetadataValue { -> workflow.runName },
            command_line: safeMetadataValue { -> workflow.commandLine },
            profile: profile,
            nextflow_version: nextflow.BuildInfo.version,
            start_time: normalizeMetadata(safeMetadataValue { -> workflow.start }),
            end_time: status == 'RUNNING' ? null : normalizeMetadata(new Date()),
            duration: normalizeMetadata(safeMetadataValue { -> workflow.duration }),
            success: status == 'SUCCESS'
        ],
        runtime: [
            user: safeMetadataValue { -> workflow.userName },
            host: safeMetadataValue { -> java.net.InetAddress.localHost.hostName },
            os: System.getProperty('os.name'),
            os_version: System.getProperty('os.version'),
            architecture: System.getProperty('os.arch'),
            executor: configuredExecutor(),
            // The engine actually in use, not guessed from the profile name.
            container_engine: safeMetadataValue { -> workflow.containerEngine }
        ],
        paths: [
            launch_dir: absoluteMetadataPath(safeMetadataValue { -> workflow.launchDir }),
            project_dir: absoluteMetadataPath(safeMetadataValue { -> workflow.projectDir }),
            work_dir: absoluteMetadataPath(safeMetadataValue { -> workflow.workDir }),
            input_dir: params.samplesheet
                ? null
                : absoluteMetadataPath(params.inDir ?: workflow.launchDir.resolve('input')),
            samplesheet: absoluteMetadataPath(params.samplesheet),
            output_dir: absoluteMetadataPath(configuredOutputDir)
        ],
        analysis: [
            mode: normalizeMetadata(params.mode),
            virus: normalizeMetadata(params.virus),
            clair3_model: params.mode == 'NANOPORE' ? normalizeMetadata(params.clair3_model) : null,
            clair3_qual: params.mode == 'NANOPORE' ? normalizeMetadata(params.clair3_qual) : null,
            mapping_quality: params.mode == 'NANOPORE' ? normalizeMetadata(params.mapping_quality) : null,
            af_threshold: params.mode == 'NANOPORE' ? normalizeMetadata(params.af_threshold) : null,
            min_depth: params.mode == 'NANOPORE' ? normalizeMetadata(params.np_min_depth) : normalizeMetadata(params.depth),
            consensus_mask_rule: params.mode == 'NANOPORE' ? 'depth <= min_depth' : null
        ],
        parameters: normalizeMetadata(params.entrySet().collectEntries { entry ->
            [(entry.key.toString()): entry.value]
        }),
        files: [
            input_checksums: 'input_checksums.tsv',
            resolved_sample_inputs: 'resolved_sample_inputs.tsv',
            software_versions: 'software_versions.tsv',
            containers: 'container_manifest.tsv',
            trace: nextflowReportPath(workflow, 'trace'),
            report: nextflowReportPath(workflow, 'report'),
            timeline: nextflowReportPath(workflow, 'timeline')
        ]
    ]

    def target = metadataOutputDir.resolve('run_manifest.json')
    def temporary = metadataOutputDir.resolve('run_manifest.json.tmp')
    temporary.toFile().text = groovy.json.JsonOutput.prettyPrint(
        groovy.json.JsonOutput.toJson(manifest)
    ) + System.lineSeparator()
    java.nio.file.Files.move(
        temporary,
        target,
        java.nio.file.StandardCopyOption.REPLACE_EXISTING,
        java.nio.file.StandardCopyOption.ATOMIC_MOVE
    )
}

// Shared by main.nf and the metadata tests, so the tests exercise the
// production path. file() accepts a Path or a raw parameter string.
def referenceMetadataChannel(role, source) {
    source
        .filter { value -> value != null }
        .map { value ->
            def resolved = file(value)
            tuple(
                "reference",
                role,
                resolved.toAbsolutePath().normalize().toString(),
                resolved
            )
        }
}

def localContainerSpec(name, pathValue) {
    def identity = absoluteMetadataPath(pathValue)
    def kind = java.nio.file.Files.isDirectory(java.nio.file.Path.of(identity)) ? 'local_sandbox' : 'local_sif'
    [name: name, kind: kind, identity: identity]
}

def remoteContainerSpec(name, uri) {
    [name: name, kind: 'remote_uri', identity: uri]
}

// Singularity/Apptainer need the docker:// prefix on a registry image; Docker
// rejects it. The runClair3 directive in nextflow.config applies the same rule.
def engineImageReference(reference, engine) {
    def value = reference.toString()
    engine == 'docker' ? value.replaceFirst(/^docker:\/\//, '') : value
}

// A tag or digest the Docker daemon resolves, never a local file.
def dockerImageSpec(name, reference) {
    [name: name, kind: 'docker_image', identity: engineImageReference(reference, 'docker')]
}

def toolSpec(mode, name, command, containerValue) {
    [mode: mode, tool: name, command: command, container: containerValue.toString()]
}

// These builders own the spec-map -> tuple field order, which
// captureToolVersion and captureContainerMetadata read positionally.
// engine is workflow.containerEngine, passed in so a test can pin it.
def containerSpecChannel(params, engine) {
    channel.fromList(
        containerSpecs(params, engine).collect { spec ->
            tuple(spec.name, spec.kind, spec.identity)
        }
    )
}

def toolSpecChannel(params, workflow, engine) {
    channel.fromList(
        toolSpecs(params, workflow, engine).collect { spec ->
            tuple(spec.mode, spec.tool, spec.command, spec.container)
        }
    )
}

// Fails on an unknown name rather than writing a manifest that omits an image.
def illuminaContainerSpec(params, name) {
    def image = (params.illumina_containers ?: [:])[name]
    if (!image) {
        error "No image declared for '${name}' in params.illumina_containers (configs/containers.config)"
    }
    return localContainerSpec(name, image)
}

def containerSpecs(params, engine) {
    def specs = []
    if (params.mode == 'NANOPORE') {
        if (engine == 'docker') {
            specs << dockerImageSpec('nanopore_base', params.base_container)
            specs << dockerImageSpec('clair3', params.clair3_container)
        }
        else {
            specs << localContainerSpec('nanopore_base', params.base_container)
            specs << remoteContainerSpec('clair3', params.clair3_container)
        }
        // GENPLOTS uses the base image in NANOPORE mode (configs/containers.config).
    }
    else if (params.mode == 'ILLUMINA') {
        // Names, not paths: params.illumina_containers holds the paths the
        // process directives also read, so the manifest cannot drift from them.
        def names = [
            'edirect',
            'generate_consensus',
            'fastp',
            'samtools',
            'mafft',
            'picard',
            'intrahost_analysis',
            'generate_plots',
            'compiled_outputs'
        ]
        if (params.runSnpEff) {
            names += ['snpeff', 'generate_report']
        }
        if (params.virus == 'sars-cov2') {
            names += ['pangolin', 'nextclade']
        }
        specs.addAll(names.collect { name -> illuminaContainerSpec(params, name) })
    }
    specs.unique { spec -> spec.identity }
}

// Each version command runs in the image it reports on, so the container must be
// a reference the engine in use accepts; see engineImageReference().
def toolSpecs(params, workflow, engine) {
    if (params.mode == 'NANOPORE') {
        def base = engineImageReference(params.base_container, engine)
        def clair3 = engineImageReference(params.clair3_container, engine)
        def specs = [
            toolSpec('NANOPORE', 'porechop_abi', 'porechop_abi --version', base),
            toolSpec('NANOPORE', 'minimap2', 'minimap2 --version', base),
            toolSpec('NANOPORE', 'samtools', 'samtools --version | head -n 1', base),
            toolSpec('NANOPORE', 'bcftools', 'bcftools --version | head -n 1', base),
            toolSpec('NANOPORE', 'clair3', 'run_clair3.sh -v ', clair3),
            // GENPLOTS coverage plot.
            toolSpec('NANOPORE', 'bamdash', 'bamdash --version', base)
        ]
        // Same rule NANOPORE.nf uses to run runBamUtils. bamUtil has no
        // --version; `bam help` prints it on line 2. sed, not head: head closing
        // the pipe early makes the command exit 141 under pipefail.
        if (normalizeTrimLen(params.trimLen) > 0) {
            specs << toolSpec('NANOPORE', 'bamutil', 'bam help 2>&1 | sed -n 2p', base)
        }
        // --primersBED adds no tool: ampliconclip is a samtools subcommand.
        return specs
    }

    def containerDir = java.nio.file.Path.of(workflow.projectDir.toString()).resolve('containers')
    def specs = [
        toolSpec('ILLUMINA', 'fastp', 'fastp --version', containerDir.resolve('fastp:1.0.1.sif')),
        toolSpec('ILLUMINA', 'bwa', 'bwa 2>&1 | head -n 3', containerDir.resolve('generate_consensus:2.0.0.sif')),
        toolSpec('ILLUMINA', 'samtools', 'samtools --version | head -n 1', containerDir.resolve('generate_consensus:2.0.0.sif')),
        toolSpec('ILLUMINA', 'ivar', 'ivar version', containerDir.resolve('generate_consensus:2.0.0.sif')),
        toolSpec('ILLUMINA', 'mafft', 'mafft --version', containerDir.resolve('mafft:7.505_2.sif'))
    ]
    if (params.runSnpEff) {
        specs << toolSpec('ILLUMINA', 'snpeff', 'snpEff -version', containerDir.resolve('snpeff:5.0.sif'))
    }
    if (params.virus == 'sars-cov2') {
        specs << toolSpec('ILLUMINA', 'pangolin', 'pangolin --version', containerDir.resolve('pangolin:4.4.sif'))
        specs << toolSpec('ILLUMINA', 'nextclade', 'nextclade --version', containerDir.resolve('nextclade:3.18.sif'))
    }
    specs
}
