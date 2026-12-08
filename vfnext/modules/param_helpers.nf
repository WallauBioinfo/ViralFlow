// Parameter rules shared by the workflows and metadata_helpers.nf, so that, for
// example, the trimming step and the tool recorded for it cannot disagree.

// A trimLen given on the command line (or forwarded by the wrapper)
// arrives as a String; normalize it once so comparisons with the Integer
// default do not abort the run. Done here, not in step0, because the
// integration tests call NANOPORE directly.
def normalizeTrimLen(value) {
    def raw = value == null ? '0' : value.toString().trim()
    if (!(raw ==~ /\d+/)) {
        error "--trimLen must be a non-negative integer, got '${value}'"
    }
    return raw as Integer
}

// Whether GENPLOTS writes the mapped and unmapped reads. Deliberately the
// original `== true` test: `--writeMappedReads true` arrives as a String and is
// rejected. Known limitation: the boolean parameter bug (TODO.md); fix it here.
def writeMappedReadsEnabled(value) {
    return value == true
}
