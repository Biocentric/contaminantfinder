/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Input validation subworkflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Parses and validates the CSV samplesheet, then emits a channel of
    [ meta, [ fastq_1, fastq_2 ] ] tuples.
*/

include { SAMPLESHEET_CHECK } from '../../../modules/local/samplesheet_check/main'

workflow INPUT_CHECK {
    take:
    samplesheet // file: /path/to/samplesheet.csv

    main:
    SAMPLESHEET_CHECK ( samplesheet )
        .csv
        .splitCsv ( header: true, sep: ',' )
        .map { row -> create_fastq_channel(row) }
        .set { reads }

    emit:
    reads                                     // channel: [ val(meta), [ path(fastq_1), path(fastq_2) ] ]
    versions = SAMPLESHEET_CHECK.out.versions // channel: [ path(versions.yml) ]
}

//
// Build the meta map and validate reads from a CSV row.
//
def create_fastq_channel(LinkedHashMap row) {
    // Required columns
    def meta = [:]
    meta.id = row.sample

    def array = []
    if (!file(row.fastq_1).exists()) {
        exit 1, "ERROR: Please check input samplesheet -> Read 1 FASTQ file does not exist!\n${row.fastq_1}"
    }

    if (row.fastq_2) {
        // Paired-end
        if (!file(row.fastq_2).exists()) {
            exit 1, "ERROR: Please check input samplesheet -> Read 2 FASTQ file does not exist!\n${row.fastq_2}"
        }
        meta.single_end = false
        array = [ meta, [ file(row.fastq_1), file(row.fastq_2) ] ]
    } else {
        // Single-end fallback
        meta.single_end = true
        array = [ meta, [ file(row.fastq_1) ] ]
    }

    return array
}
