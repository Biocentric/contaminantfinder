/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { INPUT_CHECK                   } from '../subworkflows/local/input_check/main'

// FastQC is run twice (raw + trimmed). DSL2 requires an alias for each call.
include { FASTQC as FASTQC_RAW          } from '../modules/local/fastqc/main'
include { FASTQC as FASTQC_TRIM         } from '../modules/local/fastqc/main'

include { FASTP                         } from '../modules/local/fastp/main'
include { KRAKEN2                       } from '../modules/local/kraken2/main'
include { BRACKEN                       } from '../modules/local/bracken/main'
include { SEQTK_SAMPLE                  } from '../modules/local/seqtk_sample/main'
include { BLASTN                        } from '../modules/local/blastn/main'
include { MULTIQC                       } from '../modules/local/multiqc/main'
include { GENERATE_REPORT               } from '../modules/local/generate_report/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW: CONTAMINANTFINDER
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow CONTAMINANTFINDER {

    // -------------------------------------------------------------------------
    // Validate parameters
    // -------------------------------------------------------------------------
    if (!params.input)      { error "Please provide an input samplesheet with --input" }
    if (!params.kraken2_db) { error "Please provide a Kraken2 database path with --kraken2_db" }
    if (!params.skip_blast && !params.blast_db) {
        log.warn "No --blast_db provided. BLAST step will be skipped. Pass --skip_blast to suppress this warning."
    }

    ch_versions = Channel.empty()

    // -------------------------------------------------------------------------
    // 1. Parse & validate samplesheet
    // -------------------------------------------------------------------------
    INPUT_CHECK (
        file(params.input, checkIfExists: true)
    )
    ch_reads    = INPUT_CHECK.out.reads
    ch_versions = ch_versions.mix(INPUT_CHECK.out.versions)

    // -------------------------------------------------------------------------
    // 2. FastQC on raw reads
    // -------------------------------------------------------------------------
    FASTQC_RAW ( ch_reads )
    ch_versions = ch_versions.mix(FASTQC_RAW.out.versions.first())

    // -------------------------------------------------------------------------
    // 3. Adapter trimming & quality filtering (fastp)
    // -------------------------------------------------------------------------
    FASTP ( ch_reads )
    ch_trimmed  = FASTP.out.reads
    ch_versions = ch_versions.mix(FASTP.out.versions.first())

    // -------------------------------------------------------------------------
    // 4. FastQC on trimmed reads
    // -------------------------------------------------------------------------
    FASTQC_TRIM ( ch_trimmed )
    ch_versions = ch_versions.mix(FASTQC_TRIM.out.versions.first())

    // -------------------------------------------------------------------------
    // 5. Kraken2 taxonomic classification
    // -------------------------------------------------------------------------
    ch_kraken2_db = Channel.fromPath(params.kraken2_db, type: 'dir', checkIfExists: true)

    KRAKEN2 (
        ch_trimmed,
        ch_kraken2_db.first()
    )
    ch_versions = ch_versions.mix(KRAKEN2.out.versions.first())

    // -------------------------------------------------------------------------
    // 6. Bracken abundance re-estimation (optional)
    // -------------------------------------------------------------------------
    ch_bracken_reports = Channel.empty()

    if (!params.skip_bracken) {
        BRACKEN (
            KRAKEN2.out.report,
            ch_kraken2_db.first(),
            params.bracken_readlen,
            params.bracken_level
        )
        ch_bracken_reports = BRACKEN.out.reports
        ch_versions        = ch_versions.mix(BRACKEN.out.versions.first())
    }

    // -------------------------------------------------------------------------
    // 7. Subsample unclassified reads → BLAST (optional)
    // -------------------------------------------------------------------------
    ch_blast_results = Channel.empty()

    if (!params.skip_blast && params.blast_db) {
        ch_blast_db = Channel.fromPath(params.blast_db, type: 'dir', checkIfExists: true)

        SEQTK_SAMPLE (
            KRAKEN2.out.unclassified_reads_r1,
            params.blast_max_reads
        )
        ch_versions = ch_versions.mix(SEQTK_SAMPLE.out.versions.first())

        BLASTN (
            SEQTK_SAMPLE.out.fasta,
            ch_blast_db.first(),
            params.blast_db_name
        )
        ch_blast_results = BLASTN.out.results
        ch_versions      = ch_versions.mix(BLASTN.out.versions.first())
    }

    // -------------------------------------------------------------------------
    // 8. Collect all files for MultiQC
    // -------------------------------------------------------------------------
    ch_multiqc_config = params.multiqc_config
        ? Channel.fromPath(params.multiqc_config, checkIfExists: true)
        : Channel.fromPath("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)

    ch_multiqc_extra = Channel.value(file("$projectDir/assets/NO_FILE"))

    ch_multiqc_files = Channel.empty()
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC_RAW.out.zip.collect{ it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIM.out.zip.collect{ it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.collect{ it[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.html.collect{ it[1] }.ifEmpty([]))

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.collect().ifEmpty([]),
        ch_multiqc_extra.collect().ifEmpty([])
    )
    ch_versions = ch_versions.mix(MULTIQC.out.versions)

    // -------------------------------------------------------------------------
    // 9. Generate interactive HTML contamination report
    // -------------------------------------------------------------------------
    ch_kraken2_all = KRAKEN2.out.report.collect{ it[1] }
    ch_bracken_all = ch_bracken_reports.collect{ it[1] }.ifEmpty([])
    ch_blast_all   = ch_blast_results.collect{ it[1] }.ifEmpty([])
    ch_fastp_all   = FASTP.out.json.collect{ it[1] }

    GENERATE_REPORT (
        ch_kraken2_all,
        ch_bracken_all,
        ch_blast_all,
        ch_fastp_all,
        workflow.manifest.version
    )
    ch_versions = ch_versions.mix(GENERATE_REPORT.out.versions)

    // -------------------------------------------------------------------------
    // Emit software versions summary
    // -------------------------------------------------------------------------
    ch_versions
        .unique()
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info")
}
