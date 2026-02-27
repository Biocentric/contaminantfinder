#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/contaminantfinder
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    GitHub  : https://github.com/nf-core/contaminantfinder
    Website : https://nf-co.re/contaminantfinder
    Slack   : https://nfcore.slack.com/channels/contaminantfinder
----------------------------------------------------------------------------------------
    Detects contaminating organisms (bacteria, fungi, eukaryotes) in paired-end
    RNA-Seq FASTQ files using Kraken2, Bracken and BLAST, producing an interactive
    HTML report.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATE & PRINT PARAMETER SUMMARY
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Print help if requested
if (params.help) {
    log.info """
    =========================================
     nf-core/contaminantfinder
    =========================================
    Usage:
        nextflow run main.nf \\
            --input samplesheet.csv \\
            --kraken2_db /path/to/kraken2_db \\
            --outdir results \\
            -profile singularity

    Mandatory arguments:
        --input          Path to samplesheet CSV (sample,fastq_1,fastq_2)
        --outdir         Output directory
        --kraken2_db     Path to Kraken2 database directory

    Optional arguments:
        --blast_db       Path to BLAST NT database directory
        --skip_blast     Skip BLAST step (default: false)
        --skip_bracken   Skip Bracken step (default: false)
        --bracken_readlen  Read length for Bracken (default: 150)
        --bracken_level    Taxonomic level for Bracken S/G/F/O/C/P (default: S)
        --blast_max_reads  Max reads to BLAST per sample (default: 2000)
        --blast_evalue     BLAST e-value cutoff (default: 1e-5)
        --multiqc_title    MultiQC report title
        --help           Print this help message
    =========================================
    """.stripIndent()
    System.exit(0)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CONTAMINANTFINDER } from './workflows/contaminantfinder'

//
// WORKFLOW: Run main nf-core/contaminantfinder analysis pipeline
//
workflow NFCORE_CONTAMINANTFINDER {
    CONTAMINANTFINDER ()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN ALL WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    NFCORE_CONTAMINANTFINDER ()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
