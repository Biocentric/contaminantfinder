process KRAKEN2 {
    tag "$meta.id"
    label 'process_high'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/kraken2:2.1.7.1--pl5321h077b44d_0' :
        'quay.io/biocontainers/kraken2:2.1.7.1--pl5321h077b44d_0' }"

    input:
    tuple val(meta), path(reads)
    path  db

    output:
    tuple val(meta), path('*.kraken2.report.txt')         , emit: report
    tuple val(meta), path('*.kraken2.classifiedreads.txt'), emit: classified_txt
    tuple val(meta), path('*_unclassified_1.fastq.gz')    , emit: unclassified_reads_r1
    tuple val(meta), path('*_unclassified_2.fastq.gz')    , optional: true, emit: unclassified_reads_r2
    tuple val(meta), path('*_classified_1.fastq.gz')      , optional: true, emit: classified_reads_r1
    path  'versions.yml'                                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args   ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def paired    = meta.single_end ? '' : '--paired'
    def input     = meta.single_end ? reads : "${reads[0]} ${reads[1]}"
    """
    kraken2 \\
        --db $db \\
        --threads $task.cpus \\
        --report ${prefix}.kraken2.report.txt \\
        --classified-out ${prefix}_classified#.fastq \\
        --unclassified-out ${prefix}_unclassified#.fastq \\
        --output ${prefix}.kraken2.classifiedreads.txt \\
        --gzip-compressed \\
        $paired \\
        $args \\
        $input

    # Compress the classified / unclassified reads to save space
    gzip -f ${prefix}_unclassified_1.fastq
    [ -f ${prefix}_unclassified_2.fastq ] && gzip -f ${prefix}_unclassified_2.fastq || true
    [ -f ${prefix}_classified_1.fastq ]   && gzip -f ${prefix}_classified_1.fastq   || true
    [ -f ${prefix}_classified_2.fastq ]   && gzip -f ${prefix}_classified_2.fastq   || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kraken2: \$( kraken2 --version 2>&1 | head -n1 | sed 's/Kraken version //' )
    END_VERSIONS
    """
}
