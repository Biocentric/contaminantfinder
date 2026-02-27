process FASTP {
    tag "$meta.id"
    label 'process_medium'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/fastp:0.23.4--h5f740d0_0' :
        'quay.io/biocontainers/fastp:0.23.4--h5f740d0_0' }"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.fastp.fastq.gz') , emit: reads
    tuple val(meta), path('*.fastp.json')      , emit: json
    tuple val(meta), path('*.fastp.html')      , emit: html
    tuple val(meta), path('*.fastp.log')       , emit: log
    path  'versions.yml'                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args   ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def paired  = meta.single_end ? '' : "--in2 ${reads[1]} --out2 ${prefix}_2.fastp.fastq.gz"
    """
    fastp \\
        --in1 ${reads[0]} \\
        --out1 ${prefix}_1.fastp.fastq.gz \\
        $paired \\
        --json ${prefix}.fastp.json \\
        --html ${prefix}.fastp.html \\
        --thread $task.cpus \\
        $args \\
        2> ${prefix}.fastp.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$( fastp --version 2>&1 | sed 's/fastp //' )
    END_VERSIONS
    """
}
