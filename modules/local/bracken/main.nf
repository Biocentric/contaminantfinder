process BRACKEN {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bracken:3.1--h9948957_0' :
        'quay.io/biocontainers/bracken:3.1--h9948957_0' }"

    input:
    tuple val(meta), path(kraken2_report)
    path  db
    val   read_length
    val   taxonomic_level

    output:
    tuple val(meta), path('*.bracken.txt')         , emit: reports
    tuple val(meta), path('*.bracken_summary.txt') , optional: true, emit: summary
    path  'versions.yml'                            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def level  = taxonomic_level  ?: 'S'
    def rlen   = read_length      ?: 150
    """
    bracken \\
        -d $db \\
        -i $kraken2_report \\
        -o ${prefix}.bracken.txt \\
        -r $rlen \\
        -l $level \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bracken: \$( bracken --version 2>&1 | head -n1 | sed 's/Bracken v//' )
    END_VERSIONS
    """
}
