process GENERATE_REPORT {
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.11' :
        'docker.io/python:3.11-slim' }"

    input:
    path kraken2_reports          // all *.kraken2.report.txt files
    path bracken_reports          // all *.bracken.txt files  (may be empty list)
    path blast_results            // all *.blast.txt files    (may be empty list)
    path fastp_jsons              // all *.fastp.json files
    val  pipeline_version

    output:
    path 'contamination_report.html', emit: report
    path 'versions.yml'              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def bracken_arg = bracken_reports ? "--bracken_reports ${bracken_reports}" : ''
    def blast_arg   = blast_results   ? "--blast_results ${blast_results}"     : ''
    def ver_arg     = pipeline_version ? "--pipeline_version '${pipeline_version}'" : ''
    """
    generate_report.py \\
        --kraken2_reports ${kraken2_reports} \\
        ${bracken_arg} \\
        ${blast_arg} \\
        --fastp_jsons ${fastp_jsons} \\
        ${ver_arg} \\
        --output contamination_report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$( python --version | sed 's/Python //' )
    END_VERSIONS
    """
}
