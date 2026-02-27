process MULTIQC {
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.21--pyhdfd78af_0' :
        'quay.io/biocontainers/multiqc:1.21--pyhdfd78af_0' }"

    input:
    path multiqc_files, stageAs: 'multiqc_input/*'
    path multiqc_config
    path extra_multiqc_config, stageAs: 'multiqc_extra_config*'

    output:
    path '*multiqc_report.html', emit: report
    path '*_data'               , emit: data
    path '*_plots'              , optional: true, emit: plots
    path 'versions.yml'         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args        = task.ext.args ?: ''
    def config_cmd  = multiqc_config ? "--config ${multiqc_config}" : ''
    def extra_cmd   = extra_multiqc_config.name != 'NO_FILE' ? "--config ${extra_multiqc_config}" : ''
    """
    multiqc \\
        --force \\
        $config_cmd \\
        $extra_cmd \\
        $args \\
        multiqc_input/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$( multiqc --version | sed 's/multiqc, version //' )
    END_VERSIONS
    """
}
