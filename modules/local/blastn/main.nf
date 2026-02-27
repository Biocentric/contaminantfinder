process BLASTN {
    tag "$meta.id"
    label 'process_high'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/blast:2.15.0--pl5321h6f7f691_1' :
        'quay.io/biocontainers/blast:2.15.0--pl5321h6f7f691_1' }"

    input:
    tuple val(meta), path(fasta)
    path  blast_db_dir          // directory containing BLAST database files
    val   blast_db_name         // e.g. "nt"

    output:
    tuple val(meta), path('*.blast.txt'), emit: results
    path  'versions.yml'                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def db     = "${blast_db_dir}/${blast_db_name}"

    // BLAST output columns:
    // qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore staxids sscinames scomnames sskingdoms
    """
    # Exit gracefully if the FASTA is empty (no unclassified reads)
    if [ ! -s "${fasta}" ]; then
        echo -e "qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tstaxids\tsscinames\tscomnames\tsskingdoms" > ${prefix}.blast.txt
        echo "No unclassified reads to BLAST — skipping" >&2
    else
        blastn \\
            -query ${fasta} \\
            -db ${db} \\
            -num_threads $task.cpus \\
            $args \\
            -out ${prefix}.blast.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$( blastn -version 2>&1 | head -n1 | sed 's/blastn: //' )
    END_VERSIONS
    """
}
