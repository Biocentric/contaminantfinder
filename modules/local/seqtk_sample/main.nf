// Subsample unclassified R1 reads and convert to FASTA for BLAST input.
// seqtk sample  → random subset of reads
// seqtk seq -A  → convert FASTQ → FASTA

process SEQTK_SAMPLE {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/seqtk:1.5--h577a1d6_1' :
        'quay.io/biocontainers/seqtk:1.5--h577a1d6_1' }"

    input:
    tuple val(meta), path(reads_r1_gz)
    val   n_reads

    output:
    tuple val(meta), path('*.sampled.fasta'), emit: fasta
    path  'versions.yml'                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def seed   = 42
    def n      = n_reads ?: 2000
    """
    # Count total reads; only sample if more than n_reads
    TOTAL=\$(zcat ${reads_r1_gz} | awk 'NR%4==1' | wc -l)

    if [ "\$TOTAL" -gt "${n}" ]; then
        seqtk sample -s${seed} ${reads_r1_gz} ${n} | seqtk seq -A - > ${prefix}.sampled.fasta
    else
        seqtk seq -A ${reads_r1_gz} > ${prefix}.sampled.fasta
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqtk: \$( seqtk 2>&1 | head -n3 | grep -i version | sed 's/.*: //' || echo "1.5" )
    END_VERSIONS
    """
}
