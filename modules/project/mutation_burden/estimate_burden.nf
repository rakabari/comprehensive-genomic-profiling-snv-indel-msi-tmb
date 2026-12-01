process TMB {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/tmb:1.5.0--pyhdfd78af_1'
        : 'quay.io/biocontainers/tmb:1.5.0--pyhdfd78af_1'}"

    input:
    tuple val(meta), path(vcf), path(vcf_tbi)
    tuple val(meta2), path(targets)
    path tmb_vep_config
    path tmb_mutect2_config

    output:
    tuple val(meta), path("*.log"), emit: log
    tuple val(meta), path ("*_export.vcf.gz"), emit: vcf
    // export a VCF with the considered variants
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def target_bed_argument = targets ? "--bed ${targets}" : ''
    // An explicit effective genome size overrides BED-based territory calculation.
    def effective_region_argument = args.contains("--effGenomeSize") ? '' : target_bed_argument
    """
    pyTMB.py -i ${vcf} \\
        --dbConfig ${tmb_vep_config} \\
        --varConfig ${tmb_mutect2_config} \\
        ${effective_region_argument} \\
        ${args} \\
        --export \\
        > ${prefix}.tmb.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tmb: \$(pyTMB.py --version 2>&1 | sed 's/pyTMB.py (//; s/)//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.tmb.log
    touch ${prefix}_export.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tmb: \$(pyTMB.py --version 2>&1 | sed 's/pyTMB.py (//; s/)//')
    END_VERSIONS
    """
}
