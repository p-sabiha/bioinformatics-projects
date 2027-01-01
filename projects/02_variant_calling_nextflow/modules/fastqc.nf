process FASTQC {
    container "quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
    conda "${projectDir}/envs/fastqc.yml"
    publishDir params.out, mode: 'copy', pattern: '*.html', overwrite: true

    input:
    tuple path(r1), path(r2)

    output:
    path '*_fastqc.zip', emit: archives
    path '*_fastqc.html', emit: pages

    script:
    """
    fastqc --nogroup --quiet $r1 $r2
    """
}
