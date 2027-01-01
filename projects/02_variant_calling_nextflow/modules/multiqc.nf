process MULTIQC {
    container "quay.io/biocontainers/multiqc:1.28--pyhdfd78af_0"
    conda "${projectDir}/envs/multiqc.yml"
    publishDir params.out, mode: 'copy', overwrite: true

    input:
    path archives
    path trim
    path stats
    path flags

    output:
    path 'multiqc_report.html'
    path 'multiqc_data', emit: reports

    script:
    """
    multiqc --force --no-ansi --require-logs -m fastqc -m fastp -m samtools .
    """
}
