process REPORT {
    publishDir "${projectDir}/results", mode: 'copy', overwrite: true

    input:
    path raw
    path annotated
    path benchmark
    path reports

    output:
    path 'figures'
    path 'tables'

    script:
    """
    # Preview only compiles the graph. It never executes a nested analysis.
    nextflow run "${projectDir}/main.nf" -preview -offline -ansi-log false -with-dag workflow.dot
    PYTHONPATH="${projectDir}:${projectDir}/../.." python -m src.report
    """
}
