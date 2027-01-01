nextflow.enable.dsl = 2

include { FETCH } from './modules/fetch'
include { RECOVER_PAIRS } from './modules/recover_pairs'
include { FASTQC } from './modules/fastqc'
include { TRIM } from './modules/trim'
include { INDEX } from './modules/index'
include { ALIGN } from './modules/align'
include { SORT } from './modules/sort'
include { CALL } from './modules/call'
include { ANNOTATE } from './modules/annotate'
include { MULTIQC } from './modules/multiqc'
include { REPORT } from './modules/report'

workflow {
    FETCH(file("${projectDir}/data/download.py"))
    RECOVER_PAIRS(FETCH.out.bam)
    FASTQC(RECOVER_PAIRS.out)
    TRIM(RECOVER_PAIRS.out)
    INDEX(FETCH.out.reference)
    ALIGN(TRIM.out.reads, INDEX.out)
    SORT(ALIGN.out, FETCH.out.reference)
    CALL(SORT.out.aligned, FETCH.out.reference, SORT.out.fai, FETCH.out.comparison)
    ANNOTATE(CALL.out.passing, FETCH.out.reference, FETCH.out.gtf)
    MULTIQC(FASTQC.out.archives, TRIM.out.report, SORT.out.stats, SORT.out.flags)
    REPORT(CALL.out.raw, ANNOTATE.out, CALL.out.benchmark, MULTIQC.out.reports)
}
