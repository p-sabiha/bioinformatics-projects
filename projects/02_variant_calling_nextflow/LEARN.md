# From read pairs to alternate alleles

The reference genome is a coordinate system. A person's sequence can differ at one base, include extra bases or lack bases present in the reference. A **read** is an observation of a short stretch of DNA. A single difference in one read could be a sequencing error. Calling a **variant** means deciding whether the evidence across reads supports an alternative sequence at that position.

A diploid cell usually has two copies of chromosome 22. In a simple two-allele VCF record, `0` represents the reference and `1` the alternate allele. The genotype `0/1` means one copy of each, while `1/1` means both carry the alternate allele. The slash leaves the ordering of chromosome copies unspecified.

## Trace one call

Open [calls.csv](results/tables/calls.csv) and find position **16,591,593**. The reference is A and the alternate is G. The sample depth is 54, the genotype is `1/1`, and the same allele occurs in the GIAB comparison. Inspect the full row after running the project.

```bash
bcftools query -i 'POS=16591593' \
  -f '%CHROM %POS %REF %ALT [%GT %DP %AD] %INFO/ANN\n' results/runtime/annotated.vcf
```

The allele depths `0,54` show how many reads support the reference and alternate bases under the caller's counting rules. The first SnpEff annotation is a missense change in **CCT8L2**. The transcript runs on the reverse strand, so genomic A→G appears as T→C in the transcript. The predicted amino acid change is Trp320Arg. A predicted coding consequence alone says little about the effect on a person's health.

## Follow the data through the workflow

[run.py](run.py) launches Nextflow with the laptop-sized `test` profile. Its `--dry-run` option uses Nextflow's preview to build the graph without scheduling work. A successful preview checks workflow structure. Running real data is still necessary to check each executable and the file formats.

1. [FETCH](modules/fetch.nf) invokes [data/download.py](data/download.py), which verifies four files using SHA-256. It wraps the chromosome sequence into FASTA and selects chromosome 22 from the Ensembl protein-coding annotations. The GTF uses `22` and the reference uses `chr22`, so the parser adds the prefix without changing coordinates. The sequence was chosen using the chromosome checksum stored in the BAM header. Matching chromosome names alone cannot guarantee matching reference bases.
2. [main.nf](main.nf) connects eleven processes, each in its own [module](modules/). A process consumes inputs and emits outputs through channels. In the [workflow graph](results/figures/workflow.png), reference indexing can start while samtools recovers paired reads. Alignment waits for the index and trimmed pairs. MultiQC can finish independently of variant annotation. [nextflow.config](nextflow.config) selects the execution environment, keeping the graph unchanged.
3. [RECOVER_PAIRS](modules/recover_pairs.nf) groups alignments by read name with `samtools collate`. Its [FASTQ conversion](https://www.htslib.org/doc/samtools-fasta.html) excludes secondary, failed-QC, duplicate and supplementary alignments with the flag mask `0xF00`. The input contains 10,071 alignment records. After exclusions, 8,974 reads remain. Discarding 152 reads without a usable mate leaves 4,411 pairs. This reconstruction keeps the exercise small and preserves the original selection bias towards this interval.
4. [FASTQC](modules/fastqc.nf) examines both 150-base mates. [TRIM](modules/trim.nf) uses fastp to remove adapters, filter poor reads and require at least 50 bases. MultiQC reports 62 low-quality and eight too-short reads removed. Both mates fail the per-tile quality and per-sequence GC checks. The narrow genomic interval can affect GC composition. To investigate the tile issue, inspect the full library before attributing it to the instrument. Trimming alone cannot resolve that question.
5. [INDEX](modules/index.nf) builds the BWA reference index. [ALIGN](modules/align.nf) uses BWA-MEM for these paired short DNA reads. A splice-aware aligner would be useful for RNA reads crossing exon junctions. Here the task is continuous genomic DNA alignment. [SORT](modules/sort.nf) uses samtools to sort records by coordinate so nearby observations can be processed together, build an index for interval lookups and write two alignment reports. The 8,746 properly paired reads represent 4,373 pairs.
6. [CALL](modules/call.nf) uses [bcftools](https://www.htslib.org/doc/bcftools.html). The pileup collects observations by position. Mapping quality measures confidence in placement, while base quality measures confidence in a particular nucleotide. Each minimum is 20. The multiallelic caller uses genotype likelihoods, which preserve more evidence than a simple majority vote. Normalisation splits multiallelic records and left-aligns indels. The final filters require site quality of 30 and sample depth of 10.
7. [ANNOTATE](modules/annotate.nf) builds a [local SnpEff database](https://pcingola.github.io/SnpEff/snpeff/build_db/) using the same sequence and a GTF. Independent transcript and protein checks are disabled because this subset supplies neither validation FASTA. Read the complete `ANN` field for transcript-specific effects. The CSV displays only the first effect.
8. [MULTIQC](modules/multiqc.nf) collects FastQC, fastp and samtools logs. [REPORT](modules/report.nf) waits for the VCFs and MultiQC exports. It uses a Nextflow preview to capture the dependency graph without repeating the analysis. [src/report.py](src/report.py) reads the module exports, verifies that the number of surviving reads equals the alignment input, and generates the figures. [src/variants.py](src/variants.py) classifies substitutions and compares normalised alleles by chromosome, position, REF and ALT.

## Choose the execution environment

The test profile schedules at most two CPUs. Run `nextflow run main.nf -profile test` to use the tools already on your path. Adding `,conda` selects the environment file named in each tool module. Adding `,docker` instead selects a versioned BioContainers image per tool. The download and reporting helpers run on the host in all three modes. The optional [Dockerfile](Dockerfile) defines a combined command-line toolbox for manual experiments. The workflow itself pulls individual images directly.

Compare [teaching_sites.vcf](results/tables/teaching_sites.vcf) with the local `results/runtime/annotated.vcf`. The eight-column export passes only the first SnpEff consequence in INFO to [project 03](../03_clinical_variant_interpretation/), dropping sample-level data. To examine all transcripts, read support or genotype, return to the full local file.

## Questions to expect

**Why can two tools agree on an allele but disagree on its genotype?** Both may identify G at the same coordinate while one reports `0/1` and the other `1/1`. Here 82 exact allele matches yield 80 matching genotypes.

**Are the other 17 calls errors?** That remains unknown. A GIAB record can be absent because the region was excluded or the same change was represented differently. A [formal benchmark](https://pubmed.ncbi.nlm.nih.gov/30858580/) should use matched confident regions and compare equivalent haplotypes.

**What does Ti/Tv measure?** A transition exchanges A with G or C with T. Other single-base substitutions are transversions. Insertions and deletions contribute to neither count. Here 55 divided by 22 gives 2.50. A 40 kb sample is too small to establish a universal quality threshold.

**Why does a 99.98% mapping rate deserve caution?** The supplied BAM already selects reads from chromosome 22. Realigning against only this chromosome removes alternative placements elsewhere in the genome.

## Five exercises

1. Change the sample depth cutoff in `CALL` from 10 to 20. Expect 93 retained alleles, including 79 GIAB matches. Stronger filtering can remove supported alleles.
2. Remove the QUAL and DP constraints while keeping the literal allele check. Expect 103 candidate alleles and the same 82 matches. Look at the four calls the default filters remove.
3. Compare genotypes as well as alleles in the fixture files. Expect six shared alleles and four matching genotypes. Use [the tests](tests/test_variants.py) to check your logic.
4. Plot only substitutions, colouring transitions and transversions separately. Expect 77 points. Check whether your ratio function returns an undefined value for a transitions-only subset.
5. Temporarily reverse the order of REF and ALT in the key for the comparison VCF only. Expect far fewer matches. Restore the original order, then rerun the tests to confirm the comparison works.
