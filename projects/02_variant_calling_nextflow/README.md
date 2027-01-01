Which chromosome 22 variants in NA12878 paired reads also appear in Genome in a Bottle (GIAB)?

![Depth and GIAB agreement across chromosome 22 with variant counts by type](results/figures/calls.png)

**99 alleles passed**, including 77 single-nucleotide variants, 13 insertions and 9 deletions. Of 83 GIAB alleles, 82 matched by sequence and position, and 80 also matched by genotype. Filtering removed four of 103 candidates and preserved all 82 overlaps. [Compare the counts](results/tables/comparison.csv).

> **Use Linux x86-64 or WSL2** for the [pinned environment](../../env/environment.yml). The native workflow also ran on Apple Silicon with separately installed tools.

## Inputs

The [downloader](data/download.py) verifies each checksum.

| GRCh38 input | Bytes |
|---|---:|
| [NA12878 chromosome 22 BAM](https://raw.githubusercontent.com/nf-core/test-datasets/8fd482fd268da2a95ba826eb5e714c8660331182/data/genomics/homo_sapiens/illumina/bam/NA12878.chr22.bam) | 671,814 |
| [GIAB VCF for NA12878](https://raw.githubusercontent.com/nf-core/test-datasets/8fd482fd268da2a95ba826eb5e714c8660331182/data/genomics/homo_sapiens/illumina/vcf/NA12878_GIAB.chr22.vcf.gz) | 6,203 |
| [Ensembl 111 protein-coding GTF](https://raw.githubusercontent.com/nf-core/test-datasets/8fd482fd268da2a95ba826eb5e714c8660331182/data/genomics/homo_sapiens/riboseq_expression/price/Homo_sapiens.GRCh38.111_chr19_22.pc.gtf.gz) | 1,655,276 |
| [ENA chromosome 22 sequence](https://www.ebi.ac.uk/ena/cram/md5/ac37ec46683600f808cdd41eac1d55cd) | 50,818,468 |

## Run

After [setup](../../env/README.md), preview without downloads, then choose one execution mode.

```bash
python run.py --dry-run
python run.py                         # native test profile
nextflow run main.nf -profile test,docker
nextflow run main.nf -profile test,conda
```

The two-CPU test profile downloads inputs automatically. Docker pulls pinned BioContainers. Conda creates per-process environments. All modes use host Python, Java, Nextflow and Graphviz.

**Final VCF** · `results/runtime/annotated.vcf` sits alongside `multiqc_report.html`. [Project 03](../03_clinical_variant_interpretation/) can use the [compact VCF](results/tables/teaching_sites.vcf) with one SnpEff annotation per allele and no genotypes.

## Method

![Nextflow process dependencies](results/figures/workflow.png)

- Recover 4,411 complete read pairs with samtools, excluding marked duplicates and failed reads.
- Check both mates with FastQC and trim with fastp.
- Align against chromosome 22 with BWA-MEM. Sort, index and measure alignments with samtools.
- Call with bcftools using minimum base and mapping qualities of 20.
- Normalise both call sets. Require candidate QUAL ≥ 30 and sample depth ≥ 10.
- Build a local SnpEff database and annotate [retained alleles](results/tables/calls.csv).
- Aggregate quality metrics with MultiQC and compare exact alleles with GIAB.

![Read quality and counts from MultiQC](results/figures/multiqc.png)

![Transition and transversion counts before and after filtering and in GIAB](results/figures/titv.png)

## Limits

FastQC flagged tile quality and GC distribution for both mates. The BAM covers only ~40 kb. Chromosome-only mapping hides competing alignments. Without a confident-region mask, 17 unmatched calls remain unresolved. Protein-coding annotations omit noncoding transcripts. [Walk through the evidence and try five exercises](LEARN.md).
