# Offline test excerpts

Each gzip file contains eight tab-separated VCF columns without a header.
The first seven columns retain their source values, including chromosome prefixes
and FILTER. INFO keeps the fields needed by the tests. Missing values stay missing.
These small selections cannot establish absence from an entire database.

The GRCh38 sources are ClinVar release 20251221 and gnomAD v4.1. The exact
URLs and BGZF byte ranges are in the [chromosome 17 downloader](../../data/download.py)
and [chromosome 22 source list](../../src/chr22.py).

| Files | Selection | What the tests exercise |
| --- | --- | --- |
| `clinvar.tsv.gz`, `gnomad.tsv.gz` | Eight BRCA1 ClinVar rows and six corresponding exome records between 43045680 and 43049179 | Molecular consequence, alternate allele matching, QC, missing filtering frequencies and South Asian counts |
| `clinvar_mane.tsv.gz`, `gnomad_mane.tsv.gz` | Four matched alleles on chromosome 17 at 43045767 G>A, 43049174 G>A, 43070973 G>C and 43070973 G>T | Two stop gains with different predicted decay outcomes and two DNA changes encoding the same amino acid substitution |
| `clinvar22.tsv.gz` | First four complete ClinVar records in chr22:16570000-16610000 | A regional lookup with no exact hits among the project 02 calls |
| `gnomad22.tsv.gz` | All 51 genome records at 16583050, 16584661, 16584662, 16591593 and 16597383 | Frequency screening, low complexity, segmental duplication and exact indel matching |

For each MANE exome record, the VEP projection retains the complete
`NM_007294.4` annotation with all 46 pipe-separated fields, including any commas
within LOFTEE details. The genome excerpt keeps the available AF and AN values for
afr, amr, eas, nfe and sas, plus the original `lcr` and `segdup` flags when present.
At 16584662 the archived CA>C deletion shares a position with a C>A call.
At 16597383 the excerpt includes 47 records, so position alone cannot identify an allele.
