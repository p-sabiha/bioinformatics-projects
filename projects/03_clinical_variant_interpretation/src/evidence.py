"""Join GRCh38 BRCA1 missense alleles. Classify evidence, never patients."""

import gzip
import pandas as pd


def records(path):
    with gzip.open(path, "rt") as handle:
        for line in handle:
            # Boundary blocks may include partial lines or flanking sequence.
            if not line.startswith(("17\t", "chr17\t")):
                continue
            chrom, pos, identifier, ref, alt, _, qc, raw = line.rstrip().split("\t", 7)
            if not 43044292 <= int(pos) <= 43170245 or len(ref) != 1 or len(alt) != 1:
                continue
            if ref not in "ACGT" or alt not in "ACGT":
                continue
            info = dict(item.split("=", 1) for item in raw.split(";") if "=" in item)
            key = (chrom.removeprefix("chr"), int(pos), ref, alt)
            yield key, identifier, qc, info


def clinical(path):
    out = {}
    for key, identifier, _, info in records(path):
        if (
            info.get("GENEINFO") != "BRCA1:672"
            or "missense_variant" not in info.get("MC", "")
            or "CLNSIG" not in info
        ):
            continue
        if key in out:
            raise ValueError(f"Repeated ClinVar allele {key}")
        out[key] = dict(
            variation_id=identifier,
            hgvs=info["CLNHGVS"],
            clinvar=info["CLNSIG"],
            review=info["CLNREVSTAT"],
        )
    return out


def frequency_band(qc, faf):
    # ENIGMA BRCA1 frequency thresholds only. Other criteria require expert review.
    if qc is None:
        return "No match"
    if qc != "PASS":
        return "Failed QC"
    if faf is None:
        return "FAF unavailable"
    if faf >= 0.001:
        return "BA1 range"
    if faf >= 0.0001:
        return "BS1 strong range"
    if faf >= 0.00002:
        return "BS1 supporting range"
    return "Below BS1"


def annotate(clinvar, gnomad):
    study = clinical(clinvar)
    population = {}
    for key, _, qc, info in records(gnomad):
        if key not in study:
            continue
        if key in population:
            raise ValueError(f"Repeated gnomAD allele {key}")
        population[key] = (qc, info)
    rows = []
    for (chrom, pos, ref, alt), entry in study.items():
        qc, info = population.get((chrom, pos, ref, alt), (None, {}))

        def numeric(field):
            v = info.get(field, ".")
            return float(v) if v != "." else None

        faf = numeric("fafmax_faf95_max")
        rows.append(
            dict(
                chrom=chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                **entry,
                gnomad_filter=qc,
                af=numeric("AF"),
                an=numeric("AN"),
                af_sas=numeric("AF_sas"),
                an_sas=numeric("AN_sas"),
                max_faf95=faf,
                group=info.get("fafmax_faf95_max_gen_anc"),
                evidence=frequency_band(qc, faf),
            )
        )
    return pd.DataFrame(rows)
