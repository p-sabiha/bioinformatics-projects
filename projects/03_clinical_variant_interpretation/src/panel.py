"""A separate GRCh38 teaching panel of ClinVar/gnomAD BRCA1 coding alleles."""

from collections import defaultdict
import gzip
import re

import pandas as pd

# The pinned gnomAD 4.1 chr17 exome VCF header. Byte-range downloads omit the header.
VEP_FIELDS = (
    "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|"
    "HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|"
    "ALLELE_NUM|DISTANCE|STRAND|FLAGS|VARIANT_CLASS|SYMBOL_SOURCE|HGNC_ID|CANONICAL|"
    "MANE_SELECT|MANE_PLUS_CLINICAL|TSL|APPRIS|CCDS|ENSP|UNIPROT_ISOFORM|SOURCE|"
    "DOMAINS|miRNA|HGVS_OFFSET|PUBMED|MOTIF_NAME|MOTIF_POS|HIGH_INF_POS|"
    "MOTIF_SCORE_CHANGE|TRANSCRIPTION_FACTORS|LoF|LoF_filter|LoF_flags|LoF_info"
).split("|")


def _records(path, selected=None):
    """Read complete biallelic SNVs from chromosome 17 BGZF range blocks."""
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if not line.startswith(("chr17\t", "17\t")) or not line.endswith("\n"):
                continue
            chrom, pos, identifier, ref, alt, _, qc, raw = line.rstrip().split("\t", 7)
            key = (chrom.removeprefix("chr"), int(pos), ref, alt)
            if not 43044292 <= key[1] <= 43170245 or len(ref) != 1 or len(alt) != 1:
                continue
            if ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            if selected is not None and key not in selected:
                continue
            info = {}
            for item in raw.split(";"):
                name, sep, value = item.partition("=")
                info[name] = value if sep else True
            yield key, identifier, qc, info


def _mane(text, alt):
    """Select the RefSeq side of the MANE pair once, preserving LOFTEE commas."""
    found = None
    for transcript in re.split(r",(?=[ACGT]\|)", text):
        if "|NM_007294.4|protein_coding|" not in transcript:
            continue
        vep = dict(zip(VEP_FIELDS, transcript.split("|"), strict=True))
        if (
            vep["Allele"] != alt
            or vep["SYMBOL"] != "BRCA1"
            or vep["Feature"] != "NM_007294.4"
            or vep["MANE_SELECT"] != "ENST00000357654.9"
        ):
            continue
        wanted = {"missense_variant", "stop_gained"}.intersection(vep["Consequence"].split("&"))
        if not wanted:
            continue
        if found is not None or len(wanted) != 1:
            raise ValueError("Ambiguous MANE consequence")
        details = dict(item.split(":", 1) for item in vep["LoF_info"].split(",") if ":" in item)
        found = dict(
            gene=vep["SYMBOL"],
            transcript=vep["Feature"],
            hgvsc=vep["HGVSc"],
            hgvsp=vep["HGVSp"],
            consequence=wanted.pop(),
            vep_consequence=vep["Consequence"],
            exon=vep["EXON"],
            protein_position=int(vep["Protein_position"]),
            loftee=vep["LoF"],
            lof_filter=vep["LoF_filter"],
            lof_flags=vep["LoF_flags"],
            nmd_50bp=details.get("50_BP_RULE", ""),
            dist_last_exon=_number(details, "DIST_FROM_LAST_EXON"),
        )
    return found


def _number(info, key):
    value = info.get(key)
    return None if value in (None, ".", "") else float(value)


def _partners(rows):
    """Screen for a distinct expert-reviewed pathogenic allele with the same substitution."""
    groups = defaultdict(list)
    for row in rows:
        row.update(ps1=False, ps1_partner="")
        score = row["spliceai_ds_max"]
        if (
            row["consequence"] == "missense_variant"
            and row["gnomad_filter"] == "PASS"
            and row["hgvsp"]
            and score is not None
            and score <= 0.1
        ):
            groups[row["transcript"], row["hgvsp"]].append(row)
    for group in groups.values():
        for row in group:
            partners = [
                other["variation_id"]
                for other in group
                if other["hgvsc"] != row["hgvsc"]
                and other["variation_id"] != row["variation_id"]
                and other["clinvar"] == "Pathogenic"
                and other["review"] == "reviewed_by_expert_panel"
            ]
            row.update(ps1=bool(partners), ps1_partner="|".join(partners))


def panel(clin_path, gnomad_path):
    """Match chromosome, position, REF and ALT. Never impute missing frequencies."""
    clinical = {}
    for key, identifier, _, info in _records(clin_path):
        if "BRCA1:672" not in info.get("GENEINFO", "").split("|") or "CLNSIG" not in info:
            continue
        if key in clinical:
            raise ValueError(f"Repeated ClinVar allele {key}")
        clinical[key] = dict(
            variation_id=identifier,
            hgvs=info["CLNHGVS"],
            clinvar=info["CLNSIG"],
            review=info["CLNREVSTAT"],
        )
    rows = []
    for key, _, qc, info in _records(gnomad_path, clinical):
        consequence = _mane(info["vep"], key[3])
        if consequence is None:
            continue
        chrom, pos, ref, alt = key
        rows.append(
            dict(
                chrom=chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                **clinical[key],
                **consequence,
                gnomad_filter=qc,
                af=_number(info, "AF"),
                an=_number(info, "AN"),
                ac=_number(info, "AC"),
                af_sas=_number(info, "AF_sas"),
                an_sas=_number(info, "AN_sas"),
                max_faf95=_number(info, "fafmax_faf95_max"),
                group=info.get("fafmax_faf95_max_gen_anc"),
                revel=_number(info, "revel_max"),
                spliceai_ds_max=_number(info, "spliceai_ds_max"),
                lcr="lcr" in info,
                segdup="segdup" in info,
            )
        )
    if not rows or len({r["variation_id"] for r in rows}) != len(rows):
        raise ValueError("Missing or duplicate BRCA1 matches")
    _partners(rows)
    return pd.DataFrame(rows)
