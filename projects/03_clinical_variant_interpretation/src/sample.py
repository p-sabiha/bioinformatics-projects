"""Join public GRCh38, split, left-normalised chromosome 22 alleles to two archives."""

import gzip

import pandas as pd


def calls(path):
    """Accept either the full SnpEff output or its site-only export from project 02."""
    rows = {}
    with path.open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, _, info = line.rstrip().split("\t")[:8]
            key = (chrom.removeprefix("chr"), int(pos), ref, alt)
            if key[0] != "22" or not 16570000 <= key[1] <= 16610000:
                raise ValueError(f"Outside the indexed GRCh38 study window: {key}")
            if key in rows or "," in alt:
                raise ValueError(f"Expected unique, split alleles from project 02: {key}")
            raw = next((v[4:] for v in info.split(";") if v.startswith("ANN=")), "")
            fields = raw.split(",")[0].split("|")
            if len(fields) != 16 or fields[0] != alt:
                raise ValueError(f"Missing or incompatible SnpEff ANN for {key}")
            rows[key] = dict(
                chrom=key[0],
                pos=key[1],
                ref=ref,
                alt=alt,
                gene=fields[3],
                transcript=fields[6] if fields[5] == "transcript" else "",
                consequence=fields[1],
                hgvsc=fields[9],
                hgvsp=fields[10],
            )
    if not rows:
        raise ValueError("Empty input VCF")
    return rows


def matches(path, keys):
    """Only parse INFO for exact hits. Block edges can contain partial lines."""
    found = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if not line.startswith(("chr22\t", "22\t")) or not line.endswith("\n"):
                continue
            chrom, pos, identifier, ref, alt, _, qc, text = line.rstrip().split("\t")
            key = (chrom.removeprefix("chr"), int(pos), ref, alt)
            if key not in keys:
                continue
            if key in found:
                raise ValueError(f"Duplicate database hit for {key}")
            info = {}
            for item in text.split(";"):
                name, _, value = item.partition("=")
                info[name] = value
            found[key] = identifier, qc, info
    return found


def number(info, field):
    value = info.get(field, ".")
    return float(value) if value not in ("", ".") else None


def group_frequency(info):
    # Restrict the teaching BA1 screen to broad groups with sufficient observations.
    groups = []
    for group in ("afr", "amr", "eas", "nfe", "sas"):
        af, an = number(info, f"AF_{group}"), number(info, f"AN_{group}")
        if af is not None and an is not None and an >= 2000:
            groups.append((af, group, int(an)))
    return max(groups, default=(None, None, None))


def annotate_sample(vcf, clinvar, gnomad):
    sites = calls(vcf)
    clinical = matches(clinvar, sites)
    population = matches(gnomad, sites)
    rows = []
    for key, site in sites.items():
        variation_id, _, cv = clinical.get(key, (None, None, {}))
        _, qc, info = population.get(key, (None, None, {}))
        max_af, group, group_an = group_frequency(info)
        rows.append(
            dict(
                **site,
                variation_id=variation_id,
                clinvar=cv.get("CLNSIG"),
                review=cv.get("CLNREVSTAT"),
                gnomad_filter=qc,
                af=number(info, "AF"),
                ac=number(info, "AC"),
                an=number(info, "AN"),
                af_sas=number(info, "AF_sas"),
                an_sas=number(info, "AN_sas"),
                max_faf95=number(info, "fafmax_faf95_max"),
                max_group_af=max_af,
                group=group,
                group_an=group_an,
                revel=number(info, "revel_max"),
                lcr="lcr" in info,
                segdup="segdup" in info,
            )
        )
    return pd.DataFrame(rows)
