"""Read single-sample, split and left-aligned VCFs from the workflow."""

from pathlib import Path

import pandas as pd


def variant_kind(ref, alt):
    """Classify one literal allele pair, keeping complex substitutions separate."""
    if not set(ref + alt) <= set("ACGT") or ref == alt:
        raise ValueError(f"Expected distinct DNA alleles, got {ref} and {alt}")
    if len(ref) == len(alt) == 1:
        return "Transition" if ref + alt in {"AG", "GA", "CT", "TC"} else "Transversion"
    if len(ref) == 1:
        return "Insertion"
    if len(alt) == 1:
        return "Deletion"
    return "Complex"


def read_calls(path):
    """Key normalised alleles by chromosome, 1-based position, reference and alternate."""
    records = []
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, qual, _, info, fmt, sample = line.strip().split("\t")
            fields = dict(zip(fmt.split(":"), sample.split(":")))
            genotype = fields["GT"].replace("|", "/").split("/")
            if "1" not in genotype:
                continue
            # Preserve the first SnpEff effect for inspection. The VCF retains all transcripts.
            ann = next((v[4:] for v in info.split(";") if v.startswith("ANN=")), "")
            effect = ann.split(",")[0].split("|")
            records.append(
                {
                    "chrom": chrom,
                    "pos": int(pos),
                    "ref": ref,
                    "alt": alt,
                    "genotype": "/".join(sorted(genotype)),
                    "kind": variant_kind(ref, alt),
                    "depth": fields.get("DP", ""),
                    "quality": float(qual),
                    "effect": effect[1] if ann else "",
                    "gene": effect[3] if ann else "",
                }
            )
    if not records:
        raise ValueError(f"No alternate alleles in {path}")
    return pd.DataFrame(records).set_index(["chrom", "pos", "ref", "alt"], verify_integrity=True)


def compare(calls, reference):
    """Measure overlap with the supplied GIAB slice, without assuming callable regions."""
    shared = calls.index.intersection(reference.index)
    concordant = calls.loc[shared, "genotype"].eq(reference.loc[shared, "genotype"])
    return {
        "called": len(calls),
        "giab": len(reference),
        "shared": len(shared),
        "called_only": len(calls) - len(shared),
        "giab_only": len(reference) - len(shared),
        "shared_genotype": int(concordant.sum()),
    }


def spectrum(calls):
    counts = calls.kind.value_counts()
    ti, tv = counts.get("Transition", 0), counts.get("Transversion", 0)
    return ti, tv, ti / tv if tv else None


def export_sites(source, destination):
    """Project the first SnpEff effect per split allele, with no sample columns."""
    with Path(source).open() as full, Path(destination).open("w") as out:
        for line in full:
            if line.startswith(
                ("##fileformat=", "##contig=", "##SnpEffVersion=", "##INFO=<ID=ANN,")
            ):
                out.write(line)
            elif line.startswith("#CHROM"):
                out.write("\t".join(line.split("\t")[:8]) + "\n")
            elif not line.startswith("#"):
                chrom, pos, _, ref, alt, _, _, info, *_ = line.rstrip().split("\t")
                ann = next(
                    (item.split(",")[0] for item in info.split(";") if item.startswith("ANN=")),
                    None,
                )
                if not ann:
                    raise ValueError(f"No SnpEff annotation for {chrom} {pos}")
                out.write("\t".join([chrom, pos, ".", ref, alt, ".", ".", ann]) + "\n")
