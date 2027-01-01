import csv
import gzip
import pandas as pd


def read_geo(count_file, matrix_file):
    fields = {}
    with gzip.open(matrix_file, "rt") as handle:
        for key, *values in csv.reader(
            (line for line in handle if line.startswith("!Sample_")), delimiter="\t"
        ):
            if key == "!Sample_title":
                fields["sample"] = values
            elif key == "!Sample_geo_accession":
                fields["GSM"] = values
            elif key == "!Sample_characteristics_ch1" and values[0].startswith(
                ("pair id:", "tissue:")
            ):
                fields[values[0].split(":")[0]] = [v.split(": ")[1] for v in values]
    meta = pd.DataFrame(fields).set_index("sample").rename(columns={"pair id": "donor"})
    meta["condition"] = meta.pop("tissue").map(
        {"colon cancer tissue": "Cancer", "nontumor colon tissue": "Nontumor"}
    )
    if meta.isna().any().any() or not meta.index.is_unique or not meta.GSM.is_unique:
        raise ValueError("Unknown tissue or ambiguous sample")
    pairs = pd.crosstab(meta.donor, meta.condition)
    if pairs.shape[1] != 2 or not pairs.eq(1).all().all():
        raise ValueError("Each patient must contribute one pair")
    frame = pd.read_table(count_file, index_col="gene", keep_default_na=False)
    frame = frame.loc[~frame.index.str.fullmatch(r"\d{1,2}-[A-Za-z]{3}")]
    counts = frame.filter(regex=r"^X\d+[NC]_COUNT$").T
    counts.index = counts.index.str[1:-6]
    if set(counts.index) != set(meta.index):
        raise ValueError("Counts and GEO metadata disagree")
    return counts.loc[meta.index], meta
