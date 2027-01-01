"""Six deliberately limited ACMG/AMP teaching rules. Never infer absence from a failed join."""

import pandas as pd

TIERS = ["Pathogenic", "Likely pathogenic", "VUS", "Likely benign", "Benign"]
RARE_AF = 0.001
WEIGHTS = {
    "PVS1": 8,
    "PS1": 4,
    "PM2_Supporting": 1,
    "PP3": 1,
    "BA1": -8,
    "BS1": -4,
    "BS1_Supporting": -1,
}


def tier(points, conflict=False):
    """Keep a single weak benign observation and opposing signals uncertain."""
    if conflict:
        return "VUS"
    if points >= 10:
        return "Pathogenic"
    if points >= 6:
        return "Likely pathogenic"
    if points <= -7:
        return "Benign"
    if points <= -2:
        return "Likely benign"
    return "VUS"


def population_code(row, brca):
    if brca:
        # Only the numeric BRCA1 thresholds, without the complete expert specification.
        if row.max_faf95 >= 0.001:
            return "BA1"
        if row.max_faf95 >= 0.0001:
            return "BS1"
        if row.max_faf95 >= 0.00002:
            return "BS1_Supporting"
    elif row.max_group_af > 0.05:
        return "BA1"
    # Deliberately require a measured zero. A variant-only file rarely permits this.
    if row.an >= 100_000 and row.ac == 0 and row.af == 0:
        return "PM2_Supporting"
    return None


def evaluate(row):
    brca = row.gene == "BRCA1" and row.transcript == "NM_007294.4"
    if row.gnomad_filter != "PASS":
        return [], "No gnomAD match" if pd.isna(row.gnomad_filter) else "Failed gnomAD QC"
    if row.lcr or row.segdup:
        return [], "Low complexity or segmental duplication"
    codes = []
    if pop := population_code(row, brca):
        codes.append(pop)
    if (
        brca
        and row.consequence == "stop_gained"
        and row.loftee == "HC"
        and row.nmd_50bp == "PASS"
        and not row.lof_filter
        and not row.lof_flags
    ):
        codes.append("PVS1")
    if row.consequence == "missense_variant":
        if brca and row.ps1:
            codes.append("PS1")
        elif row.revel >= 0.644:
            codes.append("PP3")
    return codes, "Screened"


def classify(frame):
    decisions = []
    for row in frame.itertuples(index=False):
        codes, status = evaluate(row)
        weights = [WEIGHTS[code] for code in codes]
        conflict = any(w < 0 for w in weights) and any(w > 0 for w in weights)
        points = sum(weights)
        decisions.append(
            dict(
                rare=row.gnomad_filter == "PASS" and 0 < row.af < RARE_AF,
                status=status,
                codes=",".join(codes) or "None",
                points=points,
                conflict=conflict,
                tier=tier(points, conflict),
            )
        )
    return frame.join(pd.DataFrame(decisions, index=frame.index))
