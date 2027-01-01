"""Render sample findings and a clearly separated BRCA1 teaching appendix."""

from base64 import b64encode
from html import escape

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

from portfolio import BLUE, CORAL, NAVY, TEAL, save, style
from .criteria import RARE_AF, TIERS, WEIGHTS

TIER_COLORS = [CORAL, "#AE5428", BLUE, "#3C888A", TEAL]
MUTED = "#526778"


def _heading(fig, title, subtitle):
    fig.suptitle(title, x=0.012, ha="left", fontsize=16, weight="bold")
    fig.supxlabel(subtitle, x=0.012, ha="left", fontsize=10, color=MUTED)


def _bars(ax, counts, colors):
    """Keep zero categories visible and show the denominator through the axis label."""
    y = np.arange(len(counts))
    bars = ax.barh(y, counts, height=0.56, color=colors)
    ax.set_yticks(y, counts.index)
    ax.bar_label(bars, padding=7, weight="bold")
    ax.set_xlim(0, max(1, counts.max()) * 1.13)
    ax.invert_yaxis()
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
    ax.grid(axis="x", color="#E2E9EE")
    ax.tick_params(length=0, pad=7)
    ax.spines[:].set_visible(False)


def _consequences(sample, path):
    names = {
        "intergenic_region": "Intergenic",
        "downstream_gene_variant": "Downstream of gene",
        "upstream_gene_variant": "Upstream of gene",
        "missense_variant": "Missense",
        "synonymous_variant": "Synonymous",
    }
    counts = sample.consequence.value_counts().rename(index=names)
    fig, ax = plt.subplots(figsize=(8.8, 4.4))
    _bars(
        ax, counts, [TEAL if name in ("Missense", "Synonymous") else NAVY for name in counts.index]
    )
    _heading(
        fig,
        "Where do the chromosome 22 calls fall?",
        f"NA12878   /   First SnpEff consequence for each of {len(sample):,} alleles. "
        "Teal marks coding changes.",
    )
    save(fig, path)


def _frequency(sample, path):
    keep = sample.gnomad_filter.eq("PASS") & sample.af.gt(0)
    af = sample.loc[keep, "af"]
    # Split each decade into two bins, placing the rare cutoff at a bin boundary.
    lower = min(-1, int(np.floor(np.log10(af.min() / RARE_AF)))) if len(af) else -1
    upper = int(np.ceil(np.log10(1 / RARE_AF)))
    edges = RARE_AF * 10 ** np.arange(lower, upper + 0.5, 0.5)
    counts, _ = np.histogram(af, bins=edges)
    fig, ax = plt.subplots(figsize=(8.8, 4.7))
    ax.set_xscale("log")
    left = edges[:-1] * 10**0.04
    right = edges[1:] / 10**0.04
    bars = ax.bar(
        left,
        counts,
        width=right - left,
        align="edge",
        color=np.where(edges[1:] <= RARE_AF, CORAL, TEAL),
    )
    ax.bar_label(bars, labels=[str(n) if n else "" for n in counts], padding=5, weight="bold")
    ax.axvline(RARE_AF, color=NAVY, lw=1.4, ls="--")
    ax.text(
        RARE_AF * 1.13,
        0.89,
        f"Rare cutoff  {RARE_AF:.2%}",
        transform=ax.get_xaxis_transform(),
        weight="bold",
        color=NAVY,
    )
    ax.set_ylim(0, max(1, max(counts)) * 1.19)
    ax.set_xlim(edges[0], edges[-1])
    ax.set_xticks(edges[::2], [f"{v:g}" for v in edges[::2]])
    ax.minorticks_off()
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    ax.grid(axis="y", color="#E2E9EE")
    ax.set(
        xlabel="Global alternate allele frequency in gnomAD genomes (log scale)", ylabel="Alleles"
    )
    _heading(
        fig,
        "How frequent are the chromosome 22 alleles?",
        f"NA12878   /   {int(sample.rare.sum())} below the cutoff among {len(af)} PASS matches "
        "with positive frequency. Each bar spans half a decade.",
    )
    save(fig, path)


def _tiers(sample, path):
    fig, ax = plt.subplots(figsize=(8.8, 4.4))
    counts = sample.tier.value_counts().reindex(TIERS, fill_value=0)
    _bars(ax, counts, TIER_COLORS)
    _heading(
        fig,
        "Chromosome 22 teaching classifications",
        f"NA12878   /   {len(sample):,} alleles. VUS means variant of uncertain significance. "
        "For teaching only.",
    )
    save(fig, path)


def _figure(folder, name, alt):
    encoded = b64encode((folder / "figures" / f"{name}.png").read_bytes()).decode("ascii")
    return f'<img alt="{escape(alt)}" src="data:image/png;base64,{encoded}">'


def _table(frame, caption):
    """Pandas escapes data cells, including strings read from the public archives."""
    table = frame.to_html(index=False, border=0, na_rep="—", float_format=lambda n: f"{n:.6g}")
    return f'<div class="scroll" tabindex="0"><table><caption>{escape(caption)}</caption>' + (
        "<thead>" + table.partition("<thead>")[2] + "</div>"
    )


def _audit(frame, caption):
    alleles = frame.apply(lambda r: f"{int(r.pos):,} {r.ref}→{r.alt}", axis=1)
    table = pd.DataFrame(
        {
            "GRCh38 allele": alleles,
            "Consequence": frame.consequence.str.replace("_", " "),
            "gnomAD": frame.gnomad_filter.fillna("No match"),
            "AF": frame.af,
            "Evidence codes": frame.codes.fillna("None"),
            "Points": frame.points,
            "Teaching tier": frame.tier,
        }
    )
    if frame.chrom.astype(str).eq("17").all():
        table.insert(1, "Transcript change", frame.hgvsc)
        table.insert(2, "ClinVar ID", frame.variation_id)
        table.insert(3, "ClinVar label", frame.clinvar)
    else:
        table.insert(4, "Status", frame.status)
    return _table(table, caption)


def _findings(frame, chromosome):
    positive = frame.loc[frame.tier.isin(["Pathogenic", "Likely pathogenic"])]
    caption = f"Chromosome {chromosome} · Pathogenic and likely pathogenic teaching tiers"
    if positive.empty:
        return (
            f'<p class="empty"><strong>{escape(caption)}</strong><br>'
            "No alleles reached either tier. There are no corresponding evidence codes to list.</p>"
        )
    return _audit(positive, caption)


def _quality(sample):
    matched = sample.gnomad_filter.notna()
    passed = sample.gnomad_filter.eq("PASS")
    rows = {
        "Distinct GRCh38 positions": sample.pos.nunique(),
        "ClinVar matches": sample.variation_id.notna().sum(),
        "gnomAD matches": matched.sum(),
        "Passing gnomAD matches": passed.sum(),
        "Filtered gnomAD matches": (matched & ~passed).sum(),
        "Unmatched in gnomAD": (~matched).sum(),
        "Low complexity or segmental duplication": sample.status.eq(
            "Low complexity or segmental duplication"
        ).sum(),
        "Eligible for scoring": sample.status.eq("Screened").sum(),
        "Opposing evidence codes": sample.conflict.sum(),
    }
    return _table(
        pd.DataFrame(rows.items(), columns=["Check", "Count"]), "Sample quality and coverage"
    )


def _codes(frame, caption):
    counts = frame.codes.str.split(",").explode().value_counts()
    codes = pd.DataFrame(
        [
            {"Evidence": code, "Points": f"{points:+d}", "Alleles": counts.get(code, 0)}
            for code, points in WEIGHTS.items()
        ]
    )
    return _table(codes, caption)


CSS = """
*{box-sizing:border-box}
body{margin:0;background:#f1f5f7;color:#18324b;font:16px/1.6 system-ui,sans-serif}
main{max-width:1040px;margin:2rem auto;background:white;box-shadow:0 4px 40px #18324b12}
header,section,footer{padding:clamp(1.2rem,5vw,3rem)}
header{background:#18324b;color:white;border-top:7px solid #1fb3a6}
header p{margin-bottom:0;color:#e2edf4}
small{font-weight:750;letter-spacing:.11em;text-transform:uppercase;color:#006c67}
header small{color:#91e2da}
h1,h2{font-family:Georgia,serif;font-weight:500;line-height:1.15;margin:.65rem 0 1rem}
h1{font-size:clamp(2.1rem,5vw,3.5rem)} h2{font-size:clamp(1.6rem,4vw,2.3rem)}
p,li{max-width:80ch}
section+section,footer{border-top:1px solid #dce5ea}
.metrics,.pair{display:grid;gap:1.3rem;grid-template-columns:repeat(2,minmax(0,1fr))}
.metrics{grid-template-columns:repeat(4,1fr);margin:1.5rem 0;line-height:1.3}
.metrics div{border-top:2px solid #bedcd9;font-size:.91rem}
.metrics b{display:block;color:#006c67;font-size:2rem;font-variant-numeric:tabular-nums}
.empty{background:#eaf6f4;padding:1rem;border-left:4px solid #087e78;max-width:none}
.scroll{overflow:auto;max-height:32rem;margin-top:1rem}
table{width:100%;border-collapse:collapse;line-height:1.45;font-size:.88rem;font-variant-numeric:tabular-nums}
caption,summary{color:#006c67;text-align:left;font-weight:700;padding:.65rem 0;font-size:1rem}
td,th{padding:.6rem;text-align:left}
th{background:#18324b;color:#fff;position:sticky;top:0}
tr:nth-child(even){background:#f1f5f7}
summary{cursor:pointer} details{margin-top:1.25rem;border-top:1px solid #dce5ea}
details table{white-space:nowrap}
img{display:block;width:100%;max-width:850px;margin:1rem auto}
aside{border-left:4px solid #ac6725;padding-left:1rem}
.appendix{background:#fffaf2;border-top:5px solid #ac6725}
.appendix small{color:#865221}
a{color:#006c67;text-underline-offset:3px}
footer{font-size:.9rem}
@media(max-width:690px){main{margin:0}.metrics{grid-template-columns:1fr 1fr}.pair{grid-template-columns:1fr}}
@media print{body{background:white;font-size:10pt}main{margin:0;box-shadow:none}section,header,footer{padding:1rem}
header,header p,header small,th{background:white;color:#18324b}
.scroll{max-height:none;overflow:visible}details table{white-space:normal;overflow-wrap:anywhere;font-size:7pt}
img,tr,aside,.metrics{break-inside:avoid}.appendix{break-before:page}}
"""


def _appendix(panel):
    counts = panel.tier.value_counts().reindex(TIERS, fill_value=0)
    tier_table = counts.rename_axis("Teaching tier").reset_index(name="Alleles")
    positives = counts["Pathogenic"] + counts["Likely pathogenic"]
    return f"""
    <section class="appendix">
    <small>Separate exercise · Chromosome 17</small>
    <h2>BRCA1 reference panel</h2>
    <aside><strong>These alleles come from public databases.</strong> The sample analysis
    covers chromosome 22 only. No BRCA1 result for NA12878 can be inferred here.</aside>
    <p>These {len(panel):,} distinct single-nucleotide changes occur in both ClinVar and gnomAD
    v4.1 exomes. The panel uses VEP missense and stop-gained annotations for the BRCA1
    MANE Select transcript NM_007294.4. This selection precludes estimating prevalence or
    evaluating classification accuracy against an independent reference.</p>
    <div class="pair">{_table(tier_table, "Panel classifications")}
    {_codes(panel, "Panel evidence · codes can co-occur")}</div>
    <p>Opposing evidence kept {panel.conflict.sum():,} panel alleles in the uncertain tier.
    ClinVar labels are shown separately from the teaching classifications.</p>
    <details><summary>Review all {positives:,} pathogenic or likely pathogenic panel examples</summary>
    {_findings(panel, "17")}</details>
    <details><summary>How the BRCA1 rules differ</summary>
    <p>The maximum gnomAD 95% filtering allele frequency sets the population code.
    In descending order, thresholds of 0.1%, 0.01% and 0.002% trigger BA1, BS1 and
    BS1_Supporting. These are selected thresholds from the
    <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11393667/">ClinGen ENIGMA specifications</a>.
    The exercise omits full disease-specific curation.</p>
    <p>PVS1 requires a high-confidence LOFTEE stop gain that passes the 50-base rule
    and has no LOFTEE filters or flags. PS1 requires another nucleotide change producing
    the same amino acid substitution, with an expert-panel pathogenic designation for
    that other allele. The pair must pass gnomAD filters and each have a maximum
    SpliceAI delta score at most 0.1. PS1 takes precedence over PP3.</p></details>
    </section>"""


def summarize(sample, panel, folder):
    """Save three sample figures and embed them in an offline teaching report."""
    style()
    figures = folder / "figures"
    _consequences(sample, figures / "consequences.png")
    _frequency(sample, figures / "frequency.png")
    _tiers(sample, figures / "tiers.png")
    counts = sample.tier.value_counts().reindex(TIERS, fill_value=0)
    eligible = sample.status.eq("Screened")
    rare = sample.loc[sample.rare]
    allele_summary = ", ".join(f"{n} {tier}" for tier, n in counts.items())
    consequence_summary = ", ".join(
        f"{n} {kind}" for kind, n in sample.consequence.value_counts().items()
    )
    report = f"""<!doctype html>
    <html lang="en"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>NA12878 · Chromosome 22 teaching report</title><style>{CSS}</style></head>
    <body><main>
    <header><small>Variant interpretation &nbsp; / &nbsp; Teaching report</small>
    <h1>Chromosome 22 in NA12878</h1>
    <p>Project 02 · Public reference sample · GRCh38 · 16,570,000–16,610,000</p>
    <p><strong>Educational use only.</strong> This workflow has no diagnostic validation.
    Its results cannot guide care or exclude a condition.</p></header>
    <section><small>01 &nbsp; Sample findings</small><h2>Which alleles reached the top two tiers?</h2>
    <div class="metrics"><div><b>{len(sample)}</b>Alleles</div>
    <div><b>{counts["Pathogenic"]}</b>Pathogenic</div>
    <div><b>{counts["Likely pathogenic"]}</b>Likely pathogenic</div>
    <div><b>{counts["VUS"]}</b>Uncertain</div></div>
    {_findings(sample, "22")}
    <p>Only {eligible.sum()} of {len(sample)} alleles passed the evidence screen.
    The other {(~eligible).sum()} received no codes and defaulted to VUS
    (variant of uncertain significance). That distinction matters when reading the distribution.</p>
    {_figure(folder, "tiers", allele_summary)}
    </section>
    <section><small>02 &nbsp; Annotation and frequency</small><h2>What did the screen measure?</h2>
    <p>Each split alternate allele counts once. The first SnpEff annotation supplies its
    consequence, so the plot does not capture every possible transcript effect.</p>
    {_figure(folder, "consequences", consequence_summary)}
    <p>The frequency screen counts alleles with a positive global alternate allele
    frequency (AF) below {RARE_AF:.1%} in passing gnomAD v4.1 genome records.
    The chart includes difficult regions so you can see the effect of the subsequent quality checks.</p>
    {_figure(folder, "frequency", f"{len(rare)} passing alleles below {RARE_AF:.1%} global AF")}
    <p>Rarity alone earns no points. Of {len(rare)} rare alleles,
    {rare.status.eq("Screened").sum()} cleared the region and quality checks.</p>
    {_audit(rare, "Rare chromosome 22 alleles") if len(rare) else ""}
    </section>
    <section><small>03 &nbsp; Evidence audit</small><h2>From an allele to a decision</h2>
    <p>Each GRCh38 lookup requires an exact chromosome, position, reference and alternate
    allele match. A missing match supplies no evidence. ClinVar labels from the
    21 December 2025 archive are annotations and never directly set the tier.</p>
    <div class="pair">{_quality(sample)}{_codes(sample, "Sample evidence by code")}</div>
    <details><summary>Inspect all {len(sample)} chromosome 22 decisions</summary>
    {_audit(sample, "Sample audit · a dash means unavailable")}</details>
    <h3>How the teaching rules work</h3>
    <ol><li>Require a passing gnomAD match outside low-complexity and segmental
    duplication regions. Keep all failed checks in the audit.</li>
    <li>For chromosome 22, assign BA1 if any of five ancestry groups has AF above 5%
    with at least 2,000 observed alleles. PM2_Supporting requires a measured zero
    with at least 100,000 observed alleles. PP3 uses a missense REVEL score of
    at least 0.644. The BRCA1 exercise below adds gene-specific rules.</li>
    <li>Add the listed points. Scores of 10 or higher are pathogenic, 6 to 9 likely
    pathogenic, −1 to 5 uncertain, −6 to −2 likely benign and −7 or lower benign.
    Opposing codes always yield VUS.</li></ol>
    <p>This simplified scoring exercise lacks clinical context, family segregation,
    independent technical confirmation and expert review. A limited window cannot
    establish genome-wide risk.</p></section>
    {_appendix(panel)}
    <footer><strong>Further reading</strong> &nbsp;
    <a href="https://pubmed.ncbi.nlm.nih.gov/25741868/">ACMG/AMP framework</a> ·
    <a href="https://pubmed.ncbi.nlm.nih.gov/32720330/">Point-based interpretation</a> ·
    <a href="https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/">ClinVar review status</a>
    </footer></main></body></html>"""
    (folder / "clinical_report.html").write_text(
        "\n".join(line.rstrip() for line in report.splitlines()) + "\n", encoding="utf-8"
    )
