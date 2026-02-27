# Project 5: Mass Spectrometry Data Analysis

## Problem Statement

Mass spectrometry (MS) is a cornerstone analytical technique in proteomics. In a
typical workflow, proteins are digested into peptides by a protease (commonly
trypsin), and the resulting peptide masses are measured by a mass spectrometer.
By comparing experimentally observed masses against theoretically predicted masses
from protein databases, scientists can identify which proteins are present in a
sample — a technique called **Peptide Mass Fingerprinting (PMF)**.

This project builds a tool that reads mass spectrum data, identifies peaks,
performs an in-silico tryptic digest of a target protein, and matches experimental
masses to theoretical peptide masses to assess protein identification.

## Background

### Mass Spectrometry in Proteomics

| Step | Description |
|------|-------------|
| 1. Sample prep | Protein is isolated and denatured |
| 2. Digestion | Trypsin cleaves after Lysine (K) and Arginine (R) |
| 3. Ionization | Peptides are ionized (MALDI or ESI) |
| 4. Mass analysis | Ions separated by mass-to-charge ratio (m/z) |
| 5. Detection | Detector records intensity at each m/z value |
| 6. Identification | Experimental masses matched to theoretical database |

### Key Terms

- **m/z**: Mass-to-charge ratio. For singly charged ions, m/z equals the mass.
- **Monoisotopic mass**: Mass using the most abundant isotope of each element.
- **Trypsin**: Serine protease that cleaves C-terminal to Lysine (K) and
  Arginine (R), except when followed by Proline (P).
- **Sequence coverage**: Percentage of the protein sequence covered by matched
  peptides.
- **Mass tolerance**: Acceptable difference (in Da or ppm) between experimental
  and theoretical masses for a match.

### Amino Acid Monoisotopic Masses

Each amino acid contributes a specific mass. The peptide mass equals the sum of
residue masses plus water (H2O = 18.01056 Da) for the intact peptide.

## Solution Approach

1. Read mass spectrum CSV (m/z, intensity)
2. Identify peaks above a noise threshold
3. Read the target protein sequence
4. Perform in-silico tryptic digest (cut after K and R, not before P)
5. Calculate theoretical monoisotopic mass for each peptide
6. Match experimental peaks to theoretical masses within a tolerance
7. Calculate sequence coverage and report results

## Key Concepts

- Mass spectrometry principles (m/z, ionization, detection)
- Peptide mass fingerprinting for protein identification
- Enzymatic digestion rules (trypsin specificity)
- Monoisotopic mass calculation from amino acid composition
- Peak detection and noise filtering
- Mass tolerance matching
- Sequence coverage computation

## Files

```
05_mass_spec_analysis/
├── README.md
├── src/
│   └── mass_spec.py            # Main analysis script
├── data/
│   ├── spectrum.csv            # Sample mass spectrum (m/z, intensity)
│   └── protein_sequence.txt    # Target protein sequence for matching
└── output/                     # Results written here
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 05_mass_spec_analysis` | `cd 05_mass_spec_analysis` |
| `python src\mass_spec.py` | `python3 src/mass_spec.py` |

No external dependencies required — uses only Python 3 standard library.

## Expected Output

- Spectrum summary: total data points, identified peaks
- Protein information: name, length, molecular weight
- List of tryptic peptides with theoretical masses
- Matched peptides: experimental m/z mapped to peptide sequences
- Sequence coverage percentage and coverage map
- Results saved to `output/mass_spec_report.txt`

## Skills Demonstrated

- CSV parsing and data processing
- Signal processing (peak detection with thresholding)
- Protein chemistry (enzymatic digestion, mass calculation)
- Database searching / pattern matching within tolerance
- Sequence coverage mapping and visualization
- Scientific report generation
