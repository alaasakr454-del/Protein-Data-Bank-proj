# Protein-Data-Bank-proj
# PDB Amino Acid Analyzer

A Python command-line tool that downloads protein structures from the [RCSB Protein Data Bank](https://www.rcsb.org/), keeps those solved by X-ray diffraction, and analyzes their amino acid composition and the distance between their first and last alpha carbons.

## Features

- Takes one or more 4-character PDB IDs and checks their format
- Downloads each structure from RCSB, skipping files already in the folder
- Keeps only X-ray diffraction structures that report a resolution
- Counts amino acids across all selected structures, using one alpha carbon (CA) atom per residue
- Reports frequencies and percentages, sorted from most to least common, with bar charts
- Calculates the distance between the first and last CA atom of each file, then the minimum, maximum, median, mean and standard deviation across files

## Installation

Requires Python 3.

```bash
pip install -r requirements.txt
```

## Usage

```bash
python pdb_analysis.py
```

Enter PDB IDs separated by spaces, then choose an analysis:

| Option | Analysis |
|---|---|
| 1 | All amino acids |
| 2 | Totals per category |
| 3 | Amino acids within one category |
| 4 | One specific amino acid |

For option 3, type the category exactly as shown: `Polar AA`, `NonPolar AA`, `Positive AA` or `Negative AA`. For option 4, type an uppercase one-letter code, such as `L`.

The distance statistics are shown after every option.

### Amino acid categories

| Category | Amino acids |
|---|---|
| Polar | N, C, Q, S, T, Y |
| Nonpolar | A, I, L, M, F, P, W, V, G |
| Positive | R, H, K |
| Negative | D, E |

## Example

Structures `2XHE` and `1A8O`, option 2 (percentages rounded):

```text
Category    Frequency   Percentage
NonPolar    371         43.54
Polar       227         26.64
Positive    131         15.38
Negative    123         14.44

Minimum distance:    22.77
Maximum distance:    42.57
Median distance:     32.67
Mean distance:       32.67
Standard deviation:   9.90
```

Distances are in ångströms (Å).

## How it works

1. **Validate** the IDs: 4 alphanumeric characters.
2. **Download** each PDB file from RCSB.
3. **Filter** using the `EXPDTA` and `REMARK   2 RESOLUTION.` records.
4. **Count** residues from the CA lines of the `ATOM` records.
5. **Measure** the Euclidean distance between the first and last CA atom.
6. **Display** the results as text and Matplotlib charts.

## Limitations

- The selected structures must together contain all 20 standard amino acids; otherwise the program stops with a `KeyError`.
- Modified residues stored as `HETATM`, such as selenomethionine (MSE), are not counted.
- In files with several chains, the first and last CA atoms can belong to different chains.
- The X-ray filter is not applied to files already in the folder.

## Built with

Python, NumPy, Matplotlib and Requests. Structure data comes from the RCSB Protein Data Bank.
