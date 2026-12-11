# Temporal 2D and 3D phenotyping of maize

This repository contains the downstream analysis and figure-generation code for the 2024 maize greenhouse experiment at the University of Nebraska–Lincoln Greenhouse Innovation Center. It uses the study's per-image measurements, reconstruction metrics, skeleton traits, and field and harvest tables.

## Run the analysis

From the repository root, create a Python 3.12 environment:

```sh
python -m venv .venv
```

Activate it with `source .venv/bin/activate` on macOS/Linux or `.venv\Scripts\Activate.ps1` in PowerShell, then run:

```sh
python -m pip install -r requirements.txt
python analysis.py --data-dir data --output-dir results
```

To regenerate selected figures:

```sh
python analysis.py --data-dir data --output-dir results --figures 3 5 7
```

Plots are standalone SVG panels. The default renderer does not require LaTeX. Add `--usetex` to use the manuscript's LaTeX font setup if a local TeX installation with the required Times fonts is available. The script also writes CSVs containing analysis records, plot values, and matched observations and a `summary.json` with counts and correlation coefficients.

## Input files

Place the input files from the study alongside each other in the chosen data directory. Study data are distributed separately from this code. The input names below match the original analysis files.

| Input file | Contents | Figures |
| --- | --- | --- |
| `rembghwx.csv` | Image index with `rel_path` and mask coordinates including `highest_y` | 2, 4–7 |
| `prednGIC20.prediction.csv` | Per-view leaf-count predictions, columns `fn` and `lc` | 2B |
| `anthesis.csv` | Greenhouse anthesis dates by genotype and replicate | 3 |
| `fieldanthesis.csv` | Field days to pollen by genotype and replicate | 3B |
| `voxel_statisticsx.csv` | Reconstruction session identifiers, total and surface voxels, projected area | 4–5 |
| `reconstructederror.txt` | Alternating reconstruction identifiers and Dice scores | 4–7 |
| `genotype20GICdryweight.xlsx` | Stem, leaf, and cob dry mass by genotype and replicate | 5 |
| `plants.txt` | Ordered session identifiers for the skeleton data | 6–7 |
| `20ic/angles.txt` | Tab-separated leaf height, inclination, and azimuth triplets in the same row order as `plants.txt` | 6–7 |
| `fieldleafangel.csv` | Field leaf angle by genotype and field replicate; input name retains the original spelling | 7C–D |

The code regenerates the quantitative panels in Figures 2A–B, 3A–B, 4A–C, 5A–C, 6A–C, and 7C–D. The original image montages and 3D examples (Figures 1, 2C, and 7A–B) are assembled from separate assets. Upstream image segmentation, leaf detection, voxel carving, and skeleton extraction produce the input files listed above.

## Analysis conventions and checks

- DAP is counted from July 15, 2024. Unique dates and unique plant-days are counted separately. A plant-day is one genotype–replicate–date combination.
- Reconstructions with Dice scores below 0.70 are excluded. The reported voxel plant-day count after QC also requires a numeric total voxel count.
- Greenhouse anthesis dates outside the trial year are treated as missing. The field and greenhouse plots use genotype means.
- Figure 5B–C uses each plant's maximum quality-filtered total voxel count, paired with its measured dry mass. The output table records the peak's date and DAP. Each point represents a plant. The biomass exclusions used in the original analysis are encoded in `load_biomass`.
- Figure 6C uses the median of up to four valid adjacent azimuth differences at 22 DAP. The 67 observations agree with the assembled manuscript figure. Figure 6 retains the original image join for the plotted cohort.
- Figure 7 uses the last four available leaf inclination angles per reconstruction, averaged across greenhouse replicates by genotype and date and paired with field genotype averages. Figure 7C includes dates with at least three paired genotypes. Figure 7D shows 47 DAP.
- The revised greenhouse–field comparisons reconcile genotype aliases, including `F196` (greenhouse) to `W22` and `Va59` to `VA59`.

Expected results with the study inputs:

| Result | Expected value |
| --- | --- |
| Distinct imaging dates | 53 |
| Raw voxel plant-days | 4,077 |
| Matched plant-days with valid total voxel count after QC | 3,156 |
| Figure 3B | 18 paired genotypes, Pearson r = 0.918751 |
| Figure 5B | 72 paired plants, Pearson r = 0.714462 |
| Figure 5C | 72 paired plants, Pearson r = 0.817806 |
| Figure 7C | 32 dates, daily Pearson r from −0.187884 to 0.842234 |
| Figure 7D | 13 paired genotypes at 47 DAP, Pearson r = 0.842234 |

## Code availability statement

After publishing this repository, use a link to a tagged release or commit in the manuscript:

> The code used to analyze the processed phenotyping data and generate the quantitative figures is available at [repository or archived release URL].
