# StromaRank

StromaRank compares two senescence-related tumor expression panels, one developed with stromal filtering (P) and one without (U). Each has 20 genes and the panels share three. Use the same samples for both panels. Each comparison answers a separate question.

| Available data | Command | Read first | Study example |
| --- | --- | --- | --- |
| Paired epithelial and stromal samples | `tissue` | `tissue.tsv` and `tissue_pairs.tsv` | Change in the epithelial minus stromal contrast, Fig. 4c |
| A bulk tumor cohort with survival follow-up | `cohort` | `movement_summary.tsv` and `pairs.tsv` | Patient movement, Fig. 5a,b, and scores alone, Fig. 6b,c |

You can run either comparison independently. Both use the supplied coefficients. The program checks coverage before scoring and does not select genes or refit panels.

## Install and cite

Download the [version 1.0.1 archive](https://doi.org/10.5281/zenodo.25492745) for the source, sample inputs and prebuilt wheel. Cite FengGao Lab contributors. StromaRank (version 1.0.1). Zenodo. [doi:10.5281/zenodo.25492745](https://doi.org/10.5281/zenodo.25492745). The code is available under the [Apache License 2.0](LICENSE).

To install directly from the tagged [GitHub repository](https://github.com/fenggaolab/stromarank) with Python 3.10 or later, run

```sh
python -m pip install "https://github.com/fenggaolab/stromarank/archive/refs/tags/v1.0.1.zip"
```

## Run the two examples

Unpack the source archive and open the directory containing this README. In a clean environment, install from the local source and run the commands below. Skip the installation step if you already installed this version. Both examples use synthetic data. Choose new output directories each time.

```sh
python -m pip install .
stromarank --version
stromarank tissue --matrix examples/input/tissue.tsv --metadata examples/input/tissue_metadata.tsv --scale gene-counts --out demo_tissue
stromarank cohort --matrix examples/input/cohort.tsv --metadata examples/input/cohort_metadata.tsv --scale normalized --out demo_cohort
```

With NumPy and pandas already available, you can run from source without installation. Replace `stromarank` with `python -m stromarank` in the two commands above. The package includes the parameter files. No online service is required to calculate scores.

**Read the tissue example.** In `demo_tissue/tissue.tsv`, the row `panel_shift` has one positive shift among three pairs. For each person, subtract the stromal score from the epithelial score under each panel, then subtract the U contrast from the P contrast. A positive shift means the contrast is larger under P. It can still be negative under both panels. Use the individual rows of `tissue_pairs.tsv` to distinguish these cases. The reported median is the median of the individual shifts.

**Read the cohort example.** The program uses all eight measured patients to standardize expression. Seven are eligible for the comparison. Of 12 comparable pairs, four are ranked in opposite orders. These counts describe disagreement. To see how the opposing orders affect survival concordance, read `Ponly`, `Uonly` and `D1` together. In this synthetic example, U agrees with the earlier death in all four discordant pairs. The sign of the concordance difference is specific to this example.

The expected outputs are in `examples/tissue` and `examples/cohort`. The examples demonstrate arithmetic and file formats. They have no biological interpretation.

## Prepare the expression matrix

Provide a tab-separated file with genes in rows, one column per sample and `Gene` as the first column header. Use unique, unambiguous human gene symbols. Supply all 37 distinct panel genes and finite numeric entries. Resolve probes and aliases upstream. Preserve sample identifiers, including leading zeros, and sufficient numerical precision to avoid changing tied ranks. Each metadata file must have exactly one row per matrix column.

### Paired tissue

Include the columns `sample`, `patient` and `compartment`. Each patient needs one sample labeled `epithelial` and one labeled `stroma`. Use `--scale normalized` for normalized expression or `--scale gene-counts` for nonnegative integer counts. Cover at least 90% of the common 16,943-gene ranking background in addition to complete panel coverage. A matrix of the panel genes alone is insufficient for this mode.

StromaRank restricts expression to the common background before ranking within each sample, then applies the shared calibration. The scores quantify expression contrasts. They do not estimate senescent-cell abundance or identify the cellular source of a bulk score.

### Cohort

Use normalized, comparable expression across the entire assay population, with `--scale normalized`. Resolve technical replicates before scoring and include exactly one sample per patient. Keep the measured patients who do not meet the clinical criteria in the matrix. Indicate their status in the metadata instead of deleting them.

| Field | Value |
| --- | --- |
| `sample` | Unique sample identifier matching a matrix column |
| `patient` | Unique patient identifier |
| `eligible` | 1 for inclusion in the clinical comparison or 0 otherwise |
| `time` | For eligible patients, positive follow-up in years from the study origin, without truncation at five years |
| `event` | For eligible patients, 1 for death from any cause and 0 for censoring |

Cohort scores use each gene’s mean and sample standard deviation across all measured patients. Percentiles and concordance use the eligible patients. The scoring scales differ between the two commands. Compare P and U within the same mode.

| Field or file | Interpretation |
| --- | --- |
| `movement.tsv` | The patient’s two percentile positions on a 0–1 scale, their signed difference P minus U and its absolute value. Multiply by 100 for percentile points. |
| `movement_summary.tsv` | Quartiles and mean of absolute movement |
| `pairs.tsv` | One aggregate row. Each death by five years is paired with patients followed strictly beyond that time. |
| `den`, `strict_reversals`, `reverse` | Number of comparable pairs, number ranked in opposite orders and their fraction among all comparable pairs |
| `Ponly`, `Uonly` | Opposite orders in which P or U, respectively, assigns higher risk to the patient who died earlier |
| `halfP`, `halfU`, `bothTie` | A half-point advantage for P or U, or tied scores under both panels |
| `P`, `U`, `D1` in `pairs.tsv` | Concordance of each score and the difference C(P) − C(U) over the same pairs |
| `Pwin` | Fraction of strictly discordant pairs favoring P, undefined when there are no such pairs |

A correctly ordered pair earns one point and a tie earns half a point. Patient pairs share individuals. The commands report descriptive estimates. The study uses separate scripts for patient resampling, confidence intervals and models incorporating clinical variables.

## Reproducibility

Both commands write `coverage.tsv`, `scores.tsv` and `run.json`. The last file records software versions and checksums for code, input, parameters and output tables. An existing output directory, incomplete required coverage, constant panel gene, invalid identifier, incomplete tissue pair or lack of comparable patients prevents a comparison. Keep files with patient identifiers in an approved private workspace.

Run the tests from this directory with `python tests/test_stromarank.py`. Python users can call either comparison directly.

```python
from pathlib import Path
import stromarank as sr

folder = Path("examples/input")
cohort = sr.cohort(sr.read_expression(folder / "cohort.tsv"),
                   sr.read_tsv(folder / "cohort_metadata.tsv"), scale="normalized")
tissue = sr.tissue(sr.read_expression(folder / "tissue.tsv"),
                   sr.read_tsv(folder / "tissue_metadata.tsv"), scale="gene-counts")
print(cohort["pairs"][["den", "strict_reversals", "D1"]])
print(tissue["tissue"])
```

The [parameter index](provenance/PROVENANCE.tsv) links each file to Supplementary Data 6. Both modes use 6b. Tissue scores use the common domain and calibration in 6i,j. Tables 6g,h are retained for integrity checks on the original single-panel reference. The [measurement definitions](provenance/SCOPE.md) specify the two comparisons.

For the study results see the supplementary archive, including `code/replay_stromarank.py`, `provenance/cohort_replay.tsv` and `provenance/tissue_replay.tsv`. Those comparisons check agreement with the study calculations on existing records. The example inputs supplied here are synthetic.
