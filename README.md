# How Training Endpoints and the Aggregation of Calibration Errors Affect Protein Distogram Evaluation

Rui Duan · College of Chemistry, Beijing Normal University

This repository contains the processed data, model weights and code for the study. The primary analysis compares epochs 20 and 40 on 300 independent holdout chains. The exploratory analysis uses 512 chains (FHS-512). Start with the [reproduction guide](validation/README.md) for expected results, hardware requirements and limits. To look up a field, open [the searchable index](validation/review/START_HERE.html) locally after extraction.

## Recalculate the results

From the repository root, use Python 3.12 in a fresh environment with assertions enabled.

```sh
python -m pip install -r requirements.txt
python -B -X utf8 validation/reproduce.py --figures
```

The last line should begin with `PASS: current study`. Omit `--figures` to skip rendering. The program checks the recorded scores, resamples the comparisons and relates them to the tables and figures. It writes three main and seven supplementary figures as PDF and SVG files to `validation/review/S4/rendered/`. It needs no network connection after dependency installation.

For each chain, subtract the native-input loss from the constant-input loss at each endpoint. Subtract the epoch-20 gap from the epoch-40 gap. In the 300-chain holdout, the mean change for Pair-track trained on 1,024 chains is **−0.03789 nats** across the three seeds. In 150 chains the gap increased and in 150 it decreased. The decreases were larger on average.

## Files shared with the journal

| Article material | Location | Contents |
| --- | --- | --- |
| S1 and S2 | [S1](validation/review/S1/README.md) and [S2](validation/review/S2/README.md) | Paired exploratory analyses and source records for the controls |
| S3 | [Statistical records](validation/review/S3/README.md) | Sample membership, losses, confidence intervals and calibration |
| S4 | [Figures and tables](validation/review/S4/README.md) | Inputs, rendering scripts and notes on 51 table panels |
| S5 | [Models and data](validation/S5/README.md) | Sequences, coordinates, screening records, training and scoring scripts, and 36 model states |

The journal's two inner archives unpack to [review](validation/review/) and [S5](validation/S5/) under a shared parent directory. The repository adds a [cross-check script](validation/reproduce.py). Each shared directory includes its own SHA-256 inventory. Use a complete checkout, including the attributes file, to preserve exact file bytes.

## What the checks establish

The statistical checks use saved scores. The optional [scoring procedure](validation/README.md#score-from-model-weights) regenerates Pair-track predictions from 24 checkpoints. Base estimates are checked against archived band losses. The other 12 checkpoints document the Base comparisons. A CPU run can exceed the numerical tolerance against the GPU reference. The package supports replay of selection from recorded hits, without the original search databases or every pairwise prediction. See the guide for limits on historical figures and retraining.

The data and code needed for these checks are in this repository. The S1 audit records retain original archive paths as provenance identifiers. They are not runtime dependencies. Use S4 for the figures and tables as numbered in the manuscript.

## Citation and reuse

Use [CITATION.cff](CITATION.cff) and identify the revision you used. The [MIT license](LICENSE) covers code. [CC BY 4.0](LICENSE-DATA) covers data, tables, figures and weights. Credit the Protein Data Bank and the original structure authors when using derived coordinates.
