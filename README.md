# western-blot-densitometry-python

Western blot densitometry in Python: band quantification with local background subtraction, loading-control normalization, fold change and statistics, validated against a known simulated ground truth.

## What this project does

This is a small, self-contained project that reproduces the logic of a routine Western blot readout, the same steps a bench scientist would follow in ImageJ, as reproducible code:

1. Simulate a blot image with a target protein and a loading control for three conditions (Control, Treatment A, Treatment B), three biological replicates each.
2. Define a region of interest (ROI) for every lane and band.
3. Measure the integrated density of each band and subtract the local background, estimated from the rows flanking the band.
4. Normalize each target band to its lane's loading control.
5. Express the result as fold change versus the control condition, and test the differences with one-way ANOVA and t-tests against control.

## Simulated data and validation

The blot image is simulated and declared as such. The true relative protein levels are known (Control 1.00, Treatment A 0.45, Treatment B 1.80), with per-replicate biological variability added during simulation. The quantification recovers fold changes of 0.50 for Treatment A and 1.68 for Treatment B, within about 11% and 7% of the simulated truth, and both differences are statistically significant (ANOVA p = 3.0e-05). The gap between recovered and true values comes from the simulated replicate variability, exactly as it would with real replicates.

## Results

- `results/blot_with_rois.png`: the simulated blot with the densitometry ROIs.
- `results/lane_profiles.png`: intensity profiles along one lane per condition.
- `results/fold_change.png`: normalized fold change per condition, with individual replicates and the simulated truth marked.
- `results/densitometry_results.csv`: per-lane integrated densities, normalized ratios and fold changes.
- `results/statistics.csv`: ANOVA and pairwise comparisons against control.

![Fold change](results/fold_change.png)

## How to run

```bash
pip install -r requirements.txt
python western_blot_densitometry.py
```

The script regenerates the simulated image, the quantification, the statistics and all figures in `results/`.

## About

Part of my GitHub portfolio, where I turn familiar bench readouts into reproducible code. Related projects: [qpcr-analysis-python](https://github.com/Naara258/qpcr-analysis-python) and [flow-cytometry-python](https://github.com/Naara258/flow-cytometry-python).
