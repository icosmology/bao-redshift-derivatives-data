# Redshift derivatives of the BAO distances from DESI DR1

G.-B. Zhao, *Measuring the redshift derivatives of cosmic distances using baryon acoustic oscillations* (https://arxiv.org/abs/2612.40422).

**Version 2 · 22 December 2026 · Prepublication data.** The covariance integrals use the observer as the origin for the pair line of sight. Both distance bases below come from the same posterior draws.

## Which file should I use?

To reproduce the cosmological analysis, use the **reference** files. For an analysis in the isotropic and Alcock–Paczyński variables of Table I, use the **alternative** files. Choose one file per fit. The joint file already includes the distances.

| Basis | Distances and slopes (20 entries) | Distances alone (10 entries) |
| --- | --- | --- |
| Reference, native | [desi_dr1_bao_derivatives.json](desi_dr1_bao_derivatives.json) | [desi_dr1_bao_distances.json](desi_dr1_bao_distances.json) |
| Alternative, vf | [desi_dr1_bao_derivatives_dv_fap.json](desi_dr1_bao_derivatives_dv_fap.json) | [desi_dr1_bao_distances_dv_fap.json](desi_dr1_bao_distances_dv_fap.json) |

- LRG1, LRG2, LRG3+ELG1 and ELG2 have four entries each in the joint file. The reference basis uses M, H, M′ and H′, with M = D_M/r_d and H = D_H/r_d. Here H denotes the radial distance in sound-horizon units.
- The alternative basis uses V, F, V′ and F′, with V = D_V/r_d = (z M² H)^(1/3) and F = F_AP = D_M/D_H.
- BGS and QSO have only V and V′ in both joint files. Their isotropic fits do not determine F or F′.
- The JSON files cover the six galaxy and quasar samples. The independent DR1 Lyman-alpha measurement enters the paper's cosmological fits separately. Set `lya=True` in the example to include it once.

## Redshift conventions

A prime is a derivative per unit redshift. Evaluate distances and F at `z_eff` and derivatives at `z_pivot`. For each anisotropic draw, transport the fitted dilations to the pivot with α(z_pivot) = α(z_eff) + (z_pivot − z_eff) α′ and evaluate the fiducial distances there. The transformation then uses

    V′ = V (1/z + 2 M′/M + H′/H) / 3
    F′ = F (M′/M − H′/H)

Every quantity on the right is evaluated at the pivot. Substituting distances from the effective redshift or transforming the printed medians will generally give different results. For a model with rapid evolution across a bin, use the redshift window in the Letter in place of the pivot approximation.

## Matrices and tables

In each JSON file, `combined.order` names the rows and columns of `combined.cov` and `combined.corr`. The arrays `combined.mean` and `combined.z` follow that exact order. Each block under `samples` includes its redshift range, effective and pivot redshifts, pair-redshift mean and variance, parameter names and number of draws used. Cross-sample covariances are set to zero by assumption, including for overlapping samples. All within-sample distance–slope covariances are retained.

| Files | Meaning |
| --- | --- |
| `table_I.csv`, `table_S4_native.csv` | Table I and Table S4 before rounding. Empty fields indicate unavailable measurements. Fiducial columns give model predictions. |
| `native_cov.csv`, `native_corr.csv` | Reference joint matrices, 20 × 20. |
| `vf_cov.csv`, `vf_corr.csv` | Alternative joint matrices, 20 × 20. |
| `desi_dr1_bao_all_observables.json`, `all_cov.csv`, `all_corr.csv` | Untrimmed results, 36 entries, including correlations across the two bases. **For descriptive use only.** These observables are redundant. Do not invert the matrix or fit them together. |

The tables use all 10,000 draws per sample. They report medians, half-widths of the central 68.27% intervals and Pearson correlations. The JSON file for all observables also lists `median`, `half_width_68` and `fiducial` in each sample block.

The four likelihood files use the arithmetic mean and sample covariance (N − 1 denominator) after a tail cut. Per sample, keep draws within twice the 84th–16th percentile span of the median in every fitted reference component. Apply the identical mask to the alternative basis. For distances alone the mask uses only the distance components, so use the dedicated distance-only file. The transformation is nonlinear. Fitting a Gaussian in each basis produces slightly different likelihoods. At fixed priors and Lyman-alpha data, the gain in inverse 95% area in the flat (w0, wa) analysis is 50% for the reference and 53% for the alternative.

## Evaluate a model

Run `python example_likelihood.py` with NumPy installed. The script evaluates a matter, curvature and dark energy model with w(a) = w0 + wa (1 − a), neglecting radiation. It uses h r_d in Mpc. For example,

```python
from example_likelihood import read_data, chi2

data = read_data("native", derivatives=True)
print(chi2(data, Om=0.3152, h_rd=99.0843834, lya=True))
```

For the default flat ΛCDM model, the six-sample reference χ² is 21.393615 for distances and 38.045521 for the joint vector. The alternative values are 20.559226 and 35.687761. Each value is the quadratic form at one fixed model. The χ² increments in Table I refer to correlation-function fits.

## Acknowledgment

This work uses the public DESI DR1 large-scale structure catalogs (v1.5), correlation functions and covariances. The redshift derivatives are measured in this work. See the [DESI data acknowledgments](https://data.desi.lbl.gov/doc/acknowledgments/).
