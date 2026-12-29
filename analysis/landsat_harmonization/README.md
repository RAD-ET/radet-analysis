# Landsat harmonization for RADET

This analysis follows [Jensen et al.](https://doi.org/10.1088/1748-9326/aec6b3)
and uses their [paired Landsat 7/8 observations](https://doi.org/10.5281/zenodo.22033662).
We fitted separate cubic regressions for **EVI2 and NDMI** for RADET. The
published equations do not include these two indices.

The [RADET implementation](https://github.com/RAD-ET/radet-gee/blob/6814289ab6f34ed4e2bc096dfc939c5d77ceadff/radet/landsat.py)
uses the ETM+ → OLI fits for LAI. This preserves the OLI-era ET estimates
used in the Great Basin water balance analysis and the spatial patterns
reviewed during model development. Applying the Landsat 7 fits to Landsat
4/5 TM assumes similar index responses. The paired data only test Landsat 7/8.

## Held-out results

Each cell gives **LAI bias / RMSE** relative to LAI computed from the paired
OLI observation. These statistics measure agreement between sensors.
They do not establish accuracy against field measurements of LAI or ET.

| Sample | Pairs | Uncorrected | Band correction | Direct index correction with NDMI limits |
| --- | ---: | ---: | ---: | ---: |
| CONUS | 1,406,804 | −0.1407 / 0.3154 | −0.0058 / 0.2779 | −0.0068 / 0.2736 |
| Nevada shrubland | 39,018 | −0.0690 / 0.0884 | +0.0574 / 0.0792 | +0.0078 / 0.0522 |

Direct correction reduced the positive LAI bias from band correction in
Nevada shrubland. Across CONUS it slightly improved RMSE, while band
correction gave a slightly smaller absolute mean bias.

RADET retains native reflectance for Liang (2001) broadband albedo. Mean
OLI minus ETM+ albedo was +0.00175 across CONUS, with an RMSE of 0.02407.
The small mean difference can mask larger differences for individual pairs.

## Reproduce the results

Download **SR_Landsatsamples_Covariates.parquet** from
[Zenodo record 22033662](https://zenodo.org/records/22033662). Keep the
original file outside version control. From this directory, use a clean
Python environment with Python 3.12 or newer and run

```sh
python -m pip install -r requirements.txt
python validate_indices.py /path/to/SR_Landsatsamples_Covariates.parquet
```

The command verifies the release checksum and sample sizes, calls
[fit_indices.py](fit_indices.py), and overwrites three small result tables.
It runs locally without Earth Engine credentials. Floating-point results
may differ slightly across platforms.

- [coefficients.csv](results/coefficients.csv) contains both directions, training ranges and coefficients.
- [validation.csv](results/validation.csv) reports count, bias, RMSE and MAE by method and group.
- [ndmi_clamp.csv](results/ndmi_clamp.csv) counts observations outside the limits and changes after scaling.

## Methods

Use the supplied Collection 2 surface reflectances and retain observations
with nonmissing NLCD and Level I ecoregion labels. Use the supplied split
without resampling. Training uses `split < 0.7` (3,286,393 pairs) and
validation uses `split >= 0.7` (1,406,804 pairs). The data represent
the CONUS growing season. Use caution outside this domain.

Fit ordinary least squares independently for each direction using
`y = b0 + b1*x + b2*x² + b3*x³`. The first sensor in the direction
supplies x and the second supplies y. Errors are prediction minus target.
Index metrics use raw index units before the final LAI preprocessing.

```text
EVI2 = 2.5 * (NIR - red) / (NIR + 2.4 * red + 1)
NDMI = (NIR - SWIR1) / (NIR + SWIR1)
NDMI_scaled = clip((NDMI + 0.3) / 0.3, 0, 1)
LAI = clip(NDMI_scaled * (2.92 * sqrt(clip(EVI2, 0, 1.25)) - 0.43)², 0, 8)
```

| Method | Procedure |
| --- | --- |
| `raw` | Compute both indices from native reflectance. |
| `band_cubic` | Refit red, NIR and SWIR1 cubics on the same training pairs, then compute indices. Above each training maximum M, use x × f(M)/M to avoid cubic extrapolation. |
| `index_cubic` | Apply the fitted polynomials directly to the raw indices. |
| `index_cubic_clamped` | Limit raw NDMI to the increasing interval of its cubic before applying the direct correction. |

The NDMI limits are the two roots of the derivative rounded to six decimal
places. For ETM+ → OLI the interval is **[−0.584686, 0.727728]**. No validation
pair fell below it and 2,182 exceeded it. All 2,182 already reached the
scaled maximum of 1, so limiting NDMI left scaled NDMI and LAI unchanged.
For the experimental reverse fit, limiting NDMI changed LAI in 255 pairs.

Validation groups use NLCD codes 52 (shrub), 31 (barren), 41–43 (forest),
43 (mixed forest), and 82 (cultivated crops). The NV subsets also require
`state_abbr = 'NV'`. Groups overlap and should not be summed.
