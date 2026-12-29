# RADET - Analysis

This folder contains scripts and notebooks for analyzing the performance of the [RADET model](https://github.com/DRI-RAD/radet-beta).

## Subfolders

- [analysis_R/](analysis_R/) — R scripts for merging flux/OpenET/RADET data and generating daily, monthly, and map figures used in [Kim et al. (2026)](https://doi.org/10.31223/X51B4P).
- [landsat_harmonization/](landsat_harmonization/) — Fit and validate Landsat 7/8 EVI2 and NDMI corrections for RADET LAI.
- [runtime_analysis/](runtime_analysis/) — Python scripts and notebooks for comparing runtimes and Earth Engine Compute Unit (EECU) usage across OpenET models.

## References

Kim, Y., Huntington, J. L., Comini de Andrade, B., Johnson, M. S., Volk, J. M., Majumdar, S., Morton, C., & ReVelle, P. (2026). Thermodynamically constrained surface energy balance using medium-resolution remote sensing for efficient evapotranspiration mapping. *Remote Sensing of Environment*, 344, 115510. https://doi.org/10.1016/j.rse.2026.115510