# Forest Biomass Model Analysis

Scientific data processing and visualization scripts for evaluating forest biomass and ecosystem model outputs in Taiwan.

## Overview

This repository preserves historical research analysis code for comparing ORCHIDEE ecosystem model experiments with forest inventory observations and examining spatial patterns in vegetation and climate variables.

## Technical highlights

- Multidimensional NetCDF processing with Python, NumPy and Xarray.
- Spatial alignment and masking of model output and forest inventory observations.
- Plant functional type (PFT) filtering and vegetation-fraction-based calculations.
- Analysis of gross primary productivity (GPP), transpiration and water-use efficiency (WUE).
- Interquartile range (IQR) filtering and experiment comparison.
- Scientific figure generation using Matplotlib and NCL.

## Analysis workflow

```mermaid
flowchart TD
 A[ORCHIDEE experiment outputs] --> C[Spatial and vegetation filtering]
 B[Forest inventory and land-cover inputs] --> C
 C --> D[Derived ecosystem metrics]
 D --> E[Experiment comparison and statistical analysis]
 E --> F[Research figures]
```

## Repository structure

| Path | Purpose |
| --- | --- |
| [Output_Scripts/](Output_Scripts/) | Historical Python and NCL scripts for research figures |
| [Fig_2b.py](Output_Scripts/Fig_2b.py) | Climate variables, forest inventory and modeled wood volume comparison |
| [Fig_4.py](Output_Scripts/Fig_4.py) | Ecosystem metrics, experiment comparison and outlier filtering |

## Reproducing the analysis

The original scripts depend on external ORCHIDEE experiment outputs, land-cover maps and forest inventory files that are not included in this repository. Python scripts use NumPy, Xarray, Pandas, Matplotlib and, in some cases, PyShp; NCL scripts require an NCL environment. Some Excel inputs may require an appropriate Excel reader.

Inspect the input paths and expected variable names in the selected script before running it with authorized research data. A pinned environment and end-to-end reproduction procedure have not yet been established.

## Engineering status

Historical research code, retained to document the original analytical approach. Fixed grid dimensions, repeated calculations, missing-value handling and averaging denominators warrant review before reuse. No current automated test suite or reproduction claim is made.

Data and code reuse must respect applicable institutional and third-party permissions. Public availability alone does not establish a reuse license.

## Author

Wade Huang — scientific computing, spatial data analysis and data engineering. See [professional portfolio](https://milespapa.com/) for current engineering projects.
