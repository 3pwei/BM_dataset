# Forest Biomass Model Analysis

Scientific computing utilities for evaluating forest ecosystem model outputs, derived from historical ORCHIDEE research analysis in Taiwan.

## Technical highlights

- Coordinate-aware NetCDF aggregation with Xarray.
- Vectorized PFT normalization and water-use efficiency calculations.
- Grid-based forest inventory mapping and shared observation/model masks.
- Finite-value statistics, IQR filtering, bias, RMSE and R².
- Configurable wind-speed exceedance frequency.
- Reproducible synthetic model evaluation figure and numerical tests.

```mermaid
flowchart TD
 A[Model outputs] --> C[Coordinate and variable validation]
 B[Inventory and land-cover inputs] --> D[Grid mapping and shared masks]
 C --> D
 D --> E[Derived ecosystem metrics]
 E --> F[Paired model evaluation]
 F --> G[Figures and summary]
```

## Quick start

Python 3.10 or later:

```bash
python -m pip install -e ".[test]"
python -m pytest
python examples/demo.py
python benchmarks/compare.py
```

The demo writes demo_output/model_evaluation.png and metrics.json using synthetic values only. No external research data or credentials are needed.

```python
from forest_analysis import evaluate_model

scores = evaluate_model([100, 200, 300], [110, 190, 305])
print(scores)
```

## Repository layout

| Path | Purpose |
| --- | --- |
| [src/forest_analysis/](src/forest_analysis/) | Modern numerical, spatial and I/O utilities |
| [tests/](tests/) | Numerical and synthetic NetCDF tests |
| [examples/demo.py](examples/demo.py) | Synthetic model evaluation |
| [benchmarks/compare.py](benchmarks/compare.py) | Threshold frequency microbenchmark |
| [Output_Scripts/](Output_Scripts/) | All 14 original Python and NCL figure scripts |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) | Design and historical behavior differences |
| [docs/ALGORITHMS.md](docs/ALGORITHMS.md) | Numerical definitions and assumptions |
| [docs/DATA_SOURCES.md](docs/DATA_SOURCES.md) | Research data requirements and permissions |
| [docs/BENCHMARKS.md](docs/BENCHMARKS.md) | Performance evaluation protocol |

## Original research and modern implementation

The original research scripts are preserved unchanged. The 2026 package modernizes selected reusable calculations, not every figure or NCL script. Missing-value, averaging and WUE conventions are explicit and may yield different results from historical scripts. Original ORCHIDEE outputs, inventory data and geographic inputs are not included; real-data reproduction and scientific validation remain outstanding.

The GitHub Actions workflow runs synthetic tests, demonstration and benchmark. No publication result, measured speedup or verified DOI is claimed without supporting evidence. Check data and code permissions before reuse.

## Author

Wade Huang — scientific computing, spatial data analysis and data engineering. [Professional portfolio](https://milespapa.com/).
