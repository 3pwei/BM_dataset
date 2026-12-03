# Architecture

Historical figure scripts remain unchanged in Output_Scripts. The modern package separates numerical metrics, spatial sampling and NetCDF I/O. Input arrays must be aligned before positional operations. The NetCDF adapter checks dimensions, coordinates and units metadata; it does not regrid.

The original Fig_2b mean functions divide by the final zero-based loop index rather than sample count. The modern mean uses a finite-value count per cell. Inventory grids are populated by explicit coordinates instead of row order and fixed grid size. Joint masks preserve observation/model pairing. Fig_4 and Fig_5 use different GPP normalization and WUE scaling conventions; the modern API makes these decisions explicit rather than silently choosing one.

Tukey fences retain boundary values, including constant arrays; zeros are valid by default. Fig_6 threshold frequency is generalized to finite observations rather than a hard-coded 365 denominator. These are intentional policy changes and may alter research results. They must not be represented as corrections to published findings without original-data verification.
