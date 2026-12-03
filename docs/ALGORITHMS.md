# Numerical definitions

- Finite mean: sum of finite values divided by their count; no valid values yields NaN.
- WUE: equal-weight mean of jointly valid GPP values divided by equal-weight mean of fraction-normalized transpiration, multiplied by an explicit unit scale. GPP fraction normalization is optional and required as an explicit argument. This is not an area-weighted ecosystem estimate.
- IQR: lower fence Q1 minus k times IQR, upper fence Q3 plus k times IQR. Retain finite values within inclusive fences.
- Model evaluation: use one common finite mask. Bias is mean(model minus observation), RMSE is square root of mean squared error, R² is 1 minus residual sum of squares over observed total sum of squares. Constant observations yield undefined R².
- Exceedance: number of finite samples strictly above threshold divided by number of finite samples.

Coordinates, time weighting, physical units, PFT selection and data provenance are scientific assumptions that callers must verify. No automatic unit conversion or full publication reproduction is asserted.
