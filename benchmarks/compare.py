"""Compare loop and vectorized threshold counts on synthetic finite data."""
from time import perf_counter
import numpy as np
from forest_analysis import exceedance_frequency


def main():
    data = np.random.default_rng(42).uniform(0,40,(365,86,41))
    start = perf_counter()
    reference = np.empty(data.shape[1:])
    for y,x in np.ndindex(reference.shape):
        reference[y,x] = np.count_nonzero(data[:,y,x]>20)/data.shape[0]
    slow = perf_counter()-start
    start = perf_counter()
    actual = exceedance_frequency(data)
    fast = perf_counter()-start
    np.testing.assert_allclose(actual,reference)
    print(f"Loop: {slow:.6f}s; vectorized: {fast:.6f}s; ratio: {slow/fast:.2f}x")


if __name__ == "__main__":
    main()
