# Benchmark protocol

Run python benchmarks/compare.py after installation. A seeded synthetic 365 by 86 by 41 array is used to compare a per-cell threshold-count loop with vectorized finite-sample frequency. The script verifies numerical agreement before reporting times. Missing-data behavior intentionally differs from the original fixed-day denominator. This is a microbenchmark, not a complete research workflow comparison. Record hardware and dependency versions before reporting any speedup. No measured performance claim is made here.
