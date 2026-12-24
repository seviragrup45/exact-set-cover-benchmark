![Python](https://img.shields.io/badge/Python-3.13-blue) ![License](https://img.shields.io/badge/License-MIT-green) ![make.fun](https://img.shields.io/badge/make.fun-entry-orange)

# Exact Set Cover Benchmark (Python)

Fast exact solver for batched Set Cover instances ($1 \le U \le 40$, $1 \le M \le 64$) using Python standard library only (`sys`).

## How to Run

```bash
python3 main.py < input.in > output.out
```

Input starts with `T`, followed by `T` instances each beginning with `U M` and `M` lines of `k e_0 ... e_{k-1}`. Outputs the minimum number of subsets covering `{0..U-1}` (or `-1` if impossible), one integer per line.

## Approach

- Bulk byte parsing via `sys.stdin.buffer.read().split()` into Python `int` bitmasks.
- Exact fixed-point preprocessing: empty/duplicate elimination, dominated subset removal, batched forced-subset elimination, and dominated element removal, skipping bit compaction when all elements remain active.
- Fast volume and zero-matrix packing lower bounds paired with a greedy max-gain + bitmask redundancy-pruned upper bound; skips search whenever `lb >= ub`.
- Iterative-deepening search (`limit` in `[lb, ub - 1]`) with dynamic active-subset tracking, single-pass bitmask gain bucketing, top-`budget` gain-sum pruning, tight minimum-gain subset elimination (`g >= rem_cnt - (top_sum - g_b)`), batched dynamic forced moves, inline 1- and 2-subset leaf solvers, and rarest-element branching ordered directly from the gain buckets with sibling subset exclusion.
