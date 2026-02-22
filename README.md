# BiEntropy

A command-line tool for computing the approximate entropy of finite binary strings, implementing the algorithms described in Grenville Croll's paper:

> **"BiEntropy - The Approximate Entropy of a Finite Binary String"**
> Grenville J. Croll, arXiv:1305.0954v2, 2013

## Overview

BiEntropy measures the disorder (entropy) of a binary string by computing a weighted average of the Shannon Entropies of the string and all of its binary derivatives. A binary derivative is formed by XORing each pair of adjacent digits, producing a string one element shorter. The process repeats until a single bit remains.

Two weighting schemes are provided:

- **BiEn(s)** — Power-law weights (2^k). Suitable for short strings (n <= 32) where exponential weights remain representable.
- **TresBiEn(s)** — Logarithmic weights (log2(k+2)). Suitable for strings of arbitrary length.

Results are normalized to the range [0, 1]:
- **0** = perfectly ordered (e.g. `00000000`)
- **1** = maximum disorder (e.g. `01` or `10`)

### Periodicity Classification

The final single-bit derivative classifies a string's periodicity:

- **aperiodic** — the last derivative is 1
- **periodic** — the last derivative is 0 and the string has a repeating period P
- **nperiodic** — the last derivative is 0 but no strict period exists

## Building

Requires a C++17-compatible compiler (tested with g++ on Oracle Linux 9.5).

```
make
```

Or manually:

```
g++ -O2 -std=c++17 -o bientropy bientropy.cpp -lm
```

## Usage

```
./bientropy [OPTIONS] BINARY_STRING
```

### Options

| Flag         | Description                                          |
|--------------|------------------------------------------------------|
| `--tresbien` | Use TresBiEn(s), logarithmic weights (**default**)   |
| `--bien`     | Use BiEn(s), power-law weights (string length <= 32) |
| `--both`     | Compute and display both algorithms                  |
| `--help`     | Show help message                                    |

Running with no arguments or with `--help` prints the usage information.

### Examples

```
$ ./bientropy 01010101
Algorithm:    TresBiEn
Input:        01010101
Length:       8
Result:       0.065363
Periodicity:  periodic
Time:         0.591 us
Memory:       8 bytes (working set)

$ ./bientropy --both 1011
Algorithm:    BiEn
Input:        1011
Length:       4
Result:       0.949696
Periodicity:  aperiodic
Time:         10.119 us
Memory:       4 bytes (working set)

Algorithm:    TresBiEn
Input:        1011
Length:       4
Result:       0.950498
Periodicity:  aperiodic
Time:         0.591 us
Memory:       4 bytes (working set)
```

## Algorithm Details

### Binary Derivative

Given a binary string s of length n, the k-th derivative d_k(s) has length n-k and is computed by XORing adjacent elements:

```
d_k(s)[i] = d_{k-1}(s)[i] XOR d_{k-1}(s)[i+1]
```

where d_0(s) = s (the original string).

### Shannon Entropy

For each derivative, the fraction of 1's is p(k) = ones / length. The Shannon entropy is:

```
H(p) = -p * log2(p) - (1-p) * log2(1-p)
```

with the convention that 0 * log2(0) = 0.

### BiEn(s)

```
BiEn(s) = (1 / (2^(n-1) - 1)) * SUM(k=0 to n-2) [ H(p(k)) * 2^k ]
```

### TresBiEn(s)

```
TresBiEn(s) = (1 / SUM(k=0 to n-2) log2(k+2)) * SUM(k=0 to n-2) [ H(p(k)) * log2(k+2) ]
```

### Complexity

- **Time:** O(n^2)
- **Memory:** O(n) — the derivative is computed in-place, shrinking by one element at each step

## Testing

The following test values are taken from the paper (arXiv:1305.0954v2) and can be used to verify correctness.

### 2-bit strings — BiEn (Table 1)

| Input | BiEn | Periodicity |
|-------|------|-------------|
| `00`  | 0.000000 | periodic  |
| `01`  | 1.000000 | aperiodic |
| `10`  | 1.000000 | aperiodic |
| `11`  | 0.000000 | periodic  |

```
$ ./bientropy --bien 00    # Result: 0.000000
$ ./bientropy --bien 01    # Result: 1.000000
$ ./bientropy --bien 10    # Result: 1.000000
$ ./bientropy --bien 11    # Result: 0.000000
```

### 4-bit strings (Tables 3A and 3B)

| Input  | Algorithm | Expected | Actual   | Periodicity |
|--------|-----------|----------|----------|-------------|
| `1011` | BiEn      | ~0.95    | 0.949696 | aperiodic   |
| `1001` | TresBiEn  | ~0.54    | 0.535547 | nperiodic   |

```
$ ./bientropy --bien 1011       # Result: 0.949696
$ ./bientropy --tresbien 1001   # Result: 0.535547
```

### 8-bit strings

| Input        | Algorithm | Result   | Periodicity |
|--------------|-----------|----------|-------------|
| `00000000`   | BiEn      | 0.000000 | periodic    |
| `11111111`   | BiEn      | 0.000000 | periodic    |
| `01010101`   | BiEn      | 0.007874 | periodic    |
| `01010101`   | TresBiEn  | 0.065363 | periodic    |

```
$ ./bientropy --both 00000000   # BiEn: 0.000000, TresBiEn: 0.000000
$ ./bientropy --both 01010101   # BiEn: 0.007874, TresBiEn: 0.065363
```

### Error handling

```
$ ./bientropy                   # Prints usage (no input)
$ ./bientropy --bien 01234      # Error: invalid character '2'
$ ./bientropy --bien $(printf '0%.0s' {1..33})   # Error: BiEn length > 32
```

## References

- Croll, G.J. (2013). "BiEntropy - The Approximate Entropy of a Finite Binary String." arXiv:1305.0954v2. https://arxiv.org/abs/1305.0954

## License

This is a standalone implementation for research and educational purposes.
