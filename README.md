# JLAlgorithm

MATLAB reference implementation accompanying the paper:

> **Exponential Speedup of the Janashia-Lagvilava Matrix Spectral Factorization Algorithm**
> *Proceedings of the Royal Society A: Mathematical, Physical and Engineering Sciences* (accepted, DOI: `10.1098/rspa.2026.0794`)
> Preprint: [arXiv:2503.02553](https://arxiv.org/abs/2503.02553)

## Overview

This repository provides the core MATLAB implementation of the non-commutative block generalization of the Janashia-Lagvilava (JL) matrix spectral factorization algorithm for positive-definite matrix functions of dimension $r = 2^p$, together with the original step-by-step JL implementation for direct comparison.

## Repository Contents

| Path | Description |
| --- | --- |
| `setup.m` | Adds `external/JLpackage` and `utility` to the MATLAB path. |
| `external/JLpackage/Janashia_Lagvilava_block.m` | Entry-point script for the accelerated block Janashia-Lagvilava algorithm. |
| `external/JLpackage/Janashia_Lagvilava.m` | Reference script for the original step-by-step Janashia-Lagvilava algorithm. |
| `external/JLpackage/inverse_polynomial_block.m` | Block matrix polynomial inversion used by the accelerated algorithm. |
| `external/JLpackage/inverse_polynomial.m` | Scalar polynomial inversion used by the original algorithm. |
| `external/JLpackage/subprogram36.m` | Block para-unitary matrix construction for the accelerated algorithm. |
| `external/JLpackage/subprogram33.m` | Scalar-step para-unitary matrix construction for the original algorithm. |
| `external/JLpackage/ScalarFactSingPhaza.m` | Scalar spectral factorization phase routine for diagonal entries. |
| `external/JLpackage/Prod_Mat_Pol.m` | Matrix polynomial product helper for synthetic test spectra. |
| `utility/diag2full.m` | Constructs page-wise diagonal matrices from frequency-domain diagonal arrays. |
| `CITATION.cff` | Machine-readable citation metadata. |
| `LICENSE` | GNU General Public License v3.0. |

## Requirements

- MATLAB (tested with R2024b; requires `pagemtimes` and Image Processing Toolbox `padarray`).

## Quick Start

From the repository root in MATLAB:

```matlab
setup;
Janashia_Lagvilava_block
```

To run the original step-by-step Janashia-Lagvilava reference script:

```matlab
setup;
Janashia_Lagvilava
```

Adjust the matrix dimension `d` (a power of 2 for `Janashia_Lagvilava_block.m`), polynomial degree `n`, and FFT grid size `FFTP = 2^p` at the top of each entry-point script as needed.

## License and Patent Notice

This code is released under the **GNU General Public License v3.0** (see `LICENSE`).

The underlying Janashia-Lagvilava matrix spectral factorization method is subject to patent protection. For commercial use or licensing inquiries regarding the underlying mathematical method, please contact the original inventors (e.g., Prof. Lasha Ephremidze).
