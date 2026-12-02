# fcv: Fission Cross-Validation for Network Data

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

## Overview

The `fcv` package implements **fission cross-validation (FCV)** for model selection in undirected binary networks. It chooses the number of communities in a stochastic block model (SBM), the rank of the edge probability matrix in a random dot product graph (RDPG), or the rank of the edge log odds matrix in a latent eigenmodel (LEM).

A companion manuscript describing the method will be cited here once it is available.

## Installation

You can install `fcv` from GitHub:

```r
# install.packages("devtools")
devtools::install_github("Wangzhijingwzj/fcv")

library(fcv)
```

## Key Features

- **Fission Cross-Validation**: Each fission flips node pairs at random to form a training network, and candidate models are scored by how well they predict the original edges given the training network.
- **Three Network Models**: SBM, RDPG and LEM are handled by the same function.
- **Repeated Fissions**: The selection is the most frequent choice over several independent fissions.

## Functions Overview

### Core Function

- `fcv()`: The main function. It runs fission cross-validation and returns the selected number of communities or rank.

### Supporting Functions

- `fcv_fission()`: An internal function that forms the training network.
- `fcv_sbm()`, `fcv_rank()`, `fcv_lem()`: Internal functions that fit the SBM, RDPG and LEM candidates and compute their losses.
- `lem_fit()`: An internal function that fits the LEM by projected gradient ascent.

## Quick Start: Selecting the Number of Communities

### 1. Load the Package

```r
library(fcv)
set.seed(1) # for reproducibility
```

### 2. Data Generation

In practice, `A` is your own adjacency matrix. Here we simulate a network from a stochastic block model with three communities of 50 nodes.

```r
z <- rep(1:3, each = 50)
P <- ifelse(outer(z, z, "=="), 0.5, 0.1)
A <- matrix(0, 150, 150)
A[upper.tri(A)] <- rbinom(150 * 149 / 2, 1, P[upper.tri(P)])
A <- A + t(A)
```

### 3. Run Fission Cross-Validation

We compare 1 to 6 communities with the default five fissions.

```r
fit <- fcv(A, "sbm", Kmax = 6)
fit$loss$SSE
```

`loss$SSE` gives the sum of squared errors, with one row per fission and one column per candidate.

### 4. Select the Number of Communities

Each fission votes for the candidate with the lowest loss, and the most frequent choice is selected.

```r
fit$split_selected
fit$selected        # SSE 3, Dev 3
```

## Parameters for `fcv`

- **`A`**: Symmetric 0/1 adjacency matrix with zero diagonal.
- **`model`**: `"sbm"`, `"rdpg"` or `"lem"`.
- **`Kmax`**: Largest candidate. Candidates run from 1 through `Kmax`.
- **`eps`**: Probability of flipping a node pair in a fission (default 0.05).
- **`N`**: Number of fissions (default 5).
- **`alpha`**: Bound on the absolute log odds for the LEM (default 4).

See `?fcv` for the other options.

## Methodological Details

The `fcv` algorithm works as follows:

1.  **Fission**: Each node pair is flipped independently with probability `eps` to form the training network.
2.  **Model Fitting**: For each candidate `k`, the model is fitted on the training network.
3.  **Loss Calculation**: The original edges are predicted given the training network, and the sum of squared errors (SSE) and the binomial deviance (Dev) are computed. RDPG uses SSE only.
4.  **Voting**: Each of the `N` fissions votes for the candidate with the lowest loss. The most frequent choice is selected, with ties resolved in favor of the smaller candidate.

## Dependencies

- `RSpectra`
- `stats`

## Bug Reports and Issues

Please report any bugs or issues on the [GitHub Issues page](https://github.com/Wangzhijingwzj/fcv/issues).

## License

This package is licensed under GPL-3.
