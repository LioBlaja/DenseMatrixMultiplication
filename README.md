# Dense Matrix Multiplication in C with OpenMP

Serial and OpenMP-parallel implementations of square dense matrix multiplication (all six `i`/`j`/`k` loop orders plus a blocked/tiled variant), with a timing harness that compares them and searches block size, chunk size and thread count for the blocked version.

## What I built

- **Six loop-order variants**, each in a serial version (`serialPMA.c`) and an OpenMP version (`parallelPMA.c`): V1 `ijk`, V2 `ikj`, V3 `kij`, V4 `kji`, V5 `jik`, V6 `jki`. Matrices are `double**` (array of row pointers).
- **Parallelization with OpenMP**: `#pragma omp parallel` + `omp for schedule(static, chunk)` on the outer loop. Variants whose outer loop does not own a distinct output row (V2, V3, V4, V6) accumulate into a per-thread scratch buffer and merge it into the result inside an `omp critical` section. Earlier `omp atomic` versions of V3/V4 are kept commented out in the source.
- **Blocked (tiled) multiplication**: serial version with a fixed 8x8 tile; parallel version with `parallel for collapse(2)` over the row-block and column-block loops, configurable tile size `Q`, chunk size and thread count. Bounds checks (`i < N`, etc.) handle sizes not divisible by the tile.
- **Parameter sweep for the blocked version**: tile sizes that are multiples of 8 and divide `N` (up to 32, motivated by the 64-byte L1 cache line = 8 doubles), chunk sizes that divide the number of block iterations (up to 32), and 2/4/6 threads. The configuration with the highest speedup is reported.
- **Measurement and validation**: wall-clock timing with `omp_get_wtime()` for `N = 500..3000` (step 500), random integer-valued matrices. Each parallel result is checked element-wise against its serial counterpart (tolerance `1e-6`).

## Results

Taken from `file.txt` (program output; the machine it ran on is not recorded). Fixed-variant parallel runs used 4 threads, chunk 10.

Serial vs. parallel time at N = 3000 (seconds):

| Variant | Serial | Parallel (4 threads) | Speedup |
|---|---|---|---|
| V1 ijk | 209.53 | 74.83 | 2.80 |
| V2 ikj | 22.84 | 10.82 | 2.11 |
| V3 kij | 40.32 | 40.17 | 1.00 |
| V4 kji | 487.69 | 331.41 | 1.47 |
| V5 jik | 149.46 | 51.97 | 2.88 |
| V6 jki | 477.59 | 33.69 | 14.17 |

At N = 3000, `ikj` had the lowest serial and parallel time of the six loop orders. The V6 parallel version is not the same memory-access pattern as serial V6 (it accumulates a column into a contiguous buffer), which is why its speedup exceeds the thread count.

Blocked multiplication, best configuration found by the sweep (speedup is relative to the serial 8x8 blocked version):

| N | Serial blocked (s) | Best parallel (s) | Speedup | Threads | Chunk | Tile |
|---|---|---|---|---|---|---|
| 500 | 0.088 | 0.017 | 5.30 | 2 | 31 | 8 |
| 1000 | 0.856 | 0.127 | 6.75 | 2 | 25 | 8 |
| 1500 | 2.931 | 0.449 | 6.53 | 2 | 17 | 8 |
| 2000 | 7.104 | 1.036 | 6.86 | 2 | 25 | 16 |
| 2500 | 15.071 | 2.528 | 5.96 | 6 | 32 | 8 |
| 3000 | 25.336 | 2.965 | 8.54 | 4 | 1 | 24 |

Full per-size output for all variants is in `file.txt`.

## Build & run

Requires GCC with OpenMP support.

```sh
make            # gcc -fopenmp -O3 -Wall main.c permutedMultiplications/*.c -o func
make exec       # runs ./func (N = 500..3000; the largest sizes take several minutes per variant)
./func > file.txt   # save output, as was done for the results above
make clean
```

For matrix printing, build with `-DDEBUG` (commented-out line in the `Makefile`); only practical for small `N`.

## Project layout

- `main.c` - benchmark driver: matrix generation, timing, validation, blocked-version parameter sweep
- `permutedMultiplications/serialPMA.c` - serial loop-order variants and serial blocked multiplication
- `permutedMultiplications/parallelPMA.c` - OpenMP versions of all variants and parallel blocked multiplication
- `permutedMultiplications/permutedMultiplications.h` - function declarations
- `Makefile` - build/run targets
- `file.txt` - recorded program output
- `DenseMatrix.pdf` - course lecture slides the assignment refers to

## Original assignment

# DenseMatrixMultiplication
Implementation of an optimal multiplication of matrixes which will provide the best speedup and used resources 


# Assignment2 - Variant: Matrix Multiplication

## Cerințe pentru finalizare

This variant has a maximum number of 30 points.

### Problem description

In this assignment, you will provide several implementations of matrix multiplication algorithms, both serial and parallel versions, and analyze their performance. This assignment continues the discussion about matrix multiplication started in **Lecture DenseMatrix.pdf**.

First, explore several options for different implementations of square matrix multiplications, resulting from the possible permutations in the order in which multiplication loops `i`, `j`, `k` are performed.

Implement matrix multiplication variants corresponding to all 6 permutations of `(i,j,k)`:
- `i-j-k`
- `i-k-j`
- `j-i-k`
- `j-k-i`
- `k-i-j`
- `k-j-i`

The variants corresponding to `i-j-k` and `i-k-j` have been discussed in **Lecture** and their implementation given in `omp_matrix_mult.c`. Additional reading: [why-loops-do-matter-a-story-of-matrix-multiplication]([https://example.com](https://medium.com/@Styp/why-loops-do-matter-a-story-of-matrix-multiplication-cache-access-patterns-and-java-859111845c25))

For all 6 algorithms, implement serial version and parallel version using OpenMP (first two variants are already given in `omp_matrix_mult.c`). Determine which version has the best serial time and which version has the best parallel time.

Implement also the blocked matrix multiplication algorithm as suggested in **Lecture DenseMatrix.pdf**. Implement the blocked algorithm in serial and parallel version using OpenMP.

Take into account also the case when the size of the matrix is not evenly divisible by the block size.

Perform experiments to determine which is a good block size for your computer.

Additional reading: [Anatomy of High-Performance Many-Threaded Matrix Multiplication]([https://example.com](https://www.cs.utexas.edu/~flame/pubs/blis3_ipdps14.pdf))

For all algorithms, work with square matrices `N*N`, where size `N` varies between 1000 and 3000.

The matrix values can be generated randomly.

For each algorithm version, validate its result by implementing an automatic comparison with the result produced by the classical `i-j-k` algorithm version.
