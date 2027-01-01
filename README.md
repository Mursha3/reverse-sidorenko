# A lower bound for the reverse Sidorenko constant

For a poset P of dimension at most two with conjugate P̄, let e(P) be the number of linear extensions. Sidorenko proved e(P) e(P̄) ≥ n!. Let C be the supremum of (e(P) e(P̄) / n!)^(1/n).

| | C is more than |
|---|---|
| Bollobás, Brightwell, Sidorenko, 1999 | 1.123 |
| Vignali, 17 December 2026 | 1.1426 |
| Ye, 29 December 2026 | 1.14411 |
| Tiruviluamala, 29 December 2026 | 1.144403 |
| titi208, 30 December 2026 | 1.145209 |
| here | **1.149764** |

The best upper bound is π/2. The December results and this one have not been refereed.

The construction is the known one: a lattice disc is put into an outer poset and then three times into the four-element poset N. Lattice discs are from Vignali, this rotated disc is from Tiruviluamala, and outer posets with many elements are from Ye, Tiruviluamala and titi208. New are the disc with 348 points (before: 276), the outer poset with 25 elements (before: 16) and a faster way to count. The proof is in `note.pdf`.

## Files

- `disc.cpp` counts the linear extensions of the disc. All sums are rounded down, so the result is a lower bound.
- `outer.cpp` does the same for the outer poset with its elements replaced by chains.
- `bound.py` takes the two counts and checks C > 1.149764 in whole numbers.
- `small.py` checks the symmetries and gives exact counts for small cases.
- `sample.cpp` estimates the two counts by random sampling, a separate method.

## Running

Linux, g++ and Python. `disc 442` needs 30 GB of memory.

    F="-O3 -march=native -frounding-math -ffp-contract=off -fno-strict-aliasing -fopenmp -std=c++17"
    g++ $F disc.cpp -o disc
    g++ $F outer.cpp -o outer
    g++ $F sample.cpp -o sample

    python small.py
    ./disc 18 34 50 346
    ./disc 442                          # 44 minutes on 4 cores
    ./outer 4 0 2 3
    ./outer 5 0 1
    ./outer 4 8 276 348
    ./outer 5 5 348                     # 16 minutes
    python bound.py                     # 1 minute
    ./sample disc 442 1 100000 64
    ./sample square 5 348 4000 32

`outer` takes the side of the outer poset, the width of the window in standard deviations (0 means no window) and the lengths of the chains. `sample` takes the poset, its size, the length of the chains, the number of particles and the number of batches.

Output for the two counts:

    R 442 points 348 e(P) >= 0x1.de6b0b938da8cp+222 * 2^1032 psi 1.1454317 seconds 2653
    side 5 chain 348 e(Q[C]) >= 0x1.28fd34c51b39bp+20 * 2^20138 logarithm 13972.609384 seconds 860
