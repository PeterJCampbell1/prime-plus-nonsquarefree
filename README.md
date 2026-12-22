# prime-plus-nonsquarefree

This repository contains the verification scripts and results for Peter J. Campbell's paper *Every integer greater than 24 is the sum of a prime and a non-square-free integer*.

The proof is unconditional. The scripts reproduce the computations in Section 2 of the paper.

## Notation

For a prime $q$, let $P(q^2)$ be the largest of the least primes in the reduced residue classes modulo $q^2$. Write $`q^{-}\#`$ for the product of all primes strictly less than $q$.

## Running the scripts

Run the commands below from the directory containing the scripts.

### Small primes and finite verification (Lemma 2.2)

The first two scripts use only the Python standard library.

```bash
python compute_small_prime_square_values.py
```

This script computes $P(q^2)$ and $`q^{-}\#`$ for $q = 5, 7, 11, 13$. The final column reports `False` in all four cases, as expected, since $`P(q^2) < q^{-}\#`$ fails for these primes.

The values $P(4) = 5$ and $P(9) = 19$ follow by inspection. To reproduce the entire table in Lemma 2.2, set `MIN_Q = 2` in the script.

```bash
python verify_small_representations.py
```

For each of the 598 multiples of $6$ in the range $24 < n \leq 3617$, this script prints a representation $n = p + r$ with $p$ prime and $r > 0$, together with a prime $\ell$ satisfying $\ell^2 \mid r$.

### Prime-square bound (Lemma 2.3)

The third script requires NumPy and Numba. The full verification took approximately six hours on the system described below.

```bash
python -m pip install numpy numba
python verify_prime_square_bound.py
```

For each prime $17 \leq q \leq 14\,347$, the script uses a segmented sieve and exact trial division to compute $P(q^2)$ and verify $`P(q^2) < q^{-}\#`$. The paper proves this inequality analytically for all primes $q \geq 14\,369$.

## Computational results

The archived results of `verify_prime_square_bound.py` are in `prime_square_bound_results.csv`. All 1,677 primes in the computational range satisfied the inequality. The largest value of $P(q^2)$ was 94,121,869,957, attained at $q = 14\,293$.

A new run writes to `prime_square_bound_results1.csv` by default. If that file already exists, the script stops without overwriting it. To run the script again, rename the output file or change `OUTPUT_FILE` in the script.

To check a new run against the archived results, compare all columns except `seconds`. Each of the 1,677 rows should have `status` set to `COMPLETE`, `missing` equal to `0` and `P_lt_primorial` set to `True`.

## Runtime benchmark

The original run of `verify_prime_square_bound.py` recorded 5.6 hours of computation on a 64-bit Windows 11 system with an AMD Ryzen 5 5600X processor (3.70 GHz base clock). The computation was single-threaded. The reported time excludes the initial Numba warm-up.

The other two scripts each took less than one second.
