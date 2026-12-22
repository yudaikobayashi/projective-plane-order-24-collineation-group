# Code

C++17 (one file per program, no dependencies) and Python 3 (standard library). The proofs are in the paper; the programs carry out the four exhaustive searches used there and some checks. Programs run at Idle priority on Windows (`idle.h`).

| Statement | Programs |
|---|---|
| Theorem 1.2 (hand proof) | `check-elation-theorem.py`: checks the statement and formula (3) in PG(2, 2^k), k = 2, …, 5 |
| Proposition 4.1 (no element of order 11 in the normaliser) | `normalizer-a.cpp`; `normalizer-b.cpp` (mode `c3`) |
| Proposition 4.2 (⟨ψ⟩ is a Sylow subgroup) | `centralizer-23.cpp`; `normalizer-b.cpp` (mode `c4r`) |
| Proposition 4.3 (no element of order 5 commutes with ψ), step 1 | `order5-seeds-a.cpp`; `order5-seeds-b.cpp` |
| Proposition 4.3, step 2 | `order5-reduce.py` and `order5-complete.cpp`; `order5-cnf.py` with a SAT solver (CaDiCaL was used) |
| Proposition 6.1 (no elation commutes with ψ) | `starters.cpp`; `row-search-a.cpp`; `row-search-b.cpp` |

- `run-controls.sh` builds everything, runs the controls and the small runs for n = 24, and compares with `expected/`.
- `run-full.sh` does the long runs for n = 24. The two row searches need about 5 and 3 hours of CPU time and can be stopped and continued.
- `results/row-search-24.txt`: for each of the 68,882 representatives, in the order printed by `starters 24`, one digit: the first index k for which no row exists (100 digits per line). Both programs give the same digits.

Source licence: MIT (`LICENSE` in this directory).
