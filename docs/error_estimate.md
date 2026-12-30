# Can the error estimate be trusted?

`error_estimate` gives an upper estimate of the relative error of a solution ([usage.md](usage.md)). An estimate that is too small is worse than none. This page is about attempts to find one.

**Result:** none found. The largest ratio of true error to estimate is **0.53**; above 1 the estimate would have failed. It remains an estimate: this is a search, not a proof.

## The search (`validation/attack_estimate.py`)

- Each regime below has its own generator, aimed at the places where the answer is most sensitive or the solver changes its method.
- The problems with the largest ratio are kept, their parameters are changed a little, and they are tried again; so the search climbs towards the worst case.
- Every problem is also solved with its inputs moved by up to 3 units in the last place. That draws new rounding errors at the same place.
- The true error is taken against universal variables at 50 digits, and at 150 for every ratio above 0.3.

| regime | problems tried | median true error / estimate | 99.9 % | largest | its true error | above 1 |
|---|---|---|---|---|---|---|
| minimum time, 1e-15 to 1e-2 above | 11,571 | 0.067 | 0.35 | 0.49 | 3.1e-13 | 0 |
| transfer angle near 0 | 44,561 | 0.077 | 0.38 | 0.50 | 1.5e-15 | 0 |
| transfer angle near 180 | 47,773 | 0.016 | 0.26 | 0.35 | 1.4e-15 | 0 |
| transfer angle near 360 | 45,298 | 0.074 | 0.32 | 0.45 | 1.3e-15 | 0 |
| r1 close to r2 | 19,976 | 0.065 | 0.41 | 0.53 | 1.5e-15 | 0 |
| minimum time and angle near 0, 180 or 360 | 11,638 | 0.055 | 0.33 | 0.40 | 5.5e-14 | 0 |
| radii up to 1e8 apart | 38,775 | 0.080 | 0.39 | 0.50 | 1.6e-15 | 0 |

The estimate is meant to be generous: in the median the true error is 2–8% of it.

## Other evidence

| test | solutions | largest ratio |
|---|---|---|
| all reference sets, C library (`results/v21/accuracy.txt`) | 3.9 million | 0.42 |
| edges of the tables, both sides ([generalisation.md](generalisation.md) §5) | 17,992 | 0.43 |
| safeguarded solver, nearly coincident endpoints (`results/v2/backup_solver.txt`) | 5.3 million, twice | below 1 |

Cases above 1 did exist in development versions of 2.0. They were found and fixed before its release ([version_2.md](version_2.md) §5).

A regression test repeats the comparison on every push (`ctest -R "error_estimate|table_edges"`). To search on, with another seed and for longer:

```bash
python validation/attack_estimate.py --seconds 600 --seed 2 --csv worst.csv
```

Raw output: [`results/v21/attack_estimate.txt`](../results/v21/attack_estimate.txt).
