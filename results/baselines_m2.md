# Baseline results, MacBook Air M2, 2026-11-26

Build: clang++ / gfortran 16.2, -O3 -mcpu=native. Zero-rev, prograde, mu=1.

## Timing (ns per solve)
```
== main
solver              min     median   (ns per solve, 1000000 cases, 5 reps)
izzo_lean         151.0      151.4
ivlam2            177.4      178.3
fat_izzo          332.6      333.6
fat_gooding       477.2      479.7
fat_arora         229.7      229.9
== hyperbolic
solver              min     median   (ns per solve, 200000 cases, 5 reps)
izzo_lean         102.0      102.7
ivlam2            175.9      176.9
fat_izzo          252.6      253.1
fat_gooding       433.8      436.2
fat_arora         695.8      701.8
== nearpara
solver              min     median   (ns per solve, 200000 cases, 5 reps)
izzo_lean         155.6      158.0
ivlam2            167.2      182.1
fat_izzo          292.4      300.1
fat_gooding       450.2      455.4
fat_arora         290.6      295.0
== longtof
solver              min     median   (ns per solve, 200000 cases, 5 reps)
izzo_lean         172.8      173.4
ivlam2            195.6      196.7
fat_izzo          557.4      558.5
fat_gooding       462.5      464.1
fat_arora         306.8      307.4
== near180
solver              min     median   (ns per solve, 200000 cases, 5 reps)
izzo_lean         139.0      140.2
ivlam2            177.8      178.1
fat_izzo          324.1      324.9
fat_gooding       442.0      442.6
fat_arora         214.4      215.4
```

## Accuracy vs 60-digit reference (max relative velocity error; fail = error > 1e-8 or no solution)
```
== main
solver           median        p99      p99.9        max    fails
izzo_lean      3.69e-16   9.12e-15   1.02e-13   4.93e-13        0
ivlam2         3.92e-16   1.89e-14   6.78e-14   2.80e-13        0
fat_izzo       3.89e-16   1.05e-14   1.20e-13   4.92e-13        0
fat_gooding    3.07e-16   4.15e-15   4.46e-14   2.02e-13        0
fat_arora      4.56e-16   6.21e-14   3.07e-12   6.25e-11        0
== hyperbolic
solver           median        p99      p99.9        max    fails
izzo_lean      4.08e-16   1.05e-14   9.38e-14   4.20e-13        0
ivlam2         2.56e-16   5.23e-14   1.32e-13   2.27e-13        0
fat_izzo       4.13e-16   1.09e-14   1.01e-13   4.20e-13        0
fat_gooding    3.16e-16   3.86e-15   2.05e-14   3.33e-13        0
fat_arora      3.34e-14   1.78e-10   8.91e-10   7.19e-09        0
== nearpara
solver           median        p99      p99.9        max    fails
izzo_lean      2.58e-15   2.22e-13   7.30e-13   8.77e-13        0
ivlam2         4.67e-16   4.03e-14   1.04e-13   4.03e-13        0
fat_izzo       2.98e-15   2.22e-13   7.30e-13   8.77e-13        0
fat_gooding    3.58e-16   3.52e-15   2.08e-14   3.33e-13        0
fat_arora      7.05e-16   1.31e-13   5.39e-12   1.19e-10        0
== longtof
solver           median        p99      p99.9        max    fails
izzo_lean      6.14e-16        inf        inf        inf     1789
ivlam2         3.28e-16   9.23e-15   9.09e-14   3.74e-13        0
fat_izzo       6.63e-16        inf        inf        inf     1789
fat_gooding    5.76e-16   3.41e-14   4.70e-14   2.16e-13        0
fat_arora      3.03e-16   4.38e-14   5.44e-12   1.21e-10        0
== near180
solver           median        p99      p99.9        max    fails
izzo_lean      4.14e-14   1.99e-12   3.00e-11   7.21e-11        0
ivlam2         3.39e-14   1.72e-12   1.47e-11   2.55e-11        0
fat_izzo       4.34e-14   2.57e-12   1.93e-11   7.21e-11        0
fat_gooding    6.15e-15   3.02e-13   2.85e-12   1.52e-11        0
fat_arora      2.20e-12   5.19e-09   2.54e-07   1.62e-06       30
== near0
solver           median        p99      p99.9        max    fails
izzo_lean      1.58e-14   1.75e-12   7.35e-11   4.10e-10        0
ivlam2         2.18e-16   5.56e-15   2.89e-14   2.85e-13        0
fat_izzo       1.81e-14   1.59e-12   8.89e-11   4.10e-10        0
fat_gooding    2.06e-14   3.52e-12   4.74e-11   5.96e-08        1
fat_arora      4.15e-16   9.54e-13   8.61e-11   2.57e-09        0
== near360
solver           median        p99      p99.9        max    fails
izzo_lean      9.70e-15   1.18e-12   1.84e-11   5.45e-11        0
ivlam2         1.42e-15   3.56e-13   1.14e-11   4.26e-10        0
fat_izzo       1.13e-14   1.38e-12   2.49e-11   1.18e-10        0
fat_gooding    1.19e-14   2.99e-12   4.37e-11   3.94e-10        0
fat_arora      1.34e-15   2.93e-13   8.45e-12   1.24e-10        0
```
