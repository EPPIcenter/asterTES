# asterTES 1.0.0

First public release.

- New algorithm for `Pu(U, n)` calculations: numerically stable, fast, and
scalable to large COI.
- New: functions `Pugf()`, `Pugf0()`, and `pascal()`.
- Fixed: `A0A1()` and `asterKM()` results for `iminor = c(1, 0)` and `c(0, 1)`,
and for `c(0, 0)` when exactly one of the two samples has COI = 1. Results with
the default `iminor = c(1, 1)` are not affected.
- Updates:
  * `asterKM()` now gives an error if an allele present in the samples has zero
population frequency.
  * `PuUn()`, `Puie()`, and `Pxy1()` have different arguments. `A0A1()` and `A0A1loc()` have additional optional arguments.
