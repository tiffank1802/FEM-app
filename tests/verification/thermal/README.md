# Thermal verification cases

Evidence for the verification matrix in `docs/verification.md` (section 5.3).
`verify_heat_conduction.cc` runs the 2D steady-conduction benchmark against
the deal.II `HeatTransfer` solver and writes the CSV tables consumed by
`scripts/convergence_table.py` and `scripts/compare_csv.py`.

## THM-ANA-03 - 2D steady conduction on the unit square

- Problem: unit square `[0,1]^2`, Laplace equation `div(grad T) = 0` with
  `k = 1 W/m/K`, constant Dirichlet data `T = 0` on three sides (bottom
  `y = 0`, left `x = 0`, right `x = 1`) and `T = 1` on the top side `y = 1`.
- Exact solution (Fourier sine series):

  ```
  T(x, y) = sum_{n odd} 4/(n pi) sin(n pi x) sinh(n pi y) / sinh(n pi)
  ```

  Derivation: separation `T = X(x) Y(y)` with `X = sin(n pi x)` (vanishes at
  `x = 0, 1`) and `Y = sinh(n pi y)` (vanishes at `y = 0`). The top condition
  `T(x, 1) = 1` requires `sum b_n sin(n pi x) sinh(n pi) = 1`; the sine
  coefficients of the constant `1` are `4/(n pi)` for odd `n` and zero
  otherwise, hence `b_n sinh(n pi) = 4/(n pi)`.
- Provenance: classical textbook result for the Laplace equation on a strip,
  see Carslaw & Jaeger, *Conduction of Heat in Solids*, 2nd ed. (1959),
  chapter on steady-state conduction; Strauss, *Partial Differential
  Equations*; Haberman, *Elementary Applied PDE*. Every reference value is
  evaluated from the series inside `verify_heat_conduction.cc`; none is fitted
  to the numerical result.
- Series evaluation: the `sinh` ratio is evaluated in the stable exponential
  form

  ```
  sinh(a y)/sinh(a) = exp(-a (1-y)) (1 - exp(-2 a y)) / (1 - exp(-2 a)),
  a = n pi
  ```

  so no term overflows for large `n`. Terms decay like `exp(-a (1-y))`; the
  sum stops once a term is below `1e-18` and the geometric tail bound
  `|term| / (1 - exp(-pi (1-y)))` is negligible (below `1e-15` in practice).
- Meshes: structured `n x n` grid on the unit square, `h = 1/n`, levels
  `n = 4, 8, 16, 32, 64`. Both cell families supported by the solver are run:
  quadrilaterals (`FE_Q`, `conduction_quad.csv`) and right triangles
  (`FE_SimplexP`, `conduction_simplex.csv`). Boundary ids are
  `boundary_1` bottom, `boundary_2` right, `boundary_3` top, `boundary_4` left.
- L2 error: `||T_h - T_exact||_L2` computed by quadrature over the VTU cells
  (collapsed 4x4 Gauss rule on triangles, 3x3 Gauss rule with the bilinear map
  on quadrilaterals).
- Expected order: **1 for P1 in L2**, not 2. The Dirichlet data jumps at the
  two corners of the hot side `(0,1)` and `(1,1)`. Near such a corner the
  solution behaves like the polar angle, `T = (2/pi) theta + smooth`, whose
  gradient decays only as `1/r`: `T` does not belong to `H^1` (it is in
  `H^{1-eps}` only), see Grisvard, *Elliptic Problems in Nonsmooth Domains*.
  For P1 the local best-approximation error of the scale-invariant singular
  profile is `O(1)` on a scaled element, so its L2 contribution over an
  element of size `h` is `O(h)`; the smooth remainder converges at `O(h^2)`.
  The observed order is therefore `1.00`, checked with
  `convergence_table.py --expect 1.0 --tol 0.05`. The naive expectation of
  order 2 for P1 in L2 assumes a smooth solution and does not apply to this
  benchmark; a manufactured-solution case is the right place to check order 2.

## Golden files

`reference/*.csv` are the tables produced by the program in the deal.II
container. They are compared with `compare_csv.py`:

| File | Columns | Tolerance |
|---|---|---|
| `conduction_quad.csv`, `conduction_simplex.csv` | `h`, `error`, `order` | `--atol 1e-12 --rtol 1e-6` |

The `order` column is a log ratio of consecutive errors; it stays well inside
the tolerance because the solver is deterministic (CG tolerance `1e-12`).

Regenerate the golden files after an intentional change:

```sh
scripts/dealii-container.sh bash -lc './build-dealii/verify_heat_conduction build-dealii/verification/thermal && cp build-dealii/verification/thermal/*.csv tests/verification/thermal/reference/'
```

Run only these tests:

```sh
scripts/dealii-container.sh bash -lc 'ctest --test-dir build-dealii -L thermal --output-on-failure'
```
