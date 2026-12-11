# Electromagnetics verification cases

Evidence for the verification matrix in `docs/verification.md` (section 5.5).
`verify_mms_maxwell.cc` and `verify_mms_magnetostatics.cc` run manufactured
solutions through the deal.II `Maxwell` (2D TM) and `Magnetostatics` (2D)
solvers and write the CSV tables consumed by `scripts/convergence_table.py`
and `scripts/compare_csv.py`.

## EM-MMS-02 - manufactured 2D TM Maxwell field

- Problem: unit square `[0,1]^2`, driven TM problem for the out-of-plane
  electric field `E_z`:

  ```
  -Delta E_z - k^2 E_z = f,    E_z = g on the boundary,
  ```

  with wavenumber `k = 1`. `k^2 = 1` is below the first Dirichlet
  eigenvalue `2 pi^2` of the unit square, so the operator is positive
  definite and CG applies.
- Exact solution:

  ```
  E_z(x, y) = sin(pi x) sin(pi y) + x y
  ```

  With `Delta(x y) = 0` and `Delta(sin(pi x) sin(pi y)) = -2 pi^2
  sin(pi x) sin(pi y)`, the manufactured source is

  ```
  f = -Delta E_z - k^2 E_z
    = (2 pi^2 - k^2) sin(pi x) sin(pi y) - k^2 x y.
  ```

  The `x y` term is deliberate: the pure sine vanishes on the boundary and
  would only exercise homogeneous data. With it the Dirichlet data is a
  non-constant expression, which exercises `E_z=<expression>` and the source
  term `source` together.
- Provenance: standard MMS construction (Salari & Knupp, *Code Verification
  by the Method of Manufactured Solutions*, SAND2000-1444; Roache,
  *Verification and Validation in Computational Science and Engineering*).
  The source is obtained by substituting the exact solution into the PDE; it
  is not fitted to the numerical result.
- Solver hooks exercised: `source` (volumetric source), `wavenumber`, and
  `boundary_conditions[...] = "E_z=<expression>"`.
- Meshes: structured `n x n` grids on the unit square, `h = 1/n`, levels
  `n = 4, 8, 16, 32`. Both cell families supported by the solver are run:
  quadrilaterals (`FE_Q`, `mms_maxwell_quad.csv`) and right triangles
  (`FE_SimplexP`, `mms_maxwell_simplex.csv`). Boundary ids are
  `boundary_1` bottom, `boundary_2` right, `boundary_3` top, `boundary_4`
  left; all four carry the exact data.
- Errors: `L2 = ||E_z,h - E_z||_L2` and
  `H1 = sqrt(L2^2 + ||grad(E_z,h - E_z)||_L2^2)`, integrated over the VTU
  cells with a 4-point Gauss rule (Duffy-collapsed on triangles).
- Expected order: **2 for P1 in L2 and 1 in H1** - the exact solution is
  smooth, so the standard Aubin-Nitsche and Cea estimates apply (Brenner &
  Scott, *The Mathematical Theory of Finite Element Methods*, 3rd ed.,
  chapters 4-5). Checked with `convergence_table.py --error-column l2
  --expect 2.0 --tol 0.2` and `--error-column h1 --expect 1.0 --tol 0.2`.

## EM-MMS-03 - manufactured 2D magnetostatics

- Problem: unit square `[0,1]^2`, magnetostatics with the out-of-plane
  vector potential `A_z`:

  ```
  -div((1/mu) grad A_z) = J_z,    A_z = g on the boundary,
  ```

  in vacuum (`mu_r = 1`, `mu = mu_0 = 4 pi 1e-7 H/m`).
- Exact solution:

  ```
  A_z(x, y) = sin(pi x) sin(pi y) + x
  ```

  The `x` term is harmonic, so

  ```
  J_z = -(1/mu) Delta A_z = (2 pi^2 / mu) sin(pi x) sin(pi y).
  ```

  Like the thermal case, the harmonic offset makes the Dirichlet data
  non-constant and exercises `A_z=<expression>` and `source` together.
- Provenance: same MMS construction as EM-MMS-02; the current density is the
  exact PDE residual of the chosen potential, not a fitted value.
- Solver hooks exercised: `source` (volumetric `J_z` expression) and
  `boundary_conditions[...] = "A_z=<expression>"`.
- Meshes: as EM-MMS-02, quadrilaterals (`mms_magnetostatics_quad.csv`) and
  triangles (`mms_magnetostatics_simplex.csv`).
- Errors: `L2`/`H1` of `A_z` against the exact field, same quadrature as
  EM-MMS-02. The VTU also carries `B_magnitude`, which is not part of the
  norm check.
- Expected order: **2 for P1 in L2 and 1 in H1**, checked with the same
  tolerances as EM-MMS-02.
- Note: the source coefficient is `2 pi^2 / mu_0`, about `1.6e7`, so the
  relative CG tolerance (`1e-12`) keeps the residual-induced solution error
  many orders below the discretization error.

## Tolerance rationale

The order check runs on every consecutive pair, and the coarsest level is
pre-asymptotic (the observed L2 order of the simplex path at `4 -> 8` is
about `1.88`). The `0.2` tolerance accepts that while still rejecting a wrong
source, boundary data or error norm (those leave an O(1) error and an order
near 0).

## Golden files

`reference/*.csv` are the tables produced by the programs in the deal.II
container. They are compared with `compare_csv.py` using
`--atol 1e-12 --rtol 1e-6`:

| File | Columns |
|---|---|
| `mms_maxwell_{quad,simplex}.csv` | `h`, `l2`, `h1`, `order_l2`, `order_h1` |
| `mms_magnetostatics_{quad,simplex}.csv` | `h`, `l2`, `h1`, `order_l2`, `order_h1` |

The `order` columns are log ratios of consecutive errors; they stay well
inside the tolerance because the solvers are deterministic (CG tolerance
`1e-12`).

Regenerate the golden files after an intentional change:

```sh
scripts/dealii-container.sh bash -lc './build-dealii/verify_mms_maxwell build-dealii/verification/electromagnetics && ./build-dealii/verify_mms_magnetostatics build-dealii/verification/electromagnetics && cp build-dealii/verification/electromagnetics/*.csv tests/verification/electromagnetics/reference/'
```

Run only these tests:

```sh
scripts/dealii-container.sh bash -lc 'ctest --test-dir build-dealii -L electromagnetics --output-on-failure'
```
