# Reference fixtures

Small, deterministic golden files used by the verification harness (CTest
`contracts` label). Large meshes and solver outputs are generated, not
committed (see `docs/verification.md`).

## Files

| File | Columns | Purpose |
|---|---|---|
| `convergence.csv` | `h`, `error` | Convergence table for a second-order (`p = 2`) method. Consecutive row pairs halve `h` and quarter `error`, so the observed order is 2.0. Used by `scripts/convergence_table.py`. |
| `probe_result.csv` | `point`, `x`, `displacement` | Golden probe/result table. Used by `scripts/compare_csv.py` (passing comparison). |
| `probe_result_mismatch.csv` | `point`, `x`, `displacement` | Deliberately wrong last-row displacement. Used by the CTest case that confirms `compare_csv.py` detects a mismatch. |

## Tolerances

`scripts/compare_csv.py` compares numeric columns with an absolute tolerance
(`--atol`, default `1e-12`) and a relative tolerance (`--rtol`, default
`1e-9`). A value passes when `|a - b| <= atol + rtol * |b|`. Non-numeric
columns must match exactly.

## Updating a golden file

1. Regenerate the value from a trusted source (analytical solution, MMS, or a
   reviewed solver run).
2. Record the source, mesh, and solver options in `docs/verification.md` (or the
   case's evidence record).
3. Update the CSV and keep the diff small and reviewable.
