# ADR 0007: Verification-first module promotion

- Status: Accepted
- Date: 2026-12-07

## Context

ADR 0006 defines a modular workbench and states that a module is labelled
`prototype` only when it has a working end-to-end path, and `planned`
otherwise. The coverage study (`docs/ansys-coverage.md`) also calls for a
regression suite, manufactured solutions and benchmark discipline, but the
acceptance gate was not explicit.

Without a shared gate, modules can be promoted based on a single demo mesh or
a visually plausible contour plot. That is risky for a FEM workbench: wrong
units, swapped boundary ids, missing convergence, or an incorrect constitutive
term can all produce plausible-looking pictures.

## Decision

1. **Verification is mandatory for promotion.** A module may move from
   `planned` to `prototype` only after the verification cases defined for that
   module in `docs/verification.md` pass at the declared tolerances.
2. **Every module carries a verification matrix.** The matrix lists at least
   one analytical or method-of-manufactured-solutions case, one regression
   check, and (where a reference exists) one benchmark or cross-code
   comparison. The matrix also records the expected tolerance and the evidence
   artifact (test name, CSV, VTU, or convergence table).
3. **Evidence is automated where practical.** Verification cases are committed
   as fixtures/tests under `tests/` and run in CI. Cases that require licensed
   tools, HPC resources, or long runtimes are recorded as manual gates with a
   reproducible command and a stored reference result.
4. **Regressions block promotion.** A module that regresses on a previously
   passing verification case is treated as `planned` for release purposes until
   the regression is fixed or the reference is deliberately updated with a
   documented reason.
5. **Labels are factual.** `ModuleStatus::prototype` means "end-to-end path
   works and the verification matrix passes". `ModuleStatus::planned` means
   anything else, including demos that have not been verified.
6. **Cross-code comparisons are diagnostic, not authoritative.** ANSYS,
   Code_Aster, CalculiX, FEniCS or OpenFOAM results may be used as reference
   data, but the tolerance and the source (version, mesh, model options) must
   be recorded. A comparison without recorded provenance is not a verification
   case.

## Consequences

- `docs/verification.md` becomes the source of truth for module acceptance.
- New solver backends must ship tests, fixtures, and reference numbers together
  with the implementation.
- CI needs a contracts job (always), a deal.II job (opt-in / container), and
  module-specific verification jobs as modules land.
- Promotion decisions are reviewable: a PR that changes a module to
  `prototype` must link to the passing verification evidence.
- The first structural module will take longer to label as `prototype`, but
  later modules reuse the same harness, fixtures and reporting format.
