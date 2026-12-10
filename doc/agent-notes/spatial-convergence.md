# Spatial (mesh) convergence studies (Testing and notebooks)

Background knowledge for agents, referenced from `AGENTS.md`.
Read this when writing or modifying convergence tests or convergence notebooks.

There is **one** engine for spatial convergence, `BoSSS.Solution.Statistic.SpatialConvergenceAnalysis`
(`public/src/L3-solution/BoSSS.Solution.Statistic/SpatialConvergenceAnalysis.cs`); do not write ad-hoc error-computation loops.

- Entry points:
  - in a test driver (solver runs on several meshes): `ConvergenceTest.SolverConvergenceTest(controls, name, ConvergenceTestOptions, expected slopes)`;
  - in a notebook (sessions in the workflow management): `wmg.Sessions.SpatialConvergence()` (BoSSSpad, `SpatialConvergenceExtensions`),
    which returns `Plot2Ddata[,]`; the session table column route is `wmg.hConvergence.Update()`;
  - for fields in memory or loaded from timesteps: `SpatialConvergenceAnalysis.Compute(fields, norms, exactSolutions, ...)`, resp. `LoadFields(...)` for timesteps;
  - temporal convergence is separate: `TemporalConvergenceAnalysis`.
- Reference solution: the exact solution if one is available on every mesh (`AppControl.ExactSolutions`, key `<field>` or, for XDG, `<field>#<species>` which takes precedence;
  delegates are not serialized), otherwise the solution on the finest mesh (experimental convergence, at least 3 meshes; the finest mesh does not appear in the result).
- Norms (`NormType`): `L2`, `L2noMean` (e.g. pressure of incompressible flow) and `H1` are *method-automatic*: the embedded comparison
  (the coarse field is injected into the fine DG space, `FieldInjection`) if the meshes are nested and not curved (`MeshNesting.AreNested`), else the approximate comparison
  (quadrature on one mesh, the other field is evaluated there); the explicit variants `*_embedded` (throw if the meshes are not nested) and `*_approximate` exist.
  H1 is not available against an exact solution.
- XDG fields: the species taking part in the error and in the mean value of `L2noMean` can be chosen (`ConvergenceTestOptions.Species`, `species` of `SpatialConvergence`);
  by default, species in which the field is identically zero and for which no exact solution exists (e.g. the solid of an immersed boundary) are left out, with a warning.
  The same selection applies to all methods (exact, embedded, approximate).
- Mesh size is `GridData.Cells.h_minGlobal` of the (ancestor) grid, DOFs count all species of an XDG field (`SpatialConvergenceAnalysis.MeshSize`, `GetDOFs`).
- Never loosen the tolerances, slopes or intercepts of a convergence test to make it pass (see "Compilation and Test Procedure for Source Code Change" in `AGENTS.md`); regression values must be re-established only by a human decision.
- Details and history: `.agent/kummer/spatial-convergence-refact/` (SPEC, FINDINGS).
