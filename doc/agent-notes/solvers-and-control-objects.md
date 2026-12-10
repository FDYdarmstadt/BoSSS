# BoSSS applications and solvers

Background knowledge for agents, referenced from `AGENTS.md`.
Read this when writing or modifying a solver application, its control object, or its life cycle.

A BoSSS solver app typically contains the following parts:
- a main class, which is derived from, e.g.,
  - `BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater{T}`, see `public/src/L3-solution/BoSSS.Solution.LevelSetTools/SolverWithLevelSetUpdater/SolverWithLevelSetUpdater.cs`
  - `BoSSS.Solution.XdgTimestepping.XdgApplicationWithSolver{T}`, see `public/src/L3-solution/BoSSS.Solution.XdgTimestepping/ApplicationWithSolver.cs`
  - `BoSSS.Solution.Application{T}`, see `public/src/L3-solution/BoSSS.Solution/Application.cs`
  - these abstract base-classes 
    - define standard methods, e.g., 
      - for the instantiation of the spatial operator
      - initialization of DG fields
      - calling the actual solver routine
- the control object class, which describes what the solver should do
  - a class derived from `BoSSS.Solution.Control.AppControl`
  - it contains, e.g.,
    - initial data (`AppControl.InitialValues`)
    - boundary values (`AppControl.BoundaryValues`)
    - exact solutions (if available, for benchmark computations, `AppControl.ExactSolutions`)
    - in-situ post-processing-modules, which are executed during the simulation (`AppControl.PostprocessingModules`)
    - path to database, where to save/load data to/from
    - which grid to load
    - linear solver configuration
  - the control object is supposed to be serializable, so that it can be stored in a JSON file (see methods `AppControl.Serialize`, `AppControl.Deserialize`).
    Values given as delegates (e.g. `AddExactSolution(string, Func<...>)`, `InitialValues_Evaluators`) are a convenience/backward-compatibility
    feature and are **not** serialized; only `IBoundaryAndInitialData` objects (e.g. `Formula`) survive a save/load of the control object.
  - species-specific values for XDG fields (multiphase solvers): in the dictionaries of the control object which are keyed by field name
    (`InitialValues`, `ExactSolutions`, the evaluators of `BoundaryValues`, ...), the key `<field>#<species>` (e.g. `VelocityX#A`)
    denotes the value of field `<field>` in species `<species>`, while a plain key `<field>` applies to all species.
    **`<field>#<species>` takes precedence over `<field>`**; this rule is implemented by the `GetValueOrDefault(..., FieldName, SpeciesName)`
    extensions in `public/src/L3-solution/BoSSS.Solution/AppControlExtensions.cs` (fallback: zero), which should be used instead of ad-hoc lookups;
    for boundary values, `IncompressibleMultiphaseBoundaryCondMap.BndyModify` expands `<field>` into `<field>#<species>` where the latter is missing.
  - Unfortunately, many solvers currently ignore the members noted above and define their own ad-hoc constructions; this also should be fixed in dedicated refactoring sessions
- life cycle of a solver object (`BoSSS.Solution.Application{T}`, see `Application.RunSolverMode`), i.e., the order in which the virtual methods
  that a solver typically overrides are called:
  1. `Init(control)`: only stores the control object;
  2. `SetUpEnvironment()`: MPI, database and session (if `AppControl.savetodb` and a database path are set), grid (`CreateOrLoadGrid`, saved to the database),
     then `CreateFields()`, which creates the DG fields and the level-set tracker and registers the fields;
  3. `SetInitial(t)` (resp. `LoadRestart(...)` if `AppControl.RestartInfo` is set);
  4. `CreateEquationsAndSolvers(null)`, then `AfterSolverCreation(...)`;
  5. initial value IO: `PlotCurrentState` (if `AppControl.ImmediatePlotPeriod` > 0) and `SaveToDatabase` for timestep 0;
  6. main loop, for `i = 1, 2, ...` as long as the number of timesteps, the end time and `TerminationKey` allow:
     `RunSolverOneStep(i, t, dt)` (returns the actual timestep size), then `SaveApplicationToDatabase(i, t, runNextLoop, ...)`,
     which calls `SaveToDatabase` every `AppControl.saveperiod` steps and always for the last step (`runNextLoop == false`),
     then `PlotCurrentState` every `AppControl.ImmediatePlotPeriod` steps;
  7. evaluation of queries; `Dispose()` (solver objects are `IDisposable`).
- fields of a solver object:
  - `RegisteredFields`: all fields known to the solver, e.g., for setting initial values in `SetInitial`;
  - `IOFields`: the fields which are saved by `SaveToDatabase` (via `GetCurrentTimestepInfo`) and plotted; 
    both are filled by `Application.RegisterField(...)` (some solvers, e.g. `ApplicationWithIDT`, fill the lists directly);
    registering a field twice into `IOFields` saves it twice.
- `Application{T}` assumes that the grid of a solver object is fixed for its entire lifetime;
  if a different grid is needed, it is preferable to create a new solver object instead of changing the grid of an existing one.
