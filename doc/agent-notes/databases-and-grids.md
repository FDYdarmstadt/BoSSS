# BoSSS databases and grids

Background knowledge for agents, referenced from `AGENTS.md`.
Read this when working on database IO, saving/loading fields, restarts, or on meshes/grids.

## BoSSS databases

- are designed to support parallel IO, i.e., each MPI process writes only the part of the data which belongs to its own MPI rank
- if data is loaded in parallel, the data is re-distributed according to the current GlobalID-permutation (`BoSSS.Foundation.Grid.IGridData.CurrentGlobalIdPermutation`)
- inside a database GUIDs are used to give unique names to files
- a database can be created/opened using `BoSSS.Foundation.IO.DatabaseInfo.CreateOrOpen`
- the idea of a database is not to save only final or intermediate results, but also all settings and inputs which went into a simulation, as well as additional metadata
- if a database is used, every solver creates, upon startup, a session directory, where most meta-data is logged.
    This can be:
      - the control object
      - profiling and tracing information
      - a log of which time-steps were saved in the respective session
      - the serialization of the `SessionInfo` object
- IO architecture for fields, i.e., how DG fields are saved and re-created (`DGField_IO.cs`, `XDGField_IO.cs`, `LevelSet_IO.cs`, `LevelSetTracker_IO.cs`,
  `DatabaseDriver_TimeStep.cs` in `public/src/L2-foundation/`):
  - a timestep (`TimestepInfo`) stores, for each field, an **initializer** object (`DGField.FieldInitializer`, `DGField.Initializer`) which describes how to re-create
    the field (type, `Identification`, basis, and, for XDG fields, the level-set tracker and its level sets), plus the DG coordinates of all fields, per cell, tagged by the GlobalID;
    the initializers are serialized with Newtonsoft.Json (BSON), with `TypeNameHandling.Auto`, i.e., derived initializer types are written with their (assembly-qualified) type name;
    for loading, tools such as BoSSSpad must therefore be able to load the assembly which defines a custom initializer type.
  - a field must return the **same** initializer object (reference-equals) each time `Initializer` is called;
    initializers of dependent objects (basis, tracker, level sets) are referenced from the initializers of the fields which use them.
  - on loading (`ITimestepInfo.Fields`, `DatabaseDriver.LoadFields`), all initializers of a timestep are processed with one `IInitializationContext`,
    which acts as a cache with the initializers as keys (`Equals`/`GetHashCode` of the initializers, i.e., value equality after deserialization):
    this is how, e.g., all re-loaded XDG fields of a timestep end up on one `LevelSetTracker` and its level sets;
    thus, `Initialize(c)` must first check the context (`c.TryGetValue`), and `Equals`/`GetHashCode` of a custom initializer must cover all of its data.
  - the DG coordinates are loaded by `DGField.LoadData`, which finds the data of a field by its `Identification` (the first match, if the name occurs several times);
    the level-set tracker of re-loaded XDG fields is updated (`UpdateTracker`) after its level sets are loaded.
  - a timestep can only be saved if all fields it depends on (e.g. the level sets of an XDG field) are among the saved fields, and if they all live on the same grid;
    the grid itself must be saved to the database before (`IDatabaseDriver.SaveGrid`, if `GridExists` is false), since it is loaded by its GUID.
  - a derived initializer class must **not** be decorated with `[DataContract]` unless all inherited members are `[DataMember]`s, otherwise inherited members are not serialized.

## Grids, meshes

- BoSSS supports two fundamentally different types of meshes:
  - standard ("classic") meshes (`BoSSS.Foundation.Grid.Classic.GridCommons`), where each cell can be described as a transformation from a reference cell
  - aggregated meshes, where each cell is a union of several standard cells
  - therefore, the common interfaces `IGridData`, `ILogicalCellData`, `ILogicalEdgeData`, `IGeometricalCellsData` and `IGeometricalEdgeData` 
    are abstractions over both types of meshes
    - logical cells can be clusters of geometrical cells (via `ILogicalCellData.AggregateCellToParts`); 
      for a standard mesh, there is a 1:1 mapping between logical and geometrical cells
    - a GlobalID and a global index are always assigned to logical cells, while geometrical cells only have a local index
    - for a logical cell, there is one set of DG/XDG coordinates, which correspond to one row of the matrix `DGField.Coordinates`;
      So for all geometrical cells which belong to a logical cell, the same DG coordinates are used.
  - Aggregate meshes are currently mostly used for the multigrid architecture, where the coarse grid is an aggregated mesh of the fine grid. 
