# Parallelization and dense linear algebra

Background knowledge for agents, referenced from `AGENTS.md`.
Read this when working on MPI/multithreaded code, global/local indexing, or dense matrices.

## Parallelization of the BoSSS code

The code has a hybrid parallelization, i.e. MPI and Multithreading 
- regarding multithreading:
  - for the C#-code, the .NET TPL (Task Parallel Library) library is used
  - in native libraries, OpenMP is used, where applicable
  - a wrapper around TPL is used, via functions `ilPSP.Environment.Parallel*`, 
    see file `public/src/ilPSP/layer_1.2-ilPSP/ilPSP/Environment.cs` ; this should e.g., 
    guarantee that serial BLAS is used when 
    called from within a TPL thread
  - the number of threads (per MPI process) can be controlled via the environment variable `OMP_NUM_THREADS`; this 
    is also used to determine the number of TPL threads
  - for debugging, a single thread is preferable
- regarding MPI parallelization
  - Regarding general indexing,
    one must distinguish between global and local indices (e.g., numerical cells, matrix rows and columns):
    - global: typically of type `long`, unique across all MPI processes
    - local: typically of type `int`, can be converted to a global index by adding a per-process offset `i0`
    - the conversion between those indices is performed by `IPartitioning` objects, e.g.,
      - `IGridData.CellPartitioning` for the cells of the current grid/mesh, see `public/src/L2-foundation/BoSSS.Foundation/IGridData.cs`
      - `ISparseMatrix.RowPartitioning`, `ISparseMatrix.ColPartitioning`, see `public/src/ilPSP/layer_1.2-ilPSP/ilPSP/ISparseMatrix.cs`
    - to identify cells (in particular, logical cells, see [databases-and-grids.md](./databases-and-grids.md)) when the grid is, e.g., re-distributed among MPI processes or when cells are re-sorted to improve data locality,
      a GlobalID (itself a `long`) is assigned to each cell (see `BoSSS.Foundation.Grid.ILogicalCellData.GetGlobalID`,
      `BoSSS.Foundation.Grid.IGridData.CurrentGlobalIdPermutation`, `BoSSS.Foundation.Grid.Classic.Element.GlobalID`);
      while the global and the local index of a cell can change, the GlobalID is unique and constant for each cell.

## Dense linear algebra

- for any kind of multidimensional array of double-values (aka "tensors"), the `MultidimensionalArray` class should be used
  - especially for matrices, 2D `MultidimensionalArray` instances should be preferred
  - for acting as matrices, the `MultidimensionalArray` implements the `IMatrix` interface; if the `MultidimensionalArray` is not of rank 2, 
    i.e., a matrix, most `IMatrix` implementations in `MultidimensionalArray` throw an exception
  - Linear algebra and utility functions for manipulating matrices can be found in the static class `IMatrixExtensions`
- instead of using extensive summation loops, utilize `MultidimensionalArray.Multiply`
