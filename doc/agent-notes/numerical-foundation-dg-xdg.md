# Numerical foundation: DG and XDG

Background knowledge for agents, referenced from `AGENTS.md`.
Read this when working on DG fields, XDG fields, the `LevelSetTracker`, species, or cell agglomeration.

- discontinuous Galerkin (DG)
  - the essential base classes are `BoSSS.Foundation.DGField` and `BoSSS.Foundation.Basis`
  - mathematically, a DG field is given as 
    \[
       u_h(\mathbf{x}) = \sum_{j = 0,n = 0}^{J,N_p} \tilde{u}_{j,n} \phi_{j,n}(\mathbf{x}),
    \]
    where $ \tilde{u}_{j,n} $ are the DG coefficients for cell $ j $,
    $ n $ is the mode index, $ N_p $ is the number of polynomials of absolute degree p in the respective spatial dimension,
    and \(\phi_{j,n}(\mathbf{x})\) are the basis functions associated with the cell.
    - the mathematical support of $ \phi_{j,n} $ is the cell $ K_j $; outside the cell it is zero.
      This restriction is, however, not implemented in the code; 
      There, only the sum over $ n $ for the respective cell $ j $ is performed,
      effectively restricting the basis functions to their associated cell.
    - $ \tilde{u}_{j,n} $ can be accessed through the `DGField.Coordinates` matrix, 
      where the row index corresponds to the cell $ j $ and the column index corresponds to the mode $ n $.
  - a linear (single number) index into the coordinates of multiple DG fields 
    is defined by the `UnsetteledCoordinateMapping` and `CoordinateMapping` classes.
    It allows to translate back-and-forth between the linear index and a tuple of a field index 
    (e.g., velocity components and pressure for a Navier-Stokes problem), a cell index and a mode index.
  - a linear view of the coordinates of multiple DG fields can be obtained using the `CoordinateVector` class
- eXtended Discontinuous Galerkin (XDG)
  - XDG is a method to solve PDEs on domains which are split into sub-domains (aka. phases, aka. species) by interfaces,
    which are described as zero-sets of level-set functions (`LevelSet` objects, resp., `ILevelSet` objects);
    for sake of simplicity, the level-set function is very often just called "level set".
  - a key object is the `LevelSetTracker`
    - it detects cut, near and far cells, i.e., cells which are cut by the interface, cells which are close to the interface, and cells which are far away from the interface
      this is stored in `LevelSetTracker.Regions`
    - the width of the near-band is given by `LevelSetTracker.NearRegionWidth`
    - after a level-set has been updated, the `LevelSetTracker` must be informed about this change by calling `LevelSetTracker.UpdateTracker(...)`
      - this will trigger a re-computation of the cut-cell information and is therefore expensive and should be done only when necessary.
        Typical points to call it are, e.g., after a time-step has been completed or at the individual stages of a Runge-Kutta scheme.
    - after a time-step has been completed, also `LevelSetTracker.PushStacks` should be called to freeze the current state.
      - the history stacks (e.g., `LevelSetTracker.RegionsHistory`, `LevelSetTracker.LevelSetHistories`) use an 
        un-conventional indexing scheme, see also `LevelSetTracker.HistoryStack{T}`:
        - the most-recent (aka. current, `LevelSetTracker.HistoryStack{T}.Current`) state is at index 1; this is the time-level on which work is currently done, 
          i.e., it might change every time the `UpdateTracker` method is called;
        - historic indices are 0, -1, -2, ..., where lower indices correspond to older states; in the current architecture, 
          these are considered to be frozen and do not change anymore.
    - from a user side, the species is identified either by a `SpeciesId` or by a Species name (string, usually a single character);
      - during operator definition, when no `LevelSetTracker` is known, typically strings should be used.
  - in the context of XDG, the "full" cell $ K_j $ is called "background cell".
    for a species $ s $, the part $ K_{j,s} := \{ x \in K_j ; x \text{ is in species } s \} $ is called the cut-cell.
  - an `XDGBasis` requires a `LevelSetTracker` 
  - the `XDGField`s store the DG coordinates for each species in the cut cells and the near cell;
    the ordering of species is internally defined by the level-set tracker and 
    can be accessed via `LevelSetTracker.GetNoOfSpecies(int,out ReducedRegionCode)` and `LevelSetTracker.GetSpeciesIndex(ReducedRegionCode, SpeciesId)`.
  - for XDG fields, the coordinate vector becomes sparse:
    - the coordinate matrix is $J \times N_p N_\text{species}$, where $J$ is the number of cells and $ N_\text{species} $ 
      is the number of all species.
    - the sparsity arises because not all species are present in every cell; for cells where a species is absent, 
      the corresponding block of coordinates is effectively zero.
    - therefore, also the coordinate vector becomes sparse and matrices have rows which are completely zero
  - For efficient storage of operator matrices in the context of XDG, 
    the `IBlockPartitioning` interface is used to define the block structure of the operator matrices.
    Here, each block corresponds to one cell. The sub-blocking within cells is highly repetitive, 
    therefore the concept of block types is introduced: e.g., un-cut cells might be block type 0, and cut cells might be block type 1.
    Then, only two types of sub-blocks must be stored, instead of a different sub-blocking for each cell.
  - Zero rows and columns are eliminated when a `MultigridOperator` is constructed.
  - an essential ingredient for numerical stability is cell agglomeration, where cut cells beyond a certain threshold
    are joined with a neighbor cell
    - see `BoSSS.Foundation.XDG.XDifferentialOperatorMk2.AgglomerationThreshold`, `BoSSS.Solution.Control.AppControlSolver.AgglomerationThreshold`
    - the agglomeration is performed only in an algebraic fashion, see:
      - see `BoSSS.Foundation.XDG.MultiphaseCellAgglomerator.ManipulateMatrixAndRHS{M, T}`
      - the procedure is discussed in `public/doc/handbook/XDGagglomeration/XDGagglomeration.ipynb`
