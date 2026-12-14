using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using ilPSP;
using ilPSP.Tracing;
using MPI.Wrappers;
using System;
using System.Linq;

namespace BoSSS.Solution.Statistic {

    /// <summary>
    /// Geometric test whether two meshes are nested (every cell of the fine mesh is contained in one cell of the coarse mesh).
    /// Used to select the embedded or the approximate comparison of DG fields on different meshes
    /// (<see cref="NormType.L2"/>, <see cref="NormType.L2noMean"/>, <see cref="NormType.H1"/>).
    /// </summary>
    public static class MeshNesting {

        /// <summary>
        /// Conservative test whether <paramref name="fine"/> is nested in <paramref name="coarse"/>, i.e. every cell of the fine mesh
        /// lies within one cell of the coarse mesh and the fine cells cover each coarse cell completely.
        /// A false "nested" is the only dangerous outcome (the embedded comparison would inject wrong data), therefore,
        /// any doubt results in `false`:
        /// 1. both meshes must consist of affine-linear (non-curved) cells of one and the same reference element;
        /// 2. each fine cell is assigned to the coarse cell which contains its center;
        /// 3. all vertices of the fine cell must lie in that coarse cell (test in the reference coordinates of the coarse cell, tolerance <paramref name="tol"/>);
        ///    for convex, straight-edged cells, this proves that the fine cell is contained in the coarse one;
        /// 4. for each coarse cell, the volumes of its fine cells must sum up to its own volume (relative tolerance <paramref name="tol"/>),
        ///    which excludes gaps, overlaps and different domains.
        /// </summary>
        /// <remarks>
        /// Collective call (MPI). If the center of any fine cell cannot be found on the local part of the coarse mesh in an MPI-parallel run,
        /// the meshes are most likely distributed differently across the MPI ranks; this configuration is not supported for the comparison
        /// of fields on different meshes and a <see cref="NotSupportedException"/> is thrown on **all** ranks.
        /// In a serial run, the same situation means that the fine mesh is not contained in the coarse one (result: false).
        /// </remarks>
        public static bool AreNested(GridData fine, GridData coarse, double tol = 1.0e-10) {
            using(var tr = new FuncTrace()) {
                if(fine.SpatialDimension != coarse.SpatialDimension)
                    return false;
                int D = fine.SpatialDimension;
                int MpiSize = fine.MpiSize;

                // 1. reference elements and curvature
                // ===================================
                bool localReject = false;
                if(fine.iGeomCells.RefElements.Length != 1 || coarse.iGeomCells.RefElements.Length != 1
                    || fine.iGeomCells.RefElements[0].GetType() != coarse.iGeomCells.RefElements[0].GetType()) {
                    localReject = true;
                }
                int Jf = fine.iGeomCells.NoOfLocalUpdatedCells;
                int Jc = coarse.iGeomCells.NoOfLocalUpdatedCells;
                for(int j = 0; j < Jf && !localReject; j++) {
                    if(!fine.iGeomCells.IsCellAffineLinear(j))
                        localReject = true;
                }
                for(int j = 0; j < Jc && !localReject; j++) {
                    if(!coarse.iGeomCells.IsCellAffineLinear(j))
                        localReject = true;
                }
                if(localReject.MPIOr()) {
                    tr.Info("not nested: curved cells or different/multiple reference elements");
                    return false;
                }

                // 2. fine cell centers -> coarse cells
                // ====================================
                var Kref = fine.iGeomCells.RefElements[0];
                var KrefC = coarse.iGeomCells.RefElements[0];
                MultidimensionalArray Centers = MultidimensionalArray.Create(Jf, 1, D);
                if(Jf > 0)
                    fine.TransformLocal2Global(Kref.Center, 0, Jf, Centers, 0);
                int[] Fine2Coarse = new int[Jf];
                var cl = new CellLocalization(coarse);
                cl.LocalizePointsWithinGrid(Centers.ResizeShallow(Jf, D), Fine2Coarse, out int NoOfUnassigned);
                int TotNoOfUnassigned = NoOfUnassigned.MPISum();
                if(TotNoOfUnassigned > 0) {
                    if(MpiSize > 1)
                        throw new NotSupportedException($"{TotNoOfUnassigned} cell centers of the fine mesh could not be located on the local part of the coarse mesh; "
                            + "most likely, the meshes are distributed differently across MPI ranks; spatial convergence comparison is not supported for this configuration.");
                    tr.Info($"not nested: {TotNoOfUnassigned} cell centers of the fine mesh are outside of the coarse mesh");
                    return false;
                }

                // 3. vertices of fine cells within the coarse cell
                // ================================================
                var Verts = Kref.Vertices;
                int NV = Verts.NoOfNodes;
                var GlobVerts = MultidimensionalArray.Create(1, NV, D);
                var LocVerts = MultidimensionalArray.Create(NV, D);
                double[] pt = new double[D];
                double[] VolSum = new double[Jc];
                for(int j = 0; j < Jf && !localReject; j++) {
                    int jC = Fine2Coarse[j];
                    fine.TransformLocal2Global(Verts, j, 1, GlobVerts, 0);
                    coarse.TransformGlobal2Local(GlobVerts.ExtractSubArrayShallow(0, -1, -1), LocVerts, jC, null);
                    for(int iv = 0; iv < NV; iv++) {
                        for(int d = 0; d < D; d++)
                            pt[d] = LocVerts[iv, d];
                        if(!KrefC.IsWithin(pt, tol)) {
                            localReject = true;
                            break;
                        }
                    }
                    VolSum[jC] += fine.iGeomCells.GetCellVolume(j);
                }

                // 4. volume balance
                // =================
                for(int jC = 0; jC < Jc && !localReject; jC++) {
                    double VolC = coarse.iGeomCells.GetCellVolume(jC);
                    if(Math.Abs(VolSum[jC] - VolC) > tol * VolC)
                        localReject = true;
                }

                bool nested = !localReject.MPIOr();
                tr.Info(nested ? "meshes are nested" : "not nested: fine cell not within coarse cell, or volume mismatch");
                return nested;
            }
        }
    }
}
