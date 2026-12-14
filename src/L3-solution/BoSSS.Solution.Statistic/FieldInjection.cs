using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.XDG;
using ilPSP;
using ilPSP.Utils;
using MPI.Wrappers;
using System;
using System.Collections.Generic;
using System.Linq;

namespace BoSSS.Solution.Statistic {

    /// <summary>
    /// Injection of DG/XDG fields from a coarse mesh into the DG/XDG space of a fine mesh, which is nested in the coarse one (see <see cref="MeshNesting.AreNested"/>);
    /// the basis of the embedded comparison (<see cref="NormType.L2_embedded"/> etc., see <see cref="SpatialConvergenceAnalysis"/>)
    /// and of the arithmetics of fields on different meshes (<see cref="DGField_Arithmetic"/>).
    /// </summary>
    public static class FieldInjection {

        /// <summary>
        /// Injects <paramref name="coarse"/> into the DG/XDG space of <paramref name="fine"/> (same basis, same type); the result is a new field.
        /// </summary>
        /// <param name="coarse">field on the coarse mesh</param>
        /// <param name="fine">field on the fine mesh, which defines the target space (e.g. the reference solution)</param>
        /// <param name="Fine2Coarse">cell mapping, see <see cref="ComputeFine2CoarseMap"/></param>
        /// <param name="name">identification of the injected field</param>
        public static DGField Inject(DGField coarse, DGField fine, int[] Fine2Coarse, string name) {
            if(fine.GetType() != coarse.GetType())
                throw new NotSupportedException($"type mismatch: coarse field is '{coarse.GetType().Name}', fine field is '{fine.GetType().Name}'");
            if(coarse.Basis.Degree != fine.Basis.Degree)
                throw new NotSupportedException($"degree mismatch: coarse field: {coarse.Basis.Degree}, fine field: {fine.Basis.Degree}");

            if(fine is XDGField xFine) {
                var injected = new XDGField(xFine.Basis, name);
                InjectXDGField(Fine2Coarse, injected, (XDGField)coarse);
                return injected;
            } else if(fine is SinglePhaseField sFine) {
                var injected = new SinglePhaseField(sFine.Basis, name);
                InjectDGField(Fine2Coarse, injected, (SinglePhaseField)coarse);
                return injected;
            } else {
                throw new NotSupportedException("DG field type '" + fine.GetType().FullName + "' not supported, Identification is '" + fine.Identification + "'");
            }
        }

        /// <summary>
        /// Injects an XDG field from a coarse grid to a fine grid.
        /// </summary>
        public static XDGField InjectXDGField(int[] Fine2Coarse, XDGField injected, XDGField cors_field, CellMask subGrd = null) {
            
            var trk = injected.Basis.Tracker;

            foreach (var spc in trk.SpeciesIdS) {
                var grd = trk.Regions.GetSpeciesMask(spc);

                InjectDGField(Fine2Coarse,
                    injected.GetSpeciesShadowField(spc),
                    cors_field.GetSpeciesShadowField(spc),
                    subGrd == null ? grd : grd.Intersect(subGrd));
            }
            return injected;
        }

        /// <summary>
        /// Creates a mapping between the cells of a coarse grid and a fine gird.
        /// </summary>
        /// <param name="ctxFine">Fine resolution grid.</param>
        /// <param name="ctxCoarse">Coarse resolution grid.</param>
        /// <param name="Fine2CoarseMap">
        /// For each cell in 
        /// </param>
        public static void ComputeFine2CoarseMap(GridData ctxFine, GridData ctxCoarse, out int[] Fine2CoarseMap) {

            int Jf = ctxFine.Grid.NoOfUpdateCells;
            Fine2CoarseMap = new int[Jf];

            int D = ctxFine.Grid.SpatialDimension;
            MultidimensionalArray Centas = MultidimensionalArray.Create(Jf, 1, D);

            for(int j = 0; j < Jf; ) {
                int Len = ctxFine.Cells.GetNoOfSimilarConsecutiveCells(CellInfo.AllOn, j, Jf - j);
                ctxFine.TransformLocal2Global(ctxFine.Cells.GetRefElement(j).Center, j, Len, Centas, j);
                j += Len;
            }

            CellLocalization cl = new CellLocalization(ctxCoarse);
            int NoOfUnassigned;
            cl.LocalizePointsWithinGrid(Centas.ResizeShallow(Jf,D), Fine2CoarseMap, out NoOfUnassigned);

            // collective check: an exception on only some of the MPI ranks would deadlock the others
            int TotNoOfUnassigned = NoOfUnassigned.MPISum();
            if(TotNoOfUnassigned > 0) {
                if(ctxFine.MpiSize > 1)
                    throw new NotSupportedException($"{TotNoOfUnassigned} cell centers of the fine mesh could not be located on the local part of the coarse mesh; "
                        + "either the meshes are not nested, or they are distributed differently across the MPI ranks (the latter is not supported for the comparison of fields on different meshes).");
                else
                    throw new ArgumentException($"{TotNoOfUnassigned} cell centers of the fine mesh could not be located in the coarse mesh; the meshes are not nested.");
            }
        }


        /// <summary>
        /// Injects a DG field from a coarser grid to a fine grid.
        /// </summary>
        public static void InjectDGField(int[] CellIdxFine2Coarse, ConventionalDGField onFineGrid, ConventionalDGField onCoarseGrid, CellMask subGrd = null) {
            if(subGrd == null)
                subGrd = CellMask.GetFullMask(onFineGrid.GridDat);
            if (onFineGrid.Basis.GridDat.iGeomCells.RefElements.Length != 1)
                throw new NotImplementedException("todo");
            var QR = onFineGrid.Basis.GridDat.iGeomCells.RefElements[0].GetQuadratureRule(onFineGrid.Basis.Degree * 2);
            if(!object.ReferenceEquals(subGrd.GridData, onFineGrid.GridDat))
                throw new ArgumentException();

            int N = onFineGrid.Basis.Length;
            int K = QR.NoOfNodes;
            int D = onFineGrid.Basis.GridDat.SpatialDimension;
            
            NodeSet xi = QR.Nodes;                                           // quadrature nodes in local coordsys. of cell to extrapolate TO
            //MultidimensionalArray eta = MultidimensionalArray.Create(K, D);  // quadrature nodes in local coordsys. of cell to extrapolate FROM
            MultidimensionalArray tmp = MultidimensionalArray.Create(K, D);  // quadrature nodes in global coordinates
            MultidimensionalArray a = MultidimensionalArray.Create(K, N);

            for (int n = 0; n < N; n++) {
                onFineGrid.Basis.Polynomials[0][n].Evaluate(a.ExtractSubArrayShallow(-1, n), xi);
                for (int k = 0; k < K; k++)
                    a[k, n] *= QR.Weights[k];
            }
            MultidimensionalArray v = MultidimensionalArray.Create(K, N);
            MultidimensionalArray[] v_ = new MultidimensionalArray[N];
            for (int n = 0; n < N; n++)
                v_[n] = v.ExtractSubArrayShallow(-1, n);

            double[,] eps = new double[N, N];
            double[] u2 = new double[N];
            double[] u1 = new double[N];

            //double[] ooScales = m_context.GridDat.OneOverSqrt_AbsDetTransformation;

            IGridData ctxFine = onFineGrid.Basis.GridDat;
            IGridData ctxCors = onCoarseGrid.Basis.GridDat;

            var ooScalesFine = ctxFine.ChefBasis.Scaling;
            var ooScalesCors = ctxCors.ChefBasis.Scaling;


            foreach (var chunk in subGrd) {
                for (int j = chunk.i0; j < chunk.JE; j++) {

                    int _1 = CellIdxFine2Coarse[j]; // cell to extrapolate FROM (on coarse grid)
                    int _2 = j;                     // cell to extrapolate TO   (on fine grid)

                    int iKref_1 = ctxCors.iGeomCells.GetRefElementIndex(_1);
                    int iKref_2 = ctxFine.iGeomCells.GetRefElementIndex(_2);

                    if (!ctxCors.iGeomCells.IsCellAffineLinear(_1))
                        throw new NotImplementedException("todo");
                    if (!ctxFine.iGeomCells.IsCellAffineLinear(_2))
                        throw new NotImplementedException("todo");
                    
                    
                    // get DG coordinates
                    onCoarseGrid.Coordinates.GetRow(_1, u1);


                    // transform quad. nodes from cell 2 (extrapolate to) to cell 1 (extrapolate FROM)
                    ctxFine.TransformLocal2Global(xi, tmp, _2);
                    NodeSet eta = new NodeSet(ctxFine.iGeomCells.GetRefElement(_2), K, D, false);
                    ctxCors.TransformGlobal2Local(tmp, eta, _1, null);
                    eta.LockForever();

                    // evaluate Polynomials of cell 1 (fine)
                    v.Clear();
                    for(int n = 0; n < N; n++) {
                        if(n < onCoarseGrid.Basis.Length)
                            onCoarseGrid.Basis.Polynomials[iKref_1][n].Evaluate(v_[n], eta);
                        else
                            v_[n].Clear();
                    }

                    // perform quadrature
                    double scale = ooScalesCors[_1] / ooScalesFine[_2];
                    for (int m = 0; m < N; m++) {
                        for (int n = 0; n < N; n++) {
                            double eps_m_n = 0;
                            for (int k = 0; k < K; k++) {
                                eps_m_n += a[k, m] * v[k, n];
                            }
                            eps[m, n] = eps_m_n * scale;
                        }
                    }

                    // new DG coordinates
                    for (int m = 0; m < N; m++) {
                        double u2_m = 0;
                        for (int n = 0; n < N; n++) {
                            u2_m += eps[m, n] * u1[n];
                        }
                        u2[m] = u2_m;
                    }

                    // set DG coordinates
                    onFineGrid.Coordinates.SetRow(_2, u2);
                }
            }
        }
    }
}
