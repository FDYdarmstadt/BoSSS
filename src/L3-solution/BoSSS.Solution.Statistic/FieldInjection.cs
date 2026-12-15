using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Quadrature;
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
        /// <param name="extrapolateMissingSpecies">XDG fields only, see <see cref="InjectXDGField"/></param>
        public static DGField Inject(DGField coarse, DGField fine, int[] Fine2Coarse, string name, bool extrapolateMissingSpecies = false) {
            if(fine.GetType() != coarse.GetType())
                throw new NotSupportedException($"type mismatch: coarse field is '{coarse.GetType().Name}', fine field is '{fine.GetType().Name}'");
            if(coarse.Basis.Degree != fine.Basis.Degree)
                throw new NotSupportedException($"degree mismatch: coarse field: {coarse.Basis.Degree}, fine field: {fine.Basis.Degree}");

            if(fine is XDGField xFine) {
                var injected = new XDGField(xFine.Basis, name);
                InjectXDGField(Fine2Coarse, injected, (XDGField)coarse, null, extrapolateMissingSpecies);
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
        /// <param name="Fine2Coarse">cell mapping, see <see cref="ComputeFine2CoarseMap"/></param>
        /// <param name="injected">output: the field on the fine mesh</param>
        /// <param name="cors_field">the field on the coarse mesh</param>
        /// <param name="subGrd">optional restriction to a subset of the fine cells</param>
        /// <param name="extrapolateMissingSpecies">
        /// If the interfaces are at different positions on the two meshes, a fine cell may contain a species which is not present in its coarse parent cell;
        /// the injection would yield zero there.
        /// If true, the polynomial of the nearest (by cell center) coarse cell which contains the species is extrapolated into such a fine cell instead,
        /// see <see cref="ExtrapolateMissingSpecies"/>.
        /// </param>
        public static XDGField InjectXDGField(int[] Fine2Coarse, XDGField injected, XDGField cors_field, CellMask subGrd = null, bool extrapolateMissingSpecies = false) {
            
            var trk = injected.Basis.Tracker;

            foreach (var spc in trk.SpeciesIdS) {
                var grd = trk.Regions.GetSpeciesMask(spc);

                InjectDGField(Fine2Coarse,
                    injected.GetSpeciesShadowField(spc),
                    cors_field.GetSpeciesShadowField(spc),
                    subGrd == null ? grd : grd.Intersect(subGrd));

                if(extrapolateMissingSpecies)
                    ExtrapolateMissingSpecies(Fine2Coarse, injected, cors_field, spc, subGrd == null ? grd : grd.Intersect(subGrd));
            }
            return injected;
        }

        /// <summary>
        /// A species is considered present in a cell if its volume in this cell is larger than this threshold, see <see cref="ExtrapolateMissingSpecies"/>.
        /// </summary>
        public const double MissingSpeciesVolumeThreshold = 0.0;

        /// <summary>
        /// For the species <paramref name="spc"/>, fine cells (in <paramref name="mask"/>) which contain the species, while their coarse parent cell does not
        /// (volume not larger than <see cref="MissingSpeciesVolumeThreshold"/>), are set by extrapolating the polynomial of the nearest coarse cell
        /// (distance of cell centers) which contains the species; the extrapolated polynomial is projected onto the fine cell as in <see cref="InjectDGField"/>.
        /// </summary>
        /// <remarks>
        /// MPI: collective. The donor cells of all MPI processes are gathered on all processes (a global array);
        /// this does not scale, but it is correct, and the situation is a rare corner case.
        /// Only affine-linear coarse cells are supported (as in <see cref="InjectDGField"/>).
        /// </remarks>
        static void ExtrapolateMissingSpecies(int[] Fine2Coarse, XDGField injected, XDGField cors_field, SpeciesId spc, CellMask mask) {
            var trkF = injected.Basis.Tracker;
            var trkC = cors_field.Basis.Tracker;
            var gF = injected.Basis.GridDat;
            var gC = cors_field.Basis.GridDat;
            if(gF.iGeomCells.RefElements.Length != 1)
                throw new NotImplementedException("todo");
            int D = gF.SpatialDimension;
            int degree = injected.Basis.Degree;
            int order = 3 * degree + 3;

            var volF = trkF.GetXDGSpaceMetrics(trkF.SpeciesIdS, order).CutCellMetrics.CutCellVolumes[spc];
            var volC = trkC.GetXDGSpaceMetrics(trkC.SpeciesIdS, order).CutCellMetrics.CutCellVolumes[spc];

            // fine cells where the species is missing in the coarse parent
            var missing = new List<int>();
            foreach(int j in mask.ItemEnum) {
                if(j >= Fine2Coarse.Length)
                    continue;
                if(volF[j] > MissingSpeciesVolumeThreshold && !(volC[Fine2Coarse[j]] > MissingSpeciesVolumeThreshold))
                    missing.Add(j);
            }
            if(missing.Count.MPISum() == 0) // collective
                return;

            // gather all coarse cells which contain the species ("donors") on all processes;
            // record per donor: center (D), DG coordinates (N), inverse affine map (D*D), affine offset b (D), scaling (1)
            var shadowC = cors_field.GetSpeciesShadowField(spc);
            int N = cors_field.Basis.NonX_Basis.Length;
            int recLen = D + N + D * D + D + 1;
            var local = new List<double>();
            var u1 = new double[N];
            var ooScalesC = gC.ChefBasis.Scaling;
            foreach(int jc in trkC.Regions.GetSpeciesMask(spc).ItemEnum) {
                if(jc >= gC.iGeomCells.NoOfLocalUpdatedCells || !(volC[jc] > MissingSpeciesVolumeThreshold))
                    continue;
                if(!gC.iGeomCells.IsCellAffineLinear(jc))
                    throw new NotImplementedException("todo");

                var refC = gC.iGeomCells.GetRefElement(jc);
                var center = gC.iGeomCells.GetCenter(jc);
                // affine map x = b + A*xi, from the images of the center of the reference element and of D shifted points
                const double delta = 0.1;
                var xi0 = refC.Center;
                var pts = MultidimensionalArray.Create(D + 1, D);
                for(int k = 0; k <= D; k++)
                    for(int d = 0; d < D; d++)
                        pts[k, d] = xi0[0, d] + ((k == d + 1) ? delta : 0.0);
                var phys = MultidimensionalArray.Create(D + 1, D);
                gC.TransformLocal2Global(new NodeSet(refC, pts, false), phys, jc);
                var A = MultidimensionalArray.Create(D, D);
                var b = new double[D];
                for(int d1 = 0; d1 < D; d1++) {
                    b[d1] = phys[0, d1];
                    for(int d2 = 0; d2 < D; d2++) {
                        A[d1, d2] = (phys[d2 + 1, d1] - phys[0, d1]) / delta;
                        b[d1] -= A[d1, d2] * xi0[0, d2];
                    }
                }
                var Ainv = A.InvertTo();

                for(int d = 0; d < D; d++)
                    local.Add(center[d]);
                shadowC.Coordinates.GetRow(jc, u1);
                local.AddRange(u1);
                for(int d1 = 0; d1 < D; d1++)
                    for(int d2 = 0; d2 < D; d2++)
                        local.Add(Ainv[d1, d2]);
                local.AddRange(b);
                local.Add(ooScalesC[jc]);
            }
            double[] donors = local.ToArray().MPIAllGatherO().SelectMany(x => x).ToArray();
            int NoOfDonors = donors.Length / recLen;
            if(NoOfDonors == 0) {
                Console.Error.WriteLine($"WARNING: species '{trkF.GetSpeciesName(spc)}' is missing in {missing.Count} fine cell(s) on this process, but no coarse cell contains it; unable to extrapolate.");
                return;
            }

            // extrapolate
            var refF = gF.iGeomCells.RefElements[0];
            var QR = refF.GetQuadratureRule(degree * 2);
            int K = QR.NoOfNodes;
            var a = ProjectionTestFunctions(injected.Basis.NonX_Basis, QR);
            var shadowF = injected.GetSpeciesShadowField(spc);
            int NF = injected.Basis.NonX_Basis.Length;
            var tmp = MultidimensionalArray.Create(K, D);
            var v = MultidimensionalArray.Create(K, NF);
            var v_ = NF.ForLoop(n => v.ExtractSubArrayShallow(-1, n));
            var u2 = new double[NF];
            var ooScalesF = gF.ChefBasis.Scaling;
            var coarseBasis = cors_field.Basis.NonX_Basis;

            foreach(int j in missing) {
                var cF = gF.iGeomCells.GetCenter(j);
                int iBest = -1;
                double dBest = double.MaxValue;
                for(int i = 0; i < NoOfDonors; i++) {
                    double dist = 0;
                    for(int d = 0; d < D; d++)
                        dist += (donors[i * recLen + d] - cF[d]).Pow2();
                    if(dist < dBest) {
                        dBest = dist;
                        iBest = i;
                    }
                }
                int o = iBest * recLen;
                int oU = o + D, oAinv = oU + N, ob = oAinv + D * D, oScale = ob + D;
                Console.WriteLine($"Extrapolating species '{trkF.GetSpeciesName(spc)}' into fine cell {j} (area {volF[j]:R}); coarse parent has none, using donor at distance {Math.Sqrt(dBest):R}.");

                // quadrature nodes of the fine cell, in the local coordinate system of the donor
                gF.TransformLocal2Global(QR.Nodes, tmp, j);
                var eta = new NodeSet(gF.iGeomCells.GetRefElement(j), K, D, false);
                for(int k = 0; k < K; k++)
                    for(int d1 = 0; d1 < D; d1++) {
                        double s = 0;
                        for(int d2 = 0; d2 < D; d2++)
                            s += donors[oAinv + d1 * D + d2] * (tmp[k, d2] - donors[ob + d2]);
                        eta[k, d1] = s;
                    }
                eta.LockForever();

                v.Clear();
                for(int n = 0; n < NF; n++) {
                    if(n < N)
                        coarseBasis.Polynomials[0][n].Evaluate(v_[n], eta);
                    else
                        v_[n].Clear();
                }
                for(int n = 0; n < N; n++)
                    u1[n] = donors[oU + n];

                ProjectCoordinates(a, v, donors[oScale] / ooScalesF[j], u1, u2);
                shadowF.Coordinates.SetRow(j, u2);
            }
        }

        /// <summary>
        /// Test functions (basis polynomials times quadrature weights) at the quadrature nodes.
        /// </summary>
        static MultidimensionalArray ProjectionTestFunctions(Basis fineBasis, QuadRule QR) {
            int N = fineBasis.Length;
            int K = QR.NoOfNodes;
            var a = MultidimensionalArray.Create(K, N);
            for(int n = 0; n < N; n++) {
                fineBasis.Polynomials[0][n].Evaluate(a.ExtractSubArrayShallow(-1, n), QR.Nodes);
                for(int k = 0; k < K; k++)
                    a[k, n] *= QR.Weights[k];
            }
            return a;
        }

        /// <summary>
        /// L2 projection onto a fine cell: <paramref name="u2"/> = (a^T v * scale) * <paramref name="u1"/>,
        /// where v are the polynomials of the source cell at the quadrature nodes and u1 its DG coordinates.
        /// </summary>
        static void ProjectCoordinates(MultidimensionalArray a, MultidimensionalArray v, double scale, double[] u1, double[] u2) {
            int N = a.GetLength(1);
            int K = a.GetLength(0);
            for(int m = 0; m < N; m++) {
                double u2_m = 0;
                for(int n = 0; n < N; n++) {
                    double eps_m_n = 0;
                    for(int k = 0; k < K; k++)
                        eps_m_n += a[k, m] * v[k, n];
                    u2_m += eps_m_n * scale * u1[n];
                }
                u2[m] = u2_m;
            }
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
            MultidimensionalArray a = ProjectionTestFunctions(onFineGrid.Basis, QR);
            MultidimensionalArray v = MultidimensionalArray.Create(K, N);
            MultidimensionalArray[] v_ = new MultidimensionalArray[N];
            for (int n = 0; n < N; n++)
                v_[n] = v.ExtractSubArrayShallow(-1, n);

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

                    // perform quadrature, new DG coordinates
                    double scale = ooScalesCors[_1] / ooScalesFine[_2];
                    ProjectCoordinates(a, v, scale, u1, u2);

                    // set DG coordinates
                    onFineGrid.Coordinates.SetRow(_2, u2);
                }
            }
        }
    }
}
