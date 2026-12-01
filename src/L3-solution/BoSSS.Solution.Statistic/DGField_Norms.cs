using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Quadrature;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.Statistic;
using ilPSP;
using ilPSP.Tracing;
using MPI.Wrappers;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Linq;
using System.Runtime.InteropServices;
using System.Text;
using System.Threading;
using System.Threading.Tasks;

namespace BoSSS.Solution.Statistic {

    /// <summary>
    /// L2 and H1 distances for DG fields on different meshes
    /// </summary>
    public static class DGField_Norms {

        /// <summary>
        /// Projects a DG field <paramref name="source"/>, which may be defined on some different mesh, onto the DG field <paramref name="target"/>. (Non-XDG version.)
        /// </summary>
        static public void ProjectFromForeignGrid(this ConventionalDGField target, double alpha, ConventionalDGField source, CellQuadratureScheme scheme = null) {
            using(var tr = new FuncTrace()) {
                //Console.WriteLine(string.Format("Projecting {0} onto {1}... ", source.Identification, target.Identification));
                int maxDeg = Math.Max(target.Basis.Degree, source.Basis.Degree);
                var CompQuadRule = scheme.SaveCompile(target.GridDat, maxDeg * 3 + 3); // use over-integration
                int D = target.GridDat.SpatialDimension;



                if(object.ReferenceEquals(source.GridDat, target.GridDat)) {
                    // +++++++++++++++++
                    // equal grid branch
                    // +++++++++++++++++

                    target.ProjectField(alpha, source.Evaluate, CompQuadRule);

                } else {
                    // +++++++++++++++++++++
                    // different grid branch
                    // +++++++++++++++++++++

                    if(source.GridDat.SpatialDimension != D) {
                        throw new ArgumentException("Spatial Dimension Mismatch.");
                    }

                    var eval = new FieldEvaluation(GridHelper.ExtractGridData(source.GridDat));


                    // 
                    // Difficulty with MPI parallelism:
                    // While the different meshes may represent the same geometrical domain, 
                    // their MPI partitioning may be different.
                    //
                    // Solution Approach: we circulate unlocated points among all MPI processes.
                    //

                    int MPIsize = target.GridDat.MpiSize;


                    // pass 1: collect all points
                    // ==========================
                    MultidimensionalArray allNodes = null;
                    void CollectPoints(MultidimensionalArray input, MultidimensionalArray output) {

                        Debug.Assert(input.Dimension == 2);
                        Debug.Assert(input.NoOfCols == D);

                        if(allNodes == null) {
                            allNodes = input.CloneAs();
                        } else {
                            /*
                            var newNodes = MultidimensionalArray.Create(allNodes.NoOfRows + input.NoOfRows, D);
                            newNodes.ExtractSubArrayShallow(new[] { 0, 0 }, new[] { allNodes.NoOfRows - 1, D - 1 })
                                .Acc(1.0, allNodes);
                            newNodes.ExtractSubArrayShallow(new[] {  allNodes.NoOfRows, 0 }, new[] { newNodes.NoOfRows - 1, D - 1 })
                                .Acc(1.0, allNodes);
                            */
                            allNodes = allNodes.CatVert(input);
                        }
                        Debug.Assert(allNodes.NoOfCols == D);

                    }
                    target.ProjectField(alpha, CollectPoints, CompQuadRule);

                    int L = allNodes != null ? allNodes.GetLength(0) : 0;

                    // evaluate 
                    // ========

                    //allNodes = MultidimensionalArray.Create(2, 2);
                    //allNodes[0, 0] = -1.5;
                    //allNodes[0, 1] = 2.0;
                    //allNodes[1, 0] = -0.5;
                    //allNodes[1, 1] = 2.0;
                    //L = 2;
                    var Res = L > 0 ? MultidimensionalArray.Create(L, 1) : default(MultidimensionalArray);
                    int NoOfUnlocated = eval.EvaluateParallel(1.0, new DGField[] { source }, allNodes, 0.0, Res);

                    int TotalNumberOfUnlocated = NoOfUnlocated.MPISum();
                    if(TotalNumberOfUnlocated > 0) {
                        tr.Warning($"WARNING: {TotalNumberOfUnlocated} un-localized points in 'ProjectFromForeignGrid(...)'");
                    }

                    // perform the real projection
                    // ===========================


                    int lc = 0;
                    void ProjectionIntegrand(MultidimensionalArray input, MultidimensionalArray output) {

                        Debug.Assert(input.Dimension == 2);
                        Debug.Assert(input.NoOfCols == D);

                        int LL = input.GetLength(0);
                        output.Set(Res.ExtractSubArrayShallow(new int[] { lc, 0 }, new int[] { lc + LL - 1, -1 }));
                        lc += LL;
                    }
                    target.ProjectField(alpha, ProjectionIntegrand, CompQuadRule);

                }
            }
        }

        /// <summary>
        /// Projects a XDG field <paramref name="source"/>, which may be defined on some different mesh, onto the DG field <paramref name="target"/>. (XDG version.)
        /// </summary>
        static public void ProjectFromForeignGrid(this XDGField target, double alpha, XDGField source, string[] speciesNames = null) {
            var trk = target.Basis.Tracker;
            
            foreach(var s in trk.SpeciesNames) {
                var source_s = source.GetSpeciesShadowField(s);
                var target_s = target.GetSpeciesShadowField(s);
                target_s.ProjectFromForeignGrid(alpha, source_s);
            }
        }



        /// <summary>
        /// Projects a XDG field <paramref name="source"/>, which may be defined on some different mesh, onto the DG field <paramref name="target"/>. (driver version.)
        /// </summary>
        static public void ProjectFromForeignGrid(this DGField target, double alpha, DGField source) {
            if(target is XDGField xTarget && source is XDGField xSource) {
                xTarget.ProjectFromForeignGrid(alpha, xSource);
            } else if(target is ConventionalDGField dTarget && source is ConventionalDGField dSource) {
                dTarget.ProjectFromForeignGrid(alpha, dSource);
            } else {
                throw new NotImplementedException($"unknown/not implemented for DG fields of type {target.GetType()}, {source.GetType()}");
            }
        }


        // =====================================================================================================================
        // Distances between fields on different meshes ("approximate" norms in the sense of NormType.*_approximate)
        // =====================================================================================================================
        //
        // Choice of the quadrature mesh (see project spatial-convergence-refact, SPEC Decision 13):
        //  * conventional DG: quadrature on the **coarse** mesh, the field on the fine mesh is evaluated at the coarse quadrature nodes.
        //    Rationale: on non-nested meshes, inside a coarse cell only the fine field has jumps, which are of the size of the fine-mesh error;
        //    so the relative error of the error estimate is ~(h_fine/h_coarse)^(p+1). A quadrature on the fine mesh would see jumps of the
        //    coarse field (of the size of the coarse error) in a fraction ~h_fine/h_coarse of the cells, i.e. only first order, and it would
        //    require (h_coarse/h_fine)^D times more evaluations. For nested meshes, the exact integration on the fine mesh is provided by the
        //    embedded comparison (FieldInjection, SpatialConvergenceAnalysis), which injects the coarse field into the fine DG space.
        //  * XDG: cut-cell quadrature of the **fine** tracker, i.e. the integration is over the species domains of the fine mesh, and the coarse
        //    species shadow fields are evaluated there. With the species domains of the coarse mesh, the fine species shadow field would be
        //    evaluated in the band between the coarse and the fine interface, potentially in un-cut fine cells of the other species
        //    (where its coefficients are zero) - an error which does not converge. On the fine species domain, the coarse shadow field
        //    is evaluated within coarse cut cells (as long as the band is narrower than a coarse cell), i.e. the polynomial extension is used.
        //    Remaining inaccuracy on non-nested meshes: the coarse field has jumps inside fine cells (first order in h_fine/h_coarse, see above).
        //    A fully consistent norm would require an XDG space with both interfaces and an additional "gap" species (unsolved, out of scope).
        //
        // MPI: points which cannot be located on the local part of the other mesh are counted; the count is reduced over all MPI ranks
        // and, if positive, all ranks throw the same exception (meshes which are distributed differently across MPI ranks are not supported).
        // In a serial run, unlocated points (e.g. at curved, non-matching domain boundaries) evaluate to zero and a warning is issued.

        /// <summary>
        /// Evaluation of a DG field at arbitrary points of the local part of its mesh;
        /// counts points which cannot be located (thread-safe).
        /// </summary>
        sealed class ForeignFieldEvaluator {

            public ForeignFieldEvaluator(ConventionalDGField f) {
                m_Field = f;
                m_Eval = new FieldEvaluation(GridHelper.ExtractGridData(f.GridDat));
            }

            readonly ConventionalDGField m_Field;
            readonly FieldEvaluation m_Eval;
            int m_NoOfUnlocated = 0;

            /// <summary>
            /// signature as <see cref="ScalarFunction"/>
            /// </summary>
            public void Evaluate(MultidimensionalArray input, MultidimensionalArray output) {
                int L = input.GetLength(0);
                Debug.Assert(output.GetLength(0) == L);
                int NoOfUnlocated = m_Eval.Evaluate(1.0, new DGField[] { m_Field }, input, 0.0, output.ResizeShallow(L, 1));
                if(NoOfUnlocated > 0)
                    Interlocked.Add(ref m_NoOfUnlocated, NoOfUnlocated);
            }

            /// <summary>
            /// Collective check for unlocated points: MPI-parallel -> exception on all ranks; serial -> warning.
            /// </summary>
            public void CheckUnlocated(FuncTrace tr) {
                int TotNoOfUnlocated = m_NoOfUnlocated.MPISum();
                m_NoOfUnlocated = 0;
                if(TotNoOfUnlocated > 0) {
                    if(m_Field.GridDat.MpiSize > 1) {
                        throw new NotSupportedException($"Comparison of DG fields on different meshes: {TotNoOfUnlocated} quadrature points could not be located on the local part of the mesh of '{m_Field.Identification}'; "
                            + "most likely, the meshes are distributed differently across MPI ranks; spatial convergence comparison is not supported for this configuration.");
                    } else {
                        string msg = $"WARNING: comparison of DG fields on different meshes: {TotNoOfUnlocated} quadrature points could not be located in the mesh of '{m_Field.Identification}' (e.g. non-matching domain boundaries); their value is taken as zero.";
                        tr.Warning(msg);
                        Console.WriteLine(msg);
                    }
                }
            }
        }

        /// <summary>
        /// Approximate L2 distance between two DG fields; this also supports DG fields on different meshes,
        /// it could be used for convergence studies.
        /// </summary>
        /// <param name="A"></param>
        /// <param name="B"></param>
        /// <param name="IgnoreMeanValue">
        /// if true, the mean value (mean over entire domain) will be subtracted - this mainly useful for comparing pressures;
        /// for XDG fields, one mean value over all species is subtracted.
        /// </param>
        /// <param name="species">
        /// XDG fields only (ignored for conventional DG fields): names of the species which take part in the comparison (error and mean value); null: all species
        /// </param>
        /// <remarks>
        /// driver routine for DG and XDG variations, see
        /// <see cref="L2Distance(XDGField, XDGField, string[], bool)"/> and <see cref="L2Distance(ConventionalDGField, ConventionalDGField, bool, CellQuadratureScheme)"/>.
        /// </remarks>
        static public double L2Distance(this DGField A, DGField B, bool IgnoreMeanValue = false, string[] species = null) {

            if(A is XDGField xa && B is XDGField xb) {
                return xa.L2Distance(xb, species, IgnoreMeanValue);
            } else if(A is ConventionalDGField da && B is ConventionalDGField db) {
                return da.L2Distance(db, IgnoreMeanValue);
            } else {
                throw new NotSupportedException($"L2 distance not implemented for DG fields of type {A.GetType()}, {B.GetType()} (both must be XDG or both conventional DG).");
            }

        }

        /// <summary>
        /// Approximate H1 distance (difference in the H1 norm) between two DG fields; this also supports DG fields on different meshes,
        /// it could be used for convergence studies.
        /// </summary>
        /// <param name="A"></param>
        /// <param name="B"></param>
        /// <param name="species">
        /// XDG fields only (ignored for conventional DG fields): names of the species which take part in the comparison; null: all species
        /// </param>
        /// <remarks>
        /// driver routine for DG and XDG variations, see
        /// <see cref="H1Distance(XDGField, XDGField, string[])"/> and <see cref="H1Distance(ConventionalDGField, ConventionalDGField, CellQuadratureScheme)"/>.
        /// </remarks>
        static public double H1Distance(this DGField A, DGField B, string[] species = null) {
            if(A is XDGField xa && B is XDGField xb) {
                return xa.H1Distance(xb, species);
            } else if(A is ConventionalDGField da && B is ConventionalDGField db) {
                return da.H1Distance(db);
            } else {
                throw new NotSupportedException($"H1 distance not implemented for DG fields of type {A.GetType()}, {B.GetType()} (both must be XDG or both conventional DG).");
            }
        }

        /// <summary>
        /// Approximate L2 distance between two XDG fields; this also supports XDG fields on different meshes and with different level-sets
        /// (i.e. different trackers), it could be used for convergence studies.
        /// The integral is evaluated by the cut-cell quadrature of the finer of the two meshes (the one with more cells),
        /// i.e. over the species domains of the finer mesh; the other field is evaluated at those quadrature nodes, species by species.
        /// </summary>
        /// <param name="A"></param>
        /// <param name="B"></param>
        /// <param name="IgnoreMeanValue">
        /// if true, the mean value is subtracted; there is **one** mean value over all species (e.g. for a pressure, the jump between
        /// species is fixed by the jump condition, so there is only one free constant):
        /// \[
        ///    \| d - m \|^2 = \sum_{\mathfrak{s}} \| d \|^2_{L^2(\mathfrak{s})} - |\Omega| m^2, \quad
        ///    m = \frac{1}{|\Omega|} \sum_{\mathfrak{s}} \int_{\mathfrak{s}} d \ dV, \quad |\Omega| = \sum_{\mathfrak{s}} |\mathfrak{s}|,
        /// \]
        /// where $d$ is the difference of the fields and $\mathfrak{s}$ are the species domains (of the fine mesh).
        /// </param>
        /// <param name="speciesNames">
        /// species to compare; if null, all species of the finer mesh
        /// </param>
        static public double L2Distance(this XDGField A, XDGField B, string[] speciesNames = null, bool IgnoreMeanValue = false) {
            using(var tr = new FuncTrace()) {
                (double errPow2, double Int, double Vol) = XDGDistanceIntegrals(A, B, speciesNames, IgnoreMeanValue, false, tr);
                if(IgnoreMeanValue) {
                    return Math.Sqrt(Math.Max(0, errPow2 - Int * Int / Vol));
                } else {
                    return Math.Sqrt(errPow2);
                }
            }
        }

        /// <summary>
        /// Approximate H1 distance between two XDG fields: square root of the sum over all species of
        /// the squared L2 distance and the squared L2 distances of the (cell-wise) derivatives;
        /// integration on the finer mesh, see <see cref="L2Distance(XDGField, XDGField, string[], bool)"/>.
        /// </summary>
        static public double H1Distance(this XDGField A, XDGField B, string[] speciesNames = null) {
            using(var tr = new FuncTrace()) {
                (double errPow2, _, _) = XDGDistanceIntegrals(A, B, speciesNames, false, true, tr);
                return Math.Sqrt(errPow2);
            }
        }

        /// <summary>
        /// Integrals over the species domains of the finer mesh:
        /// - sum of $\int (a - b)^2$ (plus derivatives, if <paramref name="H1"/>),
        /// - sum of $\int (a - b)$ and the total volume (if <paramref name="IgnoreMeanValue"/>).
        /// </summary>
        static (double errPow2, double Int, double Vol) XDGDistanceIntegrals(XDGField A, XDGField B, string[] speciesNames, bool IgnoreMeanValue, bool H1, FuncTrace tr) {
            if(A.GridDat.SpatialDimension != B.GridDat.SpatialDimension)
                throw new ArgumentException("Both fields must have the same spatial dimension.");
            int D = A.GridDat.SpatialDimension;

            XDGField fine, coarse;
            if(A.GridDat.CellPartitioning.TotalLength > B.GridDat.CellPartitioning.TotalLength) {
                fine = A;
                coarse = B;
            } else {
                fine = B;
                coarse = A;
            }

            var trkFine = fine.Basis.Tracker;
            var trkCoarse = coarse.Basis.Tracker;
            int maxDeg = Math.Max(A.Basis.Degree, B.Basis.Degree);
            int quadOrder = maxDeg * 3 + 3;

            if(speciesNames == null)
                speciesNames = trkFine.SpeciesNames.ToArray();
            foreach(string spc in speciesNames) {
                if(!trkFine.SpeciesNames.Contains(spc) || !trkCoarse.SpeciesNames.Contains(spc))
                    throw new ArgumentException($"Species '{spc}' must be present in the trackers of both fields (fine: {trkFine.SpeciesNames.ToConcatString("", ",", "")}; coarse: {trkCoarse.SpeciesNames.ToConcatString("", ",", "")}).");
            }
            tr.Info($"XDG distance {A.Identification} -- {B.Identification}, species {speciesNames.ToConcatString("", ",", "")}, quad order {quadOrder}, H1 = {H1}, IgnoreMeanValue = {IgnoreMeanValue}");

            var schemeHelper = trkFine.GetXDGSpaceMetrics(speciesNames.Select(spc => trkFine.GetSpeciesId(spc)), quadOrder).XQuadSchemeHelper;

            double errPow2 = 0, Int = 0, Vol = 0;
            foreach(string spc in speciesNames) {
                var rule = schemeHelper.GetVolumeQuadScheme(trkFine.GetSpeciesId(spc)).SaveCompile(fine.GridDat, quadOrder);

                // pairs of (fine, coarse) fields to compare: values and, for H1, the derivatives
                var fine_spc = fine.GetSpeciesShadowField(spc);
                var coarse_spc = coarse.GetSpeciesShadowField(spc);
                var pairs = new List<(ConventionalDGField f, ConventionalDGField c)>();
                pairs.Add((fine_spc, coarse_spc));
                if(H1) {
                    CellMask fineMask = trkFine.Regions.GetSpeciesMask(spc);
                    CellMask coarseMask = trkCoarse.Regions.GetSpeciesMask(spc);
                    for(int d = 0; d < D; d++) {
                        var dFine = new SinglePhaseField(fine_spc.Basis);
                        dFine.Derivative(1.0, fine_spc, d, fineMask);
                        var dCoarse = new SinglePhaseField(coarse_spc.Basis);
                        dCoarse.Derivative(1.0, coarse_spc, d, coarseMask);
                        pairs.Add((dFine, dCoarse));
                    }
                }

                for(int iPair = 0; iPair < pairs.Count; iPair++) {
                    var CoarseEval = new ForeignFieldEvaluator(pairs[iPair].c);
                    errPow2 += pairs[iPair].f.LxError(CoarseEval.Evaluate, (double[] X, double fF, double fC) => (fF - fC).Pow2(), rule, Quadrature_ChunkDataLimitOverride: int.MaxValue);
                    if(IgnoreMeanValue && iPair == 0) {
                        Int += pairs[iPair].f.LxError(CoarseEval.Evaluate, (double[] X, double fF, double fC) => fF - fC, rule, Quadrature_ChunkDataLimitOverride: int.MaxValue);
                        Vol += pairs[iPair].f.LxError((ScalarFunction)null, (double[] X, double fF, double fC) => 1.0, rule, Quadrature_ChunkDataLimitOverride: int.MaxValue);
                    }
                    CoarseEval.CheckUnlocated(tr);
                }
            }
            tr.Info($"error^2 = {errPow2}, integral = {Int}, volume = {Vol}");
            return (errPow2, Int, Vol);
        }

        /// <summary>
        /// Approximate L2 distance between two conventional DG fields (i.e., non-XDG); this also supports DG fields on different meshes,
        /// it could be used for convergence studies.
        /// The integral is evaluated by quadrature on the **coarser** of the two meshes (the one with fewer cells),
        /// the other field is evaluated at the quadrature nodes (see remarks in the source code for the rationale).
        /// </summary>
        /// <param name="A"></param>
        /// <param name="B"></param>
        /// <param name="IgnoreMeanValue">
        /// if true, the mean value (mean over entire domain) will be subtracted - this mainly useful for comparing pressures
        /// </param>
        /// <param name="scheme">
        /// a cell quadrature scheme on the coarse of the two meshes
        /// </param>
        static public double L2Distance(this ConventionalDGField A, ConventionalDGField B, bool IgnoreMeanValue = false, CellQuadratureScheme scheme = null) {
            using(var tr = new FuncTrace()) {
                int maxDeg = Math.Max(A.Basis.Degree, B.Basis.Degree);
                int quadOrder = maxDeg * 3 + 3;
                tr.Info($"L2Distance {A.Identification} -- {B.Identification}...");
                tr.Info($"Quad order degree: {quadOrder}, for field {A.Identification} deg = {A.Basis.Degree}, field {B.Identification} deg = {B.Basis.Degree}");


                if(A.GridDat.SpatialDimension != B.GridDat.SpatialDimension)
                    throw new ArgumentException("Both fields must have the same spatial dimension.");

                // Note: an "equal meshes" branch (A.L2Error(B, ...) if both fields live on the same grid object) was disabled
                // (`&& false`) and has been removed; the code below works for equal meshes as well.

                ConventionalDGField fine, coarse;
                if(A.GridDat.CellPartitioning.TotalLength > B.GridDat.CellPartitioning.TotalLength) {
                    fine = A;
                    coarse = B;
                } else {
                    fine = B;
                    coarse = A;
                }

                var CompQuadRule = scheme.SaveCompile(coarse.GridDat, quadOrder); // use over-integration
                var FineEval = new ForeignFieldEvaluator(fine);

                double errPow2 = coarse.LxError(FineEval.Evaluate, (double[] X, double fC, double fF) => (fC - fF).Pow2(), CompQuadRule, Quadrature_ChunkDataLimitOverride: int.MaxValue);
                tr.Info("error^2 = " + errPow2);
                FineEval.CheckUnlocated(tr);

                if(IgnoreMeanValue == true) {

                    // domain volume
                    double Vol = 0;
                    int J = coarse.GridDat.iGeomCells.NoOfLocalUpdatedCells;
                    for(int j = 0; j < J; j++) {
                        Vol += coarse.GridDat.iGeomCells.GetCellVolume(j);
                    }
                    Vol = Vol.MPISum();

                    // mean value times domain volume
                    double meanVol = coarse.LxError(FineEval.Evaluate, (double[] X, double fC, double fF) => fC - fF, CompQuadRule, Quadrature_ChunkDataLimitOverride: int.MaxValue);
                    tr.Info("mean value * domain volume = " + meanVol + ", domain volume = " + Vol);
                    FineEval.CheckUnlocated(tr);

                    // Note: for a field p, we have
                    // || p - <p> ||^2 = ||p||^2 - <p>^2*vol
                    return Math.Sqrt(Math.Max(0, errPow2 - meanVol * meanVol / Vol));
                } else {
                    tr.Info("norm WITH mean value");
                    return Math.Sqrt(errPow2);
                }
            }
        }

        /// <summary>
        /// Approximate H1 distance (difference in the H1 norm) between two DG fields; this also supports DG fields on different meshes,
        /// it could be used for convergence studies.
        /// </summary>
        /// <param name="A"></param>
        /// <param name="B"></param>
        /// <param name="scheme">
        /// a cell quadrature scheme on the coarse of the two meshes
        /// </param>
        /// <returns></returns>
        static public double H1Distance(this ConventionalDGField A, ConventionalDGField B, CellQuadratureScheme scheme = null) {
            if(A.GridDat.SpatialDimension != B.GridDat.SpatialDimension)
                throw new ArgumentException("Both fields must have the same spatial dimension.");

            int D = A.GridDat.SpatialDimension;

            double Acc = 0.0;
            Acc += L2Distance(A, B, false, scheme).Pow2();
            for(int d = 0; d < D; d++) {
                ConventionalDGField dA_dd = new SinglePhaseField(A.Basis);
                dA_dd.Derivative(1.0, A, d, scheme != null ? scheme.Domain : null);

                ConventionalDGField dB_dd = new SinglePhaseField(B.Basis);
                dB_dd.Derivative(1.0, B, d, scheme != null ? scheme.Domain : null);

                Acc += L2Distance(dA_dd, dB_dd, false, scheme).Pow2();
            }

            return Acc.Sqrt();
        }

        /// <summary>
        /// Translates species names into species ids.
        /// </summary>
        /// <param name="trk"></param>
        /// <param name="species">names of species; null: all species of the tracker</param>
        static SpeciesId[] SelectSpecies(LevelSetTracker trk, string[] species) {
            if(species == null)
                return trk.SpeciesIdS.ToArray();
            foreach(string spc in species) {
                if(!trk.SpeciesNames.Contains(spc))
                    throw new ArgumentException($"Species '{spc}' is not present in the level-set tracker (species: {trk.SpeciesNames.ToConcatString("", ",", "")}).");
            }
            return species.Select(spc => trk.GetSpeciesId(spc)).ToArray();
        }

        /// <summary>
        /// Canonical L2 norm of an XDG field, restricted to a subset of the species:
        /// square root of the sum of the squared L2 norms (<see cref="XDGField.L2NormSpecies(SpeciesId, CellMask)"/>) of the selected species.
        /// </summary>
        /// <param name="A"></param>
        /// <param name="species">names of the species; null: all species</param>
        /// <param name="mask">optional restriction of the domain</param>
        static public double L2NormSpeciesSubset(this XDGField A, string[] species, CellMask mask = null) {
            if(species == null)
                return A.L2NormAllSpecies(mask);
            double Acc = 0;
            foreach(var spc in SelectSpecies(A.Basis.Tracker, species))
                Acc += A.L2NormSpecies(spc, mask).Pow2();
            return Math.Sqrt(Acc);
        }

        // =====================================================================================================================
        // Norms of a single field (used by the "embedded" comparison, where the difference field lives in the DG/XDG space of the fine mesh)
        // =====================================================================================================================

        /// <summary>
        /// Approximate H1 norm (aka. Sobolev norm) of a DG field;
        /// for XDG fields, see <see cref="H1NormAllSpecies(XDGField, CellMask, string[])"/>.
        /// </summary>
        /// <param name="A"></param>
        /// <param name="mask">
        /// optional restriction of the domain
        /// </param>
        /// <param name="species">XDG fields only: names of the species which take part; null: all species</param>
        /// <returns></returns>
        static public double H1Norm(this DGField A, CellMask mask = null, string[] species = null) {
            if(A is XDGField xA)
                return xA.H1NormAllSpecies(mask, species);

            int D = A.GridDat.SpatialDimension;

            double Acc = 0.0;
            Acc += A.L2Norm(mask).Pow2(); // fixed 2026-11-24: the L2 part was not squared (and ignored the mask)
            for(int d = 0; d < D; d++) {
                DGField dA_dd = A.CloneAs();
                dA_dd.Clear();
                dA_dd.Derivative(1.0, A, d, mask);

                Acc += dA_dd.L2Norm(mask).Pow2();
            }

            return Acc.Sqrt();
        }

        /// <summary>
        /// Canonical H1 norm of an XDG field:
        /// \[
        ///    \| u \|_{H^1}^2 = \sum_{\mathfrak{s}} \left( \| u \|^2_{L^2(\mathfrak{s})} + \sum_{d} \| \partial_{x_d} u \|^2_{L^2(\mathfrak{s})} \right),
        /// \]
        /// where the derivatives are computed cell-wise (broken gradient, <see cref="XDGField.Derivative(double, DGField, int, CellMask)"/>) and
        /// all L2 norms are evaluated with the cut-cell mass matrix (<see cref="XDGField.L2NormSpecies(SpeciesId, CellMask)"/>).
        /// </summary>
        static public double H1NormAllSpecies(this XDGField A, CellMask mask = null, string[] species = null) {
            int D = A.GridDat.SpatialDimension;

            double Acc = A.L2NormSpeciesSubset(species, mask).Pow2();
            for(int d = 0; d < D; d++) {
                var dA_dd = new XDGField(A.Basis);
                dA_dd.Derivative(1.0, A, d, mask);
                Acc += dA_dd.L2NormSpeciesSubset(species, mask).Pow2();
            }
            return Acc.Sqrt();
        }


        /// <summary>
        /// L2 norm of a DG field, without the mean value (i.e. typically a norm used for hydrodynamic pressure, where the mean value is not relevant).
        /// I.e., for some field $f$, we compute $\left| f -  \langle f \rangle \right|$, where $\langle f \rangle$ is the average value;
        /// Therefore, we have the relation
        /// \[
        ///   \left| f -  \langle f \rangle \right|^2 = \left| f \right|^2 - \langle f \rangle^2 | \Omega |
        /// \]
        /// For XDG fields, see <see cref="L2NormAllSpecies_IgnoreMean(XDGField, CellMask, string[])"/>.
        /// </summary>
        static public double L2Norm_IgnoreMean(this DGField A, CellMask domain = null, string[] species = null) {
            if(A is XDGField xA)
                return xA.L2NormAllSpecies_IgnoreMean(domain, species);

            if(domain == null)
                domain = CellMask.GetFullMask(A.GridDat);

            // L2 norm
            double errPow2 = A.L2Norm(domain).Pow2();

            // domain volume
            double Vol = 0;
            foreach(int j in domain.ItemEnum) {
                Vol += A.GridDat.iGeomCells.GetCellVolume(j);
            }
            Vol = Vol.MPISum();

            // mean value
            double mean = A.GetMeanValueTotal(domain);

            // Note: for a field p, we have
            // || p - <p> ||^2 = ||p||^2 - <p>^2*vol
            return Math.Sqrt(Math.Max(0, errPow2 - mean * mean * Vol));

        }

        /// <summary>
        /// L2 norm of an XDG field without the mean value, where **one** mean value over all species is subtracted
        /// (the same constant on every species; species are never shifted independently):
        /// \[
        ///    \| u - m \|^2 = \sum_{\mathfrak{s}} \| u \|^2_{L^2(\mathfrak{s})} - |\Omega| m^2, \quad
        ///    m = \frac{1}{|\Omega|} \sum_{\mathfrak{s}} \int_{\mathfrak{s}} u \ dV, \quad |\Omega| = \sum_{\mathfrak{s}} |\mathfrak{s}|.
        /// \]
        /// The L2 norms are the canonical XDG norms (cut-cell mass matrix, <see cref="XDGField.L2NormSpecies(SpeciesId, CellMask)"/>);
        /// the integrals and volumes are evaluated with the cut-cell quadrature of the same order as the mass matrix.
        /// </summary>
        static public double L2NormAllSpecies_IgnoreMean(this XDGField A, CellMask domain = null, string[] species = null) {
            using(var tr = new FuncTrace()) {
                var trk = A.Basis.Tracker;
                int deg = A.Basis.Degree;

                // same quadrature order as `XDGField.L2NormSpecies`, for consistency
                var AvailOrders = trk.GetCachedOrders().Where(order => order >= Math.Max(2 * deg, 1));
                int order = AvailOrders.Any() ? AvailOrders.Min() : 2 * deg;

                var SpcIds = SelectSpecies(trk, species);
                var schemeHelper = trk.GetXDGSpaceMetrics(SpcIds, order).XQuadSchemeHelper;

                double normPow2 = 0, Int = 0, Vol = 0;
                foreach(var spc in SpcIds) {
                    normPow2 += A.L2NormSpecies(spc, domain).Pow2();

                    var rule = schemeHelper.GetVolumeQuadScheme(spc, IntegrationDomain: domain).SaveCompile(A.GridDat, order);
                    var A_spc = A.GetSpeciesShadowField(spc);
                    Int += A_spc.LxError((ScalarFunction)null, (double[] X, double a, double b) => a, rule);
                    Vol += A_spc.LxError((ScalarFunction)null, (double[] X, double a, double b) => 1.0, rule);
                }
                tr.Info($"norm^2 = {normPow2}, integral = {Int}, volume = {Vol}");

                return Math.Sqrt(Math.Max(0, normPow2 - Int * Int / Vol));
            }
        }

        // =====================================================================================================================
        // Errors against an exact solution
        // =====================================================================================================================

        /// <summary>
        /// Error of a DG or XDG field against an exact solution, in the L2 norm or the L2 norm without mean value
        /// (for XDG: one mean over all species);
        /// the integration uses the quadrature of the mesh of <paramref name="f"/> (for XDG fields: cut-cell quadrature of its tracker, species by species).
        /// </summary>
        /// <param name="f">numerical solution</param>
        /// <param name="exactSolution">
        /// exact solution: for conventional DG fields, called with `null`; for XDG fields, called with each species name;
        /// if it returns null for a species, the exact solution in that species is 0.0 by convention (e.g. a solid species which is not solved for).
        /// </param>
        /// <param name="species">
        /// XDG fields only: names of the species which take part, i.e. which contribute to the error and to the mean value (<see cref="NormType.L2noMean"/>); null: all species.
        /// A species which is not solved for (e.g. a solid) should usually not take part, otherwise its volume dilutes the mean value
        /// (the species selection for convergence studies is done in <see cref="SpatialConvergenceAnalysis.SelectSpecies"/>).
        /// </param>
        /// <param name="normType">
        /// only the norm is relevant, not the method (embedded/approximate): <see cref="NormType.L2"/> or <see cref="NormType.L2noMean"/> (and their explicit variants);
        /// H1 is not supported, since the gradient of the exact solution is not available.
        /// </param>
        /// <param name="quadratureOrder">
        /// quadrature order; if not positive (default), 3 times the polynomial degree of <paramref name="f"/> plus 3 is used
        /// </param>
        static public double ErrorAgainstExact(this DGField f, Func<string, ScalarFunction> exactSolution, NormType normType, int quadratureOrder = -1, string[] species = null) {
            using(var tr = new FuncTrace()) {
                bool IgnoreMeanValue;
                switch(normType) {
                    case NormType.L2:
                    case NormType.L2_embedded:
                    case NormType.L2_approximate:
                    IgnoreMeanValue = false; break;
                    case NormType.L2noMean:
                    case NormType.L2noMean_embedded:
                    case NormType.L2noMean_approximate:
                    IgnoreMeanValue = true; break;
                    default:
                    throw new NotSupportedException($"Error against exact solution: norm {normType} is not supported (H1 would require the gradient of the exact solution); use an L2-type norm or the experimental convergence.");
                }

                int quadOrder = (quadratureOrder > 0) ? quadratureOrder : f.Basis.Degree * 3 + 3;
                var parts = new List<(ConventionalDGField fld, ScalarFunction exact, ICompositeQuadRule<QuadRule> rule)>();
                if(f is XDGField xf) {
                    var trk = xf.Basis.Tracker;
                    var spcIds = SelectSpecies(trk, species);
                    var schemeHelper = trk.GetXDGSpaceMetrics(spcIds, quadOrder).XQuadSchemeHelper;
                    foreach(var spcId in spcIds) {
                        string spc = trk.GetSpeciesName(spcId);
                        var rule = schemeHelper.GetVolumeQuadScheme(spcId).SaveCompile(xf.GridDat, quadOrder);
                        var ex_spc = exactSolution(spc);
                        parts.Add((xf.GetSpeciesShadowField(spc), ex_spc ?? ((MultidimensionalArray X, MultidimensionalArray O) => O.Clear()), rule));
                    }
                } else if(f is ConventionalDGField cf) {
                    parts.Add((cf, exactSolution(null), ((CellQuadratureScheme)null).SaveCompile(cf.GridDat, quadOrder)));
                } else {
                    throw new NotSupportedException($"Error against exact solution: DG field type {f.GetType()} not supported.");
                }

                double errPow2 = 0, Int = 0, Vol = 0;
                foreach(var part in parts) {
                    errPow2 += part.fld.LxError(part.exact, (double[] X, double a, double b) => (a - b).Pow2(), part.rule);
                    if(IgnoreMeanValue) {
                        Int += part.fld.LxError(part.exact, (double[] X, double a, double b) => (a - b), part.rule);
                        Vol += part.fld.LxError((ScalarFunction)null, (double[] X, double a, double b) => 1.0, part.rule);
                    }
                }
                tr.Info($"error^2 = {errPow2}, integral = {Int}, volume = {Vol}");

                if(IgnoreMeanValue)
                    return Math.Sqrt(Math.Max(0, errPow2 - Int * Int / Vol));
                else
                    return Math.Sqrt(errPow2);
            }
        }
    }
}
