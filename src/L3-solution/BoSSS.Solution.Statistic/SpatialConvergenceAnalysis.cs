using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using ilPSP;
using ilPSP.Tracing;
using System;
using System.Collections.Generic;
using System.Linq;

namespace BoSSS.Solution.Statistic {

    /// <summary>
    /// Result of a spatial convergence analysis for one field, see <see cref="SpatialConvergenceAnalysis.Compute"/>.
    /// </summary>
    public class SpatialConvergenceResult {

        /// <summary>
        /// Identification (<see cref="DGField.Identification"/>) of the field.
        /// </summary>
        public string FieldName;

        /// <summary>
        /// The norm as requested (may be method-automatic, e.g. <see cref="NormType.L2noMean"/>).
        /// </summary>
        public NormType NormRequested;

        /// <summary>
        /// The norm actually used (never automatic): against an exact solution the requested norm;
        /// against the finest mesh the embedded or approximate variant, see <see cref="DGFieldComparison.ResolveAutomatic"/>.
        /// </summary>
        public NormType NormUsed;

        /// <summary>
        /// true: errors are measured against the exact solution; false: against the solution on the finest mesh (experimental convergence).
        /// </summary>
        public bool ExactReference;

        /// <summary>
        /// mesh size (<see cref="SpatialConvergenceAnalysis.MeshSize"/>) for each mesh in <see cref="Error"/>
        /// </summary>
        public double[] h;

        /// <summary>
        /// number of degrees of freedom (<see cref="SpatialConvergenceAnalysis.GetDOFs"/>), correlates with <see cref="h"/>
        /// </summary>
        public long[] DOFs;

        /// <summary>
        /// error, correlates with <see cref="h"/>; for the experimental convergence, the finest mesh does not appear
        /// </summary>
        public double[] Error;

        /// <summary>
        /// Short description of the reference solution.
        /// </summary>
        public string ReferenceDescription => ExactReference ? "exact solution" : "finest mesh";
    }

    /// <summary>
    /// The one engine for spatial (mesh) convergence studies: used by the test driver
    /// (<see cref="ConvergenceTest.SolverConvergenceTest(IEnumerable{BoSSS.Solution.Control.AppControl}, string, ConvergenceTestOptions, ValueTuple{string, NormType, double, double, double}[])"/>)
    /// and by the notebook function `SpatialConvergence`, so that both apply the same rules.
    /// </summary>
    /// <remarks>
    /// The rules, in one place:
    /// - <b>reference:</b> the exact solution, if one is available on every mesh and the norm is not H1 (that requires the gradient of the exact solution);
    ///   otherwise the solution on the finest mesh;
    /// - <b>number of meshes:</b> at least <see cref="MinimumNumberOfMeshes"/>: 2 for an exact solution, 3 for the finest-mesh reference (which does not appear in the result);
    /// - <b>mesh size:</b> <see cref="MeshSize"/>, i.e. `Cells.h_minGlobal` of the (ancestor) grid;
    /// - <b>DOFs:</b> <see cref="GetDOFs"/>;
    /// - <b>method:</b> the method-automatic norms are resolved in <see cref="DGFieldComparison.ResolveAutomatic"/> (embedded if the meshes are nested, else approximate).
    /// </remarks>
    public static class SpatialConvergenceAnalysis {

        /// <summary>
        /// Minimum number of meshes: 2 for a comparison against an exact solution, 3 for the experimental convergence.
        /// </summary>
        public static int MinimumNumberOfMeshes(bool exactReference) {
            return exactReference ? 2 : 3;
        }

        /// <summary>
        /// true for <see cref="NormType.H1"/>, <see cref="NormType.H1_embedded"/> and <see cref="NormType.H1_approximate"/>.
        /// </summary>
        public static bool IsH1(this NormType nt) {
            return nt == NormType.H1 || nt == NormType.H1_embedded || nt == NormType.H1_approximate;
        }

        /// <summary>
        /// Mesh size, the definition used for all convergence studies: <see cref="BoSSS.Foundation.Grid.Classic.GridData.CellData.h_minGlobal"/>
        /// of the (ancestor) grid of the field.
        /// </summary>
        public static double MeshSize(DGField f) {
            return GridHelper.ExtractGridData(f.GridDat).Cells.h_minGlobal;
        }

        /// <summary>
        /// Total number of degrees of freedom (over all MPI processes) of a DG or XDG field.
        /// </summary>
        public static long GetDOFs(DGField f) {
            return (f is ConventionalDGField) ? (long)f.Mapping.TotalLength : (long)f.Mapping.GetTotalNoOfDOFs();
        }


        /// <summary>
        /// Selects, for each XDG field, the species which take part in the error (and in the mean value of <see cref="NormType.L2noMean"/>);
        /// the same selection applies to the exact-solution, the embedded and the approximate comparison, so that all methods are consistent.
        /// </summary>
        /// <param name="fields">
        /// `fields[k][i]` is field `i` on mesh `k`
        /// </param>
        /// <param name="exactSolutions">optional, see <see cref="Compute"/></param>
        /// <param name="species">
        /// - if given: these species are used for all XDG fields; it is an error if a species does not exist in a tracker;
        /// - if null: the species are selected automatically: a species takes part if the field is not identically zero in that species on at least one mesh,
        ///   or if an exact solution is specified for it.
        ///   A species which is not solved for (e.g. the solid of an immersed boundary, where the field is zero and no exact solution exists)
        ///   is left out, since otherwise its volume enters the mean value of the L2noMean norm and the free constant of, e.g., the pressure is not removed correctly.
        ///   A **warning** is issued whenever a species is left out.
        /// </param>
        /// <returns>
        /// for each field: the species names, or null for conventional DG fields
        /// </returns>
        public static string[][] SelectSpecies(DGField[][] fields, Func<string, ScalarFunction>[][] exactSolutions, string[] species) {
            using(var tr = new FuncTrace()) {
                int NoOfMeshes = fields.Length;
                int NoOfFields = fields[0].Length;
                var ret = new string[NoOfFields][];

                for(int i = 0; i < NoOfFields; i++) {
                    if(!fields.Any(ff => ff[i] is XDGField))
                        continue;
                    if(!fields.All(ff => ff[i] is XDGField))
                        throw new ArgumentException($"Field '{fields[0][i].Identification}' is an XDG field on some meshes, but not on all.");
                    var xfields = fields.Select(ff => (XDGField)ff[i]).ToArray();
                    string name = xfields[0].Identification;
                    var allSpecies = xfields[0].Basis.Tracker.SpeciesNames.ToArray();

                    if(species != null) {
                        foreach(var xf in xfields) {
                            var missing = species.Where(spc => !xf.Basis.Tracker.SpeciesNames.Contains(spc)).ToArray();
                            if(missing.Length > 0)
                                throw new ArgumentException($"Species {missing.Select(s => "'" + s + "'").ToConcatString("", ", ", "")} not present in field '{name}' (species: {xf.Basis.Tracker.SpeciesNames.ToConcatString("", ", ", "")}).");
                        }
                        ret[i] = species.ToArray();
                        continue;
                    }

                    // automatic selection
                    var active = new List<string>();
                    foreach(string spc in allSpecies) {
                        bool isActive = false;

                        var ex = exactSolutions?[i];
                        if(ex != null && ex.Any(e => e != null && e(spc) != null))
                            isActive = true;

                        if(!isActive) {
                            foreach(var xf in xfields) {
                                var trk = xf.Basis.Tracker;
                                if(!trk.SpeciesNames.Contains(spc))
                                    continue;
                                double nrm = xf.L2NormSpecies(trk.GetSpeciesId(spc)); // collective
                                double nrmMax = trk.SpeciesIdS.Max(id => xf.L2NormSpecies(id));
                                if(nrm > 1e-12 * nrmMax) {
                                    isActive = true;
                                    break;
                                }
                            }
                        }
                        if(isActive)
                            active.Add(spc);
                    }

                    if(active.Count == 0) // field is zero everywhere: nothing to select
                        active.AddRange(allSpecies);

                    var left = allSpecies.Where(spc => !active.Contains(spc)).ToArray();
                    if(left.Length > 0) {
                        string msg = $"WARNING: spatial convergence of field '{name}': automatic species selection, species {left.Select(s => "'" + s + "'").ToConcatString("", ", ", "")} left out of the comparison "
                            + $"(neither the error nor the mean value of the L2noMean norm), because the field is identically zero there and no exact solution is specified; "
                            + $"species taking part: {active.Select(s => "'" + s + "'").ToConcatString("", ", ", "")}. Specify the species explicitly (option `Species`/`species`) to override this.";
                        tr.Info(msg); // the console output is done below, tr.Warning would print the message twice
                        Console.WriteLine(msg);
                    }
                    ret[i] = active.ToArray();
                }
                return ret;
            }
        }
        /// <summary>
        /// Computes the errors of a set of fields on a sequence of meshes.
        /// </summary>
        /// <param name="fields">
        /// - outer enumeration: sequence of meshes;
        /// - inner enumeration: the fields on that mesh; the order must be the same on all meshes
        /// </param>
        /// <param name="norms">norm for each field in the inner enumeration of <paramref name="fields"/> (may be method-automatic)</param>
        /// <param name="exactSolutions">
        /// optional; `exactSolutions[i][k]` is the exact solution for field `i` on mesh `k` (e.g. from <see cref="ExactSolutionLookup.TryGetExactSolution"/>);
        /// `exactSolutions[i]` may be null, or contain null entries, in which case the finest mesh is the reference for field `i`.
        /// </param>
        /// <param name="exactErrorQuadratureOrder">
        /// quadrature order for the error against the exact solution, see <see cref="DGField_Norms.ErrorAgainstExact"/>; negative: default
        /// </param>
        /// <param name="species">
        /// XDG fields only: names of the species which take part in the error and in the mean value of L2noMean; applies to all methods (exact solution, embedded, approximate).
        /// If null, the selection is automatic, see <see cref="SelectSpecies"/>, and a warning is issued if species are left out.
        /// </param>
        /// <returns>one result for each field</returns>
        public static SpatialConvergenceResult[] Compute(IList<IEnumerable<DGField>> fields, NormType[] norms,
            Func<string, ScalarFunction>[][] exactSolutions = null, int exactErrorQuadratureOrder = -1, string[] species = null) {
            using(var tr = new FuncTrace()) {
                int NoOfMeshes = fields.Count;
                var fieldsArr = fields.Select(ff => ff.ToArray()).ToArray();
                int NoOfFields = norms.Length;
                if(fieldsArr.Any(ff => ff.Length != NoOfFields))
                    throw new ArgumentException("The number of norms must match the number of fields on each mesh.");
                if(exactSolutions != null && exactSolutions.Length != NoOfFields)
                    throw new ArgumentException("exactSolutions must contain one entry for each field.");
                for(int i = 0; i < NoOfFields; i++) {
                    string name = fieldsArr[0][i].Identification;
                    if(fieldsArr.Any(ff => ff[i].Identification != name))
                        throw new ArgumentException($"Field no. {i} ('{name}' on the first mesh) is not the same on all meshes.");
                }

                var ret = new SpatialConvergenceResult[NoOfFields];

                string[][] speciesPerField = SelectSpecies(fieldsArr, exactSolutions, species);

                // reference: exact solution or finest mesh
                bool UseExact(int i) {
                    if(norms[i].IsH1())
                        return false;
                    var ex = exactSolutions?[i];
                    return ex != null && ex.Length == NoOfMeshes && ex.All(e => e != null);
                }

                for(int i = 0; i < NoOfFields; i++) {
                    if(!UseExact(i))
                        continue;
                    if(NoOfMeshes < MinimumNumberOfMeshes(true))
                        throw new ArgumentException($"At least {MinimumNumberOfMeshes(true)} meshes required for the error against the exact solution.");
                    var nt = norms[i];
                    var ex = exactSolutions[i];
                    int ii = i;
                    ret[i] = new SpatialConvergenceResult() {
                        FieldName = fieldsArr[0][i].Identification,
                        NormRequested = nt,
                        NormUsed = nt,
                        ExactReference = true,
                        h = NoOfMeshes.ForLoop(k => MeshSize(fieldsArr[k][ii])),
                        DOFs = NoOfMeshes.ForLoop(k => GetDOFs(fieldsArr[k][ii])),
                        Error = NoOfMeshes.ForLoop(k => fieldsArr[k][ii].ErrorAgainstExact(ex[k], nt, exactErrorQuadratureOrder, speciesPerField[ii]))
                    };
                }

                int[] iExp = NoOfFields.ForLoop(i => i).Where(i => ret[i] == null).ToArray();
                if(iExp.Length > 0) {
                    if(NoOfMeshes < MinimumNumberOfMeshes(false))
                        throw new ArgumentException($"At least {MinimumNumberOfMeshes(false)} meshes required for convergence if the finest solution is assumed to be exact (experimental convergence); no exact solution available for field(s) "
                            + iExp.Select(i => "'" + fieldsArr[0][i].Identification + "'").ToConcatString("", ", ", "") + ".");

                    var subset = NoOfMeshes.ForLoop(k => (IEnumerable<DGField>)iExp.Select(i => fieldsArr[k][i]).ToArray()).ToList();
                    var ntS = DGFieldComparison.ResolveAutomatic(subset, iExp.Select(i => norms[i]).ToArray(), out _);
                    DGFieldComparison.ComputeErrors(subset, out var h, out var dofs, out var errs, ntS, iExp.Select(i => speciesPerField[i]).ToArray());

                    for(int j = 0; j < iExp.Length; j++) {
                        int i = iExp[j];
                        string name = fieldsArr[0][i].Identification;
                        ret[i] = new SpatialConvergenceResult() {
                            FieldName = name,
                            NormRequested = norms[i],
                            NormUsed = ntS[j],
                            ExactReference = false,
                            h = h,
                            DOFs = dofs[name],
                            Error = errs[name]
                        };
                    }
                }
                return ret;
            }
        }
    }
}
