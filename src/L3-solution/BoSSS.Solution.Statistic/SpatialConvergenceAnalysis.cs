using BoSSS.Foundation;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.IO;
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
        /// against the finest mesh the embedded or approximate variant, see <see cref="SpatialConvergenceAnalysis.ResolveAutomatic"/>.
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
    /// - <b>method:</b> the method-automatic norms are resolved in <see cref="ResolveAutomatic"/> (embedded if the meshes are nested, else approximate).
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
        /// <param name="extrapolateMissingSpecies">
        /// XDG fields, embedded comparison only: if true (default), a species which is present in a fine cell but not in its coarse parent cell
        /// (the interfaces are at different positions on the meshes) is extrapolated from the nearest coarse cell containing the species,
        /// instead of being zero in the injected field, see <see cref="FieldInjection.InjectXDGField"/>.
        /// </param>
        /// <returns>one result for each field</returns>
        public static SpatialConvergenceResult[] Compute(IList<IEnumerable<DGField>> fields, NormType[] norms,
            Func<string, ScalarFunction>[][] exactSolutions = null, int exactErrorQuadratureOrder = -1, string[] species = null, bool extrapolateMissingSpecies = true) {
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
                    var ntS = ResolveAutomatic(subset, iExp.Select(i => norms[i]).ToArray(), out _);
                    CompareWithFinest(subset, ntS, iExp.Select(i => speciesPerField[i]).ToArray(), extrapolateMissingSpecies, out var h, out var dofs, out var errs);

                    for(int j = 0; j < iExp.Length; j++) {
                        int i = iExp[j];
                        string name = fieldsArr[0][i].Identification;
                        ret[i] = new SpatialConvergenceResult() {
                            FieldName = name,
                            NormRequested = norms[i],
                            NormUsed = ntS[j],
                            ExactReference = false,
                            h = h,
                            DOFs = dofs[j],
                            Error = errs[j]
                        };
                    }
                }
                return ret;
            }
        }

        /// <summary>
        /// Replaces the method-automatic norms (<see cref="NormType.L2"/>, <see cref="NormType.L2noMean"/>, <see cref="NormType.H1"/>)
        /// in <paramref name="ntS"/> by the embedded variant, if all meshes are nested in the finest one (<see cref="MeshNesting.AreNested"/>),
        /// else by the approximate variant; explicit norms are returned unchanged, except that explicit embedded norms
        /// (e.g. <see cref="NormType.L2_embedded"/>) require nested meshes: if they are not nested, an <see cref="ArgumentException"/> is thrown.
        /// </summary>
        /// <param name="fields">
        /// - outer enumeration: sequence of meshes;
        /// - inner enumeration: a set of fields on the same mesh level
        /// </param>
        /// <param name="ntS">norm per field</param>
        /// <param name="nested">
        /// on exit, the result of the nestedness test (also false if it was not required).
        /// </param>
        public static NormType[] ResolveAutomatic(IList<IEnumerable<DGField>> fields, NormType[] ntS, out bool nested) {
            nested = false;
            bool anyAuto = ntS.Any(nt => nt.IsAutomatic());
            bool anyEmbedded = ntS.Any(nt => nt.IsEmbedded());
            if(!anyAuto && !anyEmbedded)
                return ntS;

            GridData[] grids = fields.Select(ff => GridHelper.ExtractGridData(ff.First().GridDat)).ToArray();
            GridData finest = grids.OrderBy(g => g.CellPartitioning.TotalLength).Last();
            nested = true;
            foreach(var g in grids) {
                if(object.ReferenceEquals(g, finest))
                    continue;
                if(!MeshNesting.AreNested(finest, g)) {
                    nested = false;
                    break;
                }
            }
            if(anyEmbedded && !nested) {
                // explicit embedded norm: requires nested meshes; all MPI ranks reach the same conclusion, since the test is collective
                throw new ArgumentException($"The embedded comparison (norms: {ntS.Where(nt => nt.IsEmbedded()).Distinct().ToConcatString("", ", ", "")}) requires that all meshes are nested in the finest one (and not curved), see MeshNesting.AreNested; this is not the case. Use the approximate variant (e.g. NormType.L2_approximate) or the method-automatic norms (NormType.L2, L2noMean, H1).");
            }
            if(!anyAuto)
                return ntS;
            bool _nested = nested;
            var ret = ntS.Select(nt => nt.Resolve(_nested)).ToArray();
            Console.WriteLine($"Automatic norm selection: meshes are {(nested ? "" : "not ")}nested -> {(nested ? "embedded" : "approximate")} comparison (norms: {ret.ToConcatString("", ", ", "")}).");
            return ret;
        }

        /// <summary>
        /// Loads the fields <paramref name="fieldNames"/> of the timesteps <paramref name="timesteps"/>, as input for <see cref="Compute"/>.
        /// The meshes are sorted by the number of cells (coarse to fine); of timesteps with equal number of cells, only one is kept.
        /// </summary>
        /// <param name="fieldNames">Identification (<see cref="DGField.Identification"/>) of the fields</param>
        /// <param name="timesteps">timesteps on different meshes</param>
        /// <param name="timestepIds">on exit, the ID of the timestep for each entry of the result</param>
        /// <returns>
        /// - outer enumeration: sequence of meshes, coarse to fine;
        /// - inner enumeration: the fields, in the order of <paramref name="fieldNames"/>
        /// </returns>
        public static List<IEnumerable<DGField>> LoadFields(IEnumerable<string> fieldNames, IEnumerable<ITimestepInfo> timesteps, out Guid[] timestepIds) {
            if(fieldNames == null || fieldNames.Count() <= 0)
                throw new ArgumentException("empty list of field names.");
            if(timesteps == null || timesteps.Count() < 1)
                throw new ArgumentException("no timesteps specified.");
            var names = fieldNames.ToArray();
            var items = timesteps.Select(ts => (ts.ID, fields: (IEnumerable<DGField>)names.Select(name => ts.Fields.Single(f => f.Identification == name)).ToArray()))
                .OrderBy(x => x.fields.First().GridDat.CellPartitioning.TotalLength).ToList();
            while(items.Count >= 2
                && items[items.Count - 1].fields.First().GridDat.CellPartitioning.TotalLength == items[items.Count - 2].fields.First().GridDat.CellPartitioning.TotalLength)
                items.RemoveAt(items.Count - 2);
            timestepIds = items.Select(x => x.ID).ToArray();
            return items.Select(x => x.fields).ToList();
        }

        /// <summary>
        /// Experimental convergence: error of each field on each mesh, except for the finest, with respect to the solution on the finest mesh
        /// (the meshes are sorted by the number of cells; of meshes with equal number of cells, only one is kept).
        /// </summary>
        /// <param name="fields">
        /// - outer enumeration: sequence of meshes;
        /// - inner enumeration: the fields on that mesh level; the same fields on all meshes
        /// </param>
        /// <param name="nts">norm for each field; must not be method-automatic (<see cref="ResolveAutomatic"/>)</param>
        /// <param name="species">XDG fields: the species taking part, for each field, see <see cref="SelectSpecies"/>; null: all</param>
        /// <param name="extrapolateMissingSpecies">XDG fields, embedded norms: see <see cref="FieldInjection.InjectXDGField"/></param>
        /// <param name="h">on exit, the mesh sizes (<see cref="MeshSize"/>) of all meshes but the finest</param>
        /// <param name="dofs">on exit, for each field the DOFs (<see cref="GetDOFs"/>) of the meshes, correlates with <paramref name="h"/></param>
        /// <param name="errors">on exit, for each field the errors, correlates with <paramref name="h"/></param>
        static void CompareWithFinest(IList<IEnumerable<DGField>> fields, NormType[] nts, string[][] species, bool extrapolateMissingSpecies,
            out double[] h, out long[][] dofs, out double[][] errors) {
            using(var tr = new FuncTrace()) {
                // sort by mesh resolution, filter equal meshes
                var sorted = fields.Select(ff => ff.ToArray()).OrderBy(ff => ff[0].GridDat.CellPartitioning.TotalLength).ToList();
                while(sorted.Count >= 2
                    && sorted[sorted.Count - 1][0].GridDat.CellPartitioning.TotalLength == sorted[sorted.Count - 2][0].GridDat.CellPartitioning.TotalLength)
                    sorted.RemoveAt(sorted.Count - 2);

                int NoOfMeshes = sorted.Count;
                int NoOfFields = nts.Length;
                if(NoOfMeshes < MinimumNumberOfMeshes(false))
                    throw new ArgumentException($"At least {MinimumNumberOfMeshes(false)} different meshes required for the experimental convergence, got {NoOfMeshes}.");
                if(sorted.Any(ff => ff.Length != NoOfFields))
                    throw new ArgumentException("mismatch between the number of fields and the number of norms.");
                for(int i = 0; i < NoOfFields; i++) {
                    string name = sorted[0][i].Identification;
                    if(sorted.Any(ff => ff[i].Identification != name))
                        throw new ArgumentException($"DG Field identifications must match on all mesh levels in order to be correlated (field no. {i}, '{name}').");
                }

                var gDataS = sorted.Select(ff => GridHelper.ExtractGridData(ff[0].GridDat)).ToArray();
                int[][] Fine2Coarse = null; // only required for the embedded norms
                if(nts.Any(nt => nt.IsEmbedded())) {
                    Fine2Coarse = new int[NoOfMeshes - 1][];
                    for(int iLevel = 0; iLevel < NoOfMeshes - 1; iLevel++)
                        FieldInjection.ComputeFine2CoarseMap(gDataS.Last(), gDataS[iLevel], out Fine2Coarse[iLevel]);
                }

                h = (NoOfMeshes - 1).ForLoop(iLevel => gDataS[iLevel].Cells.h_minGlobal);
                dofs = new long[NoOfFields][];
                errors = new double[NoOfFields][];
                for(int i = 0; i < NoOfFields; i++) {
                    DGField fine = sorted.Last()[i];
                    string[] spc = species?[i];
                    dofs[i] = new long[NoOfMeshes - 1];
                    errors[i] = new double[NoOfMeshes - 1];

                    for(int iLevel = 0; iLevel < NoOfMeshes - 1; iLevel++) {
                        DGField coarse = sorted[iLevel][i];
                        tr.Info($"Computing error ({nts[i]}) of '{fine.Identification}' on level {iLevel} ...");
                        dofs[i][iLevel] = GetDOFs(coarse);

                        switch(nts[i]) {
                            case NormType.L2_approximate:
                                errors[i][iLevel] = coarse.L2Distance(fine, species: spc);
                                break;
                            case NormType.L2noMean_approximate:
                                errors[i][iLevel] = coarse.L2Distance(fine, IgnoreMeanValue: true, species: spc);
                                break;
                            case NormType.H1_approximate:
                                errors[i][iLevel] = coarse.H1Distance(fine, spc);
                                break;

                            case NormType.L2_embedded:
                            case NormType.L2noMean_embedded:
                            case NormType.H1_embedded: {
                                    DGField error = fine.CloneAs();
                                    error.Acc(-1.0, FieldInjection.Inject(coarse, fine, Fine2Coarse[iLevel], fine.Identification + "-inj-" + iLevel, extrapolateMissingSpecies));
                                    switch(nts[i]) {
                                        case NormType.L2_embedded: errors[i][iLevel] = (error is XDGField xe) ? xe.L2NormSpeciesSubset(spc) : error.L2Norm(); break;
                                        case NormType.L2noMean_embedded: errors[i][iLevel] = error.L2Norm_IgnoreMean(null, spc); break;
                                        default: errors[i][iLevel] = error.H1Norm(null, spc); break;
                                    }
                                    break;
                                }

                            default:
                                throw new ArgumentException($"Norm {nts[i]} is not resolved (method-automatic) or not supported; see {nameof(ResolveAutomatic)}.");
                        }
                        tr.Info($"done (error is {errors[i][iLevel]:0.####E-00}, DOFs {dofs[i][iLevel]}, h {h[iLevel]}).");
                    }
                }
            }
        }
    }
}
