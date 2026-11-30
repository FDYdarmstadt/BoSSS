using BoSSS.Foundation;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.IO;
using ilPSP;
using ilPSP.Tracing;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;

namespace BoSSS.Solution.Statistic {
    
    /// <summary>
    /// Utility functions to compare DG fields from different, but geometrically embedded, grids.
    /// </summary>
    public class DGFieldComparison {

        /// <summary>
        /// Driver routine to 
        /// computes norms between DG fields on different grid resolutions, i.e. for a 
        /// convergence study, where the solution on the finest grid is assumed to be exact.
        /// </summary>
        /// <param name="fields">
        /// - outer enumeration: sequence of meshes;
        /// - inner enumeration: a set of fields on the same mesh level
        /// </param>
        /// <param name="GridRes">
        /// On exit, the resolution of the different grids.
        /// </param>
        /// <param name="Errors">
        /// On exit, the L2 error 
        /// (for each field specified in <paramref name="fields"/>)
        /// in comparison to the solution on the finest grid.
        /// </param>
        /// <param name="__DOFs">
        /// On exit, the number of degrees-of-freedom 
        /// (for each field specified in <paramref name="fields"/>).
        /// </param>
        /// <param name="nt">
        /// Selection of the appropriate norm (the same norm for all fields)
        /// </param>
        public static void ComputeErrors(IList<IEnumerable<DGField>> fields,
            out double[] GridRes, out Dictionary<string, long[]> __DOFs, out Dictionary<string, double[]> Errors,
            NormType nt) {
            using(var tr = new FuncTrace()) {
                tr.Info($"ComputeErrors {fields[0].Select(f => f.Identification).ToConcatString("", ", ", "")} in norm {nt}...");

                if(nt.IsAutomatic()) {
                    ComputeErrors(fields, out GridRes, out __DOFs, out Errors, fields[0].Select(f => nt).ToArray());
                    return;
                }

                switch (nt) {
                    case NormType.H1_approximate:
                    DGFieldComparisonNonEmb.ComputeErrors_H1(fields, out GridRes, out __DOFs, out Errors);
                    return;

                    case NormType.L2_approximate:
                    DGFieldComparisonNonEmb.ComputeErrors_L2(fields, out GridRes, out __DOFs, out Errors);
                    return;

                    case NormType.L2noMean_approximate:
                    DGFieldComparisonNonEmb.ComputeErrors_L2noMean(fields, out GridRes, out __DOFs, out Errors);
                    return;

                    case NormType.H1_embedded:
                    DGFieldComparisonEmbedded.ComputeErrors_H1(fields, out GridRes, out __DOFs, out Errors);
                    return;

                    case NormType.L2_embedded:
                    DGFieldComparisonEmbedded.ComputeErrors_L2(fields, out GridRes, out __DOFs, out Errors);
                    return;

                    case NormType.L2noMean_embedded:
                    DGFieldComparisonEmbedded.ComputeErrors_L2noMean(fields, out GridRes, out __DOFs, out Errors);
                    return;

                    default:
                    throw new NotImplementedException();
                }
            }
        }


        /// <summary>
        /// Driver routine to 
        /// computes norms between DG fields on different grid resolutions, i.e. for a 
        /// convergence study, where the solution on the finest grid is assumed to be exact.
        /// </summary>
        /// <param name="fields">
        /// - outer enumeration: sequence of meshes;
        /// - inner enumeration: a set of fields on the same mesh level
        /// </param>
        /// <param name="GridRes">
        /// On exit, the resolution of the different grids.
        /// </param>
        /// <param name="Errors">
        /// On exit, the L2 error 
        /// (for each field specified in <paramref name="fields"/>)
        /// in comparison to the solution on the finest grid.
        /// - key: field identification
        /// - index into values: correlates with <paramref name="GridRes"/>
        /// </param>
        /// <param name="__DOFs">
        /// On exit, the number of degrees-of-freedom 
        /// (for each field specified in <paramref name="fields"/>).
        /// - key: field identification
        /// - index into values: correlates with <paramref name="GridRes"/>
        /// </param>
        /// <param name="ntS">
        /// Selection of the appropriate norm for the respective field; 
        /// </param>
        /// <param name="species">
        /// optional, XDG fields only: for each field (index correlates with the inner enumeration of <paramref name="fields"/>), the names of the species which take part in the norm
        /// (error and mean value), identical for all methods (embedded, approximate); null: all species
        /// </param>
        public static void ComputeErrors(IList<IEnumerable<DGField>> fields,
            out double[] GridRes, out Dictionary<string, long[]> __DOFs, out Dictionary<string, double[]> Errors,
            NormType[] ntS, string[][] species = null) {
            using (var tr = new FuncTrace()) {
                tr.Info($"ComputeErrors {fields[0].Select(f => f.Identification).ToConcatString("", ", ", "")} in norms {ntS.ToConcatString("", ",", "")}...");
                ntS = ResolveAutomatic(fields, ntS, out _);


                bool isApproxNorm(NormType nt) {
                    return (nt == NormType.H1_approximate || nt == NormType.L2_approximate || nt ==NormType.L2noMean_approximate);
                }

                bool isEmbNorm(NormType nt) {
                    return (nt == NormType.H1_embedded || nt == NormType.L2_embedded || nt ==NormType.L2noMean_embedded);
                }

                T[] Select<T>(IEnumerable<T> array, Func<NormType, bool> ns) {
                    if (array.Count() != ntS.Length)
                        throw new ArgumentException("length mismatch in norm type specification");

                    var r = new List<T>();
                    int cnt = 0;
                    foreach(var e in array) {
                        if (ns(ntS[cnt]))
                            r.Add(e);
                        cnt++;
                    }
                    return r.ToArray();
                }

                var ___DOFs = new Dictionary<string, long[]>();
                var _Errors = new Dictionary<string, double[]>();
                var _GridRes = default(double[]);
                

                void ComputeErrors(Func<NormType, bool> ns, bool embedded) {
                    if (ntS.Any(nt => ns(nt))) {
                        var fields_ns = new List<IEnumerable<DGField>>();
                        foreach (var ff in fields) {
                            fields_ns.Add(Select(ff, ns));
                        }
                        var nts_ns = Select(ntS, ns);
                        var species_ns = (species != null) ? Select(species, ns) : null;

                        Dictionary<string, long[]> __DOFs_ns;
                        Dictionary<string, double[]> Errors_ns;

                        if (embedded)
                            DGFieldComparisonEmbedded.ComputeErrors(fields_ns, nts_ns, out _GridRes, out __DOFs_ns, out Errors_ns, species: species_ns);
                        else
                            DGFieldComparisonNonEmb.ComputeErrors(fields_ns, nts_ns, out _GridRes, out __DOFs_ns, out Errors_ns, species: species_ns);




                        ___DOFs.AddRange(__DOFs_ns);
                        _Errors.AddRange(Errors_ns);
                    }
                }

                ComputeErrors(isApproxNorm, false);
                ComputeErrors(isEmbNorm, true);

                __DOFs = ___DOFs;
                Errors = _Errors;
                GridRes = _GridRes;
            }
        }


        /// <summary>
        /// Driver routine to 
        /// computes compute norms between DG fields on different grid resolutions, i.e. for a 
        /// convergence study, where the solution on the finest grid is assumed to be exact.
        /// </summary>
        /// <param name="FieldsToCompare">
        /// Identification (<see cref="DGField.Identification"/>) of the fields which should be compared.
        /// </param>
        /// <param name="timestepS">
        /// A collection of solutions on different grid resolutions.
        /// </param>
        /// <param name="GridRes">
        /// On exit, the resolution of the different grids.
        /// </param>
        /// <param name="Errors">
        /// On exit, the L2 error 
        /// (for each field specified in <paramref name="FieldsToCompare"/>)
        /// in comparison to the solution on the finest grid.
        /// </param>
        /// <param name="__DOFs">
        /// On exit, the number of degrees-of-freedom 
        /// (for each field specified in <paramref name="FieldsToCompare"/>).
        /// </param>
        /// <param name="timestepIds">
        /// on exit, the timestep id which correlate with the resolutions <paramref name="GridRes"/>
        /// (remarks: <paramref name="timestepIds"/> may be re-sorted internally according to grid resolution).
        /// </param>
        /// <param name="nt">
        /// Selection of the appropriate norm
        /// </param>        
        public static void ComputeErrors(IEnumerable<string> FieldsToCompare, IEnumerable<ITimestepInfo> timestepS,
            out double[] GridRes, out Dictionary<string, long[]> __DOFs, out Dictionary<string, double[]> Errors, out Guid[] timestepIds,
            NormType nt) {
            using(var tr = new FuncTrace()) {
                tr.InfoToConsole = false;
                tr.Info($"ComputeErrors {FieldsToCompare.ToConcatString("",", ","")} in norm {nt}...");

                if(nt.IsAutomatic() || nt == NormType.H1_embedded) {
                    // load the fields, sorted by mesh resolution, then compute with the field-based driver
                    var fields = LoadSortedFields(FieldsToCompare, timestepS, out timestepIds);
                    ComputeErrors(fields, out GridRes, out __DOFs, out Errors, fields[0].Select(f => nt).ToArray());
                    return;
                }

                switch (nt) {
                    case NormType.H1_approximate:
                    DGFieldComparisonNonEmb.ComputeErrors_H1(FieldsToCompare, timestepS, out GridRes, out __DOFs, out Errors, out timestepIds);
                    return;

                    case NormType.L2_approximate:
                    DGFieldComparisonNonEmb.ComputeErrors_L2(FieldsToCompare, timestepS, out GridRes, out __DOFs, out Errors, out timestepIds);
                    return;

                    case NormType.L2noMean_approximate:
                    DGFieldComparisonNonEmb.ComputeErrors_L2noMean(FieldsToCompare, timestepS, out GridRes, out __DOFs, out Errors, out timestepIds);
                    return;

                    case NormType.L2_embedded:
                    DGFieldComparisonEmbedded.ComputeErrors_L2(FieldsToCompare, timestepS, out GridRes, out __DOFs, out Errors, out timestepIds);
                    return;

                    case NormType.L2noMean_embedded:
                    DGFieldComparisonEmbedded.ComputeErrors_L2noMean(FieldsToCompare, timestepS, out GridRes, out __DOFs, out Errors, out timestepIds);
                    return;

                    default:
                    throw new NotImplementedException();
                }
            }
        }

        /// <summary>
        /// Loads the fields <paramref name="FieldsToCompare"/> of the time-steps <paramref name="timestepS"/>,
        /// sorted by the number of cells (coarse to fine); of time-steps with equal number of cells, only one is kept
        /// (same rule as in <see cref="DGFieldComparisonNonEmb"/>).
        /// </summary>
        static List<IEnumerable<DGField>> LoadSortedFields(IEnumerable<string> FieldsToCompare, IEnumerable<ITimestepInfo> timestepS, out Guid[] timestepIds) {
            var tsS = timestepS.ToArray();
            var fields = tsS.Select(ts => (IEnumerable<DGField>)FieldsToCompare.Select(name => ts.Fields.Single(f => f.Identification == name)).ToArray()).ToList();
            var order = fields.Count.ForLoop(i => i).OrderBy(i => fields[i].First().GridDat.CellPartitioning.TotalLength).ToList();

            // filter equal grids
            while(order.Count >= 2
                && fields[order[order.Count - 1]].First().GridDat.CellPartitioning.TotalLength == fields[order[order.Count - 2]].First().GridDat.CellPartitioning.TotalLength) {
                order.RemoveAt(order.Count - 2);
            }

            timestepIds = order.Select(i => tsS[i].ID).ToArray();
            return order.Select(i => fields[i]).ToList();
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
                // explicit embedded norm: requires nested meshes (SPEC M2.3); all MPI ranks reach the same conclusion, since the test is collective
                throw new ArgumentException($"The embedded comparison (norms: {ntS.Where(nt => nt.IsEmbedded()).Distinct().ToConcatString("", ", ", "")}) requires that all meshes are nested in the finest one (and not curved), see MeshNesting.AreNested; this is not the case. Use the approximate variant (e.g. NormType.L2_approximate) or the method-automatic norms (NormType.L2, L2noMean, H1).");
            }
            if(!anyAuto)
                return ntS;
            bool _nested = nested;
            var ret = ntS.Select(nt => nt.Resolve(_nested)).ToArray();
            Console.WriteLine($"Automatic norm selection: meshes are {(nested ? "" : "not ")}nested -> {(nested ? "embedded" : "approximate")} comparison (norms: {ret.ToConcatString("", ", ", "")}).");
            return ret;
        }
    }
}
