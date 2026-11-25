using BoSSS.Application.BoSSSpad;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.XDG;
using BoSSS.Solution;
using BoSSS.Solution.Control;
using BoSSS.Solution.Gnuplot;
using BoSSS.Solution.Statistic;
using ilPSP;
using ilPSP.Tracing;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Linq;

namespace BoSSS.Foundation.IO {

    /// <summary>
    /// One-call spatial (mesh) convergence study for a set of sessions, see <see cref="SpatialConvergenceExtensions.SpatialConvergence(IEnumerable{ISessionInfo}, bool, string[], NormType[], bool, bool, Func{ISessionInfo, ITimestepInfo})"/>.
    /// </summary>
    public static class SpatialConvergenceExtensions {

        /// <summary>
        /// Spatial convergence plot for some fields, all other options at their defaults, see
        /// <see cref="SpatialConvergence(IEnumerable{ISessionInfo}, bool, string[], NormType[], bool, bool, Func{ISessionInfo, ITimestepInfo})"/>;
        /// e.g. `wmg.Sessions.SpatialConvergence("VelocityX", "Pressure")`.
        /// </summary>
        public static Plot2Ddata[,] SpatialConvergence(this IEnumerable<ISessionInfo> sessions, params string[] fieldNames) {
            return SpatialConvergence(sessions, fieldNames: (fieldNames != null && fieldNames.Length > 0) ? fieldNames : null, useMultiplot: true);
        }

        /// <summary>
        /// Spatial (mesh) convergence study in one call, e.g. `wmg.Sessions.SpatialConvergence()`:
        /// computes the errors of DG/XDG fields over a series of meshes and returns a log-log plot (one curve per DG degree),
        /// which is displayed when it is the last expression of a notebook cell.
        ///
        /// Defaults and heuristics:
        /// - **sessions:** sessions which did not terminate successfully are ignored (a note is printed);
        /// - **timestep:** the last timestep of each session (without sub-steps), see <paramref name="timestepSelector"/>;
        ///   a warning is printed if the physical times of the selected timesteps differ;
        /// - **fields:** all fields which are present in all sessions, see <paramref name="fieldNames"/>;
        /// - **grouping:** for each field, the sessions are grouped by the DG degree of that field;
        ///   groups with too few resolutions are skipped (with a warning);
        /// - **reference solution:** if <paramref name="useExactSolution"/> and the control object of every session of a group
        ///   (<see cref="ISessionInfoExtensions.GetControl"/>) contains an exact solution for the field in <see cref="AppControl.ExactSolutions"/>
        ///   (for XDG fields: for each species, key `field#species`, which takes precedence, or `field`), the error against the exact solution
        ///   is computed (at least 2 resolutions); otherwise, the solution on the finest mesh of the group is taken as reference
        ///   (experimental convergence, at least 3 resolutions; the finest mesh does not appear in the plot).
        ///   Exact solutions which were specified as delegates are not serialized, and are therefore not available here.
        /// - **norm:** <see cref="NormType.L2noMean"/> for all fields, see <paramref name="norms"/>;
        ///   the method-automatic norms (<see cref="NormType.L2"/>, <see cref="NormType.L2noMean"/>, <see cref="NormType.H1"/>) use the embedded comparison
        ///   if the meshes of a group are nested and not curved (<see cref="MeshNesting.AreNested"/>), else the approximate one;
        ///   the norm and the method actually used are printed and shown in the legend. H1 is not available against an exact solution
        ///   (the experimental convergence is used then).
        /// - **x-axis:** mesh size $h$ (<see cref="GridData.CellData.h_minGlobal"/>) or $\textrm{DOF}^{1/D}$, see <paramref name="xAxis_Is_hOrDof"/>;
        /// - **output:** one sub-plot per field (<paramref name="useMultiplot"/>) or all fields in one plot; the legend contains field, degree, norm
        ///   and the slope of a log-log regression; the numbers are available in <see cref="Plot2Ddata.dataGroups"/> (and <see cref="Plot2Ddata.Regression"/>);
        ///   a table is printed to the console.
        /// - **MPI:** comparison of meshes which are distributed differently across MPI ranks is not supported (the notebook layer is usually serial).
        /// </summary>
        /// <param name="sessions">sessions on different meshes, typically all sessions of a project, `wmg.Sessions`</param>
        /// <param name="useMultiplot">
        /// - true (default): one sub-plot per field
        /// - false: all fields in one plot (1x1 array)
        /// </param>
        /// <param name="fieldNames">fields to compare (<see cref="DGField.Identification"/>); null: all fields present in all sessions</param>
        /// <param name="norms">
        /// norm per field (same order as <paramref name="fieldNames"/>, resp. as the fields printed to the console if <paramref name="fieldNames"/> is null);
        /// null: <see cref="NormType.L2noMean"/> for all fields.
        /// </param>
        /// <param name="xAxis_Is_hOrDof">
        /// - true (default): x-axis is the mesh size $h$
        /// - false: x-axis is $\textrm{DOF}^{1/D}$
        /// </param>
        /// <param name="useExactSolution">if false, the experimental convergence is used even if exact solutions are available</param>
        /// <param name="timestepSelector">selection of the timestep in each session; null: last timestep without sub-steps</param>
        /// <returns>
        /// Array of plots: with <paramref name="useMultiplot"/>, one plot per field (unused entries are null), otherwise a 1x1 array.
        /// </returns>
        public static Plot2Ddata[,] SpatialConvergence(this IEnumerable<ISessionInfo> sessions,
            bool useMultiplot = true,
            string[] fieldNames = null,
            NormType[] norms = null,
            bool xAxis_Is_hOrDof = true,
            bool useExactSolution = true,
            Func<ISessionInfo, ITimestepInfo> timestepSelector = null) {

            using(var tr = new FuncTrace()) {

                // 1. sessions and timesteps
                // =========================
                var allSessions = sessions.ToArray();
                var Sessions = allSessions.Where(delegate (ISessionInfo s) {
                    try {
                        return s.SuccessfulTermination;
                    } catch(Exception) {
                        return false;
                    }
                }).ToArray();
                if(Sessions.Length < allSessions.Length) {
                    Console.WriteLine($"Note: {allSessions.Length - Sessions.Length} of {allSessions.Length} sessions did not terminate successfully and are ignored: "
                        + allSessions.Except(Sessions).Select(s => s.Name).ToConcatString("", ", ", ""));
                }

                timestepSelector = timestepSelector ?? DefaultTimestep;
                var tsS = new List<(ISessionInfo s, ITimestepInfo ts)>();
                foreach(var s in Sessions) {
                    var ts = timestepSelector(s);
                    if(ts == null)
                        Console.WriteLine($"Note: session '{s.Name}' ({s.ID}) has no timestep and is ignored.");
                    else
                        tsS.Add((s, ts));
                }
                if(tsS.Count < 2)
                    throw new ArgumentException($"Spatial convergence: at least 2 sessions with timesteps are required, got {tsS.Count}.");

                {
                    double tMin = tsS.Min(t => t.ts.PhysicalTime), tMax = tsS.Max(t => t.ts.PhysicalTime);
                    if(Math.Abs(tMax - tMin) > 1.0e-10 * Math.Max(1.0, Math.Abs(tMax)))
                        Console.WriteLine($"Warning: the selected timesteps have different physical times (from {tMin} to {tMax}); are these sessions of the same problem?");
                }

                // 2. load fields
                // ==============
                var fieldsPerSession = new List<DGField[]>();
                foreach(var t in tsS) {
                    tr.Info($"loading fields of session {t.s.Name}, timestep {t.ts.TimeStepNumber}...");
                    fieldsPerSession.Add(t.ts.Fields.ToArray());
                }
                int NoOfSess = tsS.Count;

                // 3. field selection and norms
                // ============================
                string[] commonFields = fieldsPerSession[0].Select(f => f.Identification)
                    .Where(name => fieldsPerSession.All(ff => ff.Any(f => f.Identification == name))).Distinct().ToArray();
                if(fieldNames == null) {
                    fieldNames = commonFields;
                } else {
                    var missing = fieldNames.Where(n => !commonFields.Contains(n)).ToArray();
                    if(missing.Length > 0)
                        throw new ArgumentException($"Spatial convergence: field(s) {missing.ToConcatString("", ", ", "")} not present in all sessions; fields present in all sessions: {commonFields.ToConcatString("", ", ", "")}.");
                }
                if(fieldNames.Length <= 0)
                    throw new ArgumentException("Spatial convergence: no field to compare (no field is present in all sessions).");
                if(norms == null) {
                    norms = fieldNames.Select(n => NormType.L2noMean).ToArray();
                } else if(norms.Length != fieldNames.Length) {
                    throw new ArgumentException($"Spatial convergence: {norms.Length} norms specified for {fieldNames.Length} fields (in this order: {fieldNames.ToConcatString("", ", ", "")}).");
                }
                Console.WriteLine($"Spatial convergence of {NoOfSess} sessions; fields and norms: {fieldNames.Select((n, i) => n + ": " + norms[i]).ToConcatString("", ", ", "")}.");

                // control objects (for exact solutions)
                AppControl[] controls = new AppControl[NoOfSess];
                if(useExactSolution) {
                    for(int k = 0; k < NoOfSess; k++) {
                        try {
                            controls[k] = tsS[k].s.GetControl();
                        } catch(Exception e) {
                            tr.Info($"unable to load control object of session {tsS[k].s.Name}: {e.GetType().Name}: {e.Message}");
                            controls[k] = null;
                        }
                    }
                }

                // 4. errors, for each field and degree
                // ====================================
                var curves = new List<(int iField, int degree, string label, double[] x, double[] err)>();
                var table = new List<string>();
                for(int iFld = 0; iFld < fieldNames.Length; iFld++) {
                    string name = fieldNames[iFld];
                    NormType nt = norms[iFld];
                    DGField GetField(int k) => fieldsPerSession[k].First(f => f.Identification == name);

                    foreach(var group in NoOfSess.ForLoop(k => k).GroupBy(k => GetField(k).Basis.Degree).OrderBy(g => g.Key)) {
                        int deg = group.Key;

                        // sort by number of cells; keep only one session per mesh size
                        var members = new List<int>();
                        foreach(int k in group.OrderBy(k => GetField(k).GridDat.CellPartitioning.TotalLength)) {
                            if(members.Count > 0 && GetField(members.Last()).GridDat.CellPartitioning.TotalLength == GetField(k).GridDat.CellPartitioning.TotalLength) {
                                Console.WriteLine($"Note: '{name}', p={deg}: sessions '{tsS[members.Last()].s.Name}' and '{tsS[k].s.Name}' have the same number of cells; only the first one is used.");
                                continue;
                            }
                            members.Add(k);
                        }

                        // exact solution available?
                        Func<string, ScalarFunction>[] exactS = members.Select(k => GetExactSolution(controls[k], GetField(k), tsS[k].ts.PhysicalTime)).ToArray();
                        bool exact = useExactSolution && exactS.All(e => e != null);
                        bool isH1 = nt == NormType.H1 || nt == NormType.H1_embedded || nt == NormType.H1_approximate;
                        if(exact && isH1) {
                            Console.WriteLine($"Note: '{name}', p={deg}: exact solution available, but H1 errors require the gradient of the exact solution; using the experimental convergence.");
                            exact = false;
                        }

                        int minRes = exact ? 2 : 3;
                        if(members.Count < minRes) {
                            Console.WriteLine($"Warning: '{name}', p={deg}: only {members.Count} resolution(s), at least {minRes} required ({(exact ? "error against exact solution" : "experimental convergence")}); skipping.");
                            continue;
                        }

                        double[] h, err;
                        long[] dofs;
                        string normLabel;
                        try {
                            if(exact) {
                                h = members.Select(k => GridHelper.ExtractGridData(GetField(k).GridDat).Cells.h_minGlobal).ToArray();
                                dofs = members.Select(k => GetDOFs(GetField(k))).ToArray();
                                err = members.Select((k, i) => GetField(k).ErrorAgainstExact(exactS[i], nt)).ToArray();
                                normLabel = $"{nt}, exact";
                            } else {
                                var fieldsList = members.Select(k => (IEnumerable<DGField>)new DGField[] { GetField(k) }).ToList();
                                NormType[] ntRes = DGFieldComparison.ResolveAutomatic(fieldsList, new[] { nt }, out _);
                                DGFieldComparison.ComputeErrors(fieldsList, out h, out var dofsD, out var errD, ntRes);
                                err = errD[name];
                                dofs = dofsD[name];
                                normLabel = ntRes[0].ToString();
                            }
                        } catch(Exception e) {
                            Console.WriteLine($"Error: '{name}', p={deg}: computation of errors failed ({e.GetType().Name}: {e.Message}); skipping.");
                            tr.Error($"'{name}', p={deg}: {e}");
                            continue;
                        }

                        int D = GetField(members[0]).GridDat.SpatialDimension;
                        double[] x = xAxis_Is_hOrDof ? h.CloneAs() : dofs.Select(n => Math.Pow(n, 1.0 / D)).ToArray();
                        double[] y = err.CloneAs();
                        Array.Sort(x, y);
                        if(y.Any(e => !(e > 0))) {
                            // e.g. auxiliary fields which are identical on all meshes; cannot be shown in a log-log plot
                            Console.WriteLine($"Note: '{name}', p={deg}: {y.Count(e => !(e > 0))} error value(s) are zero (or invalid) and are omitted from the log-log plot.");
                            var keep = y.Select(e => e > 0).ToArray();
                            x = x.Where((v, i) => keep[i]).ToArray();
                            y = y.Where((v, i) => keep[i]).ToArray();
                            if(x.Length <= 0)
                                continue;
                        }

                        string slopeStr = "n/a";
                        if(x.Length >= 2) {
                            var reg = x.LogLogRegression(y);
                            slopeStr = reg.Slope.ToString("0.00");
                        }
                        string label = $"{name}, p={deg}, {normLabel} (slope {slopeStr})";
                        curves.Add((iFld, deg, label, x, y));
                        table.Add($"{name}\t{deg}\t{normLabel}\t{slopeStr}\t[{x.Select(v => v.ToString("g4")).ToConcatString("", ", ", "")}]\t[{y.Select(v => v.ToString("g4")).ToConcatString("", ", ", "")}]");
                    }
                }

                Console.WriteLine($"field\tdegree\tnorm\tslope\t{(xAxis_Is_hOrDof ? "h" : "DOF^(1/D)")}\terror");
                foreach(var l in table)
                    Console.WriteLine(l);

                // 5. plots
                // ========
                string xLabel = xAxis_Is_hOrDof ? "h" : "DOF^{1/D}";
                Plot2Ddata NewPlot(string title) {
                    var p = new Plot2Ddata();
                    p.LogX = true;
                    p.LogY = true;
                    p.Xlabel = xLabel;
                    p.Ylabel = "error";
                    p.Title = title;
                    return p;
                }
                int[] allDegrees = curves.Select(c => c.degree).Distinct().OrderBy(d => d).ToArray();
                void AddCurve(Plot2Ddata p, (int iField, int degree, string label, double[] x, double[] err) c, int styleIndex) {
                    var g = p.AddDataGroup(c.label, c.x, c.err);
                    g.Format.SetLineColorFromIndex(styleIndex);
                    g.Format.SetPointTypeFromIndex(styleIndex);
                    g.Format.Style = Styles.LinesPoints;
                    g.Format.LineWidth = 2;
                    g.Format.PointSize = 1.4;
                }

                Plot2Ddata[,] ret;
                if(useMultiplot) {
                    int n = fieldNames.Length;
                    int cols = n <= 3 ? n : (int)Math.Ceiling(Math.Sqrt(n));
                    int rows = (int)Math.Ceiling((double)n / cols);
                    ret = new Plot2Ddata[rows, cols];
                    for(int iFld = 0; iFld < n; iFld++) {
                        var p = NewPlot(fieldNames[iFld]);
                        foreach(var c in curves.Where(c => c.iField == iFld))
                            AddCurve(p, c, Array.IndexOf(allDegrees, c.degree));
                        ret[iFld / cols, iFld % cols] = p;
                    }
                } else {
                    ret = new Plot2Ddata[1, 1];
                    var p = NewPlot(null);
                    int cnt = 0;
                    foreach(var c in curves)
                        AddCurve(p, c, cnt++);
                    ret[0, 0] = p;
                }
                return ret;
            }
        }

        /// <summary>
        /// last timestep without sub-steps
        /// </summary>
        static ITimestepInfo DefaultTimestep(ISessionInfo s) {
            var tss = s.Timesteps;
            if(tss == null || !tss.Any())
                return null;
            var main = tss.WithoutSubSteps();
            if(main == null || !main.Any())
                main = tss;
            return main.OrderBy(t => t.TimeStepNumber).Last();
        }

        static long GetDOFs(DGField f) {
            return (f is ConventionalDGField) ? f.Mapping.TotalLength : f.Mapping.GetTotalNoOfDOFs();
        }

        /// <summary>
        /// Exact solution for field <paramref name="f"/> from the control object, or null if not available.
        /// For XDG fields, every species needs an entry (`field#species`, which takes precedence, or `field`).
        /// </summary>
        static Func<string, ScalarFunction> GetExactSolution(AppControl ctrl, DGField f, double time) {
            if(ctrl == null)
                return null;
            IDictionary<string, IBoundaryAndInitialData> ex;
            try {
                ex = ctrl.ExactSolutions;
            } catch(Exception) {
                return null;
            }
            if(ex == null || ex.Count <= 0)
                return null;

            string name = f.Identification;
            IBoundaryAndInitialData Lookup(string spc) {
                if(spc != null && ex.TryGetValue(name + "#" + spc, out var r1))
                    return r1;
                if(ex.TryGetValue(name, out var r2))
                    return r2;
                return null;
            }

            string[] spcS = (f is XDGField xf) ? xf.Basis.Tracker.SpeciesNames.ToArray() : new string[] { null };
            var data = new Dictionary<string, IBoundaryAndInitialData>();
            foreach(var spc in spcS) {
                var d = Lookup(spc);
                if(d == null)
                    return null;
                data[spc ?? ""] = d;
            }

            return delegate (string spc) {
                var d = data[spc ?? ""];
                return (MultidimensionalArray input, MultidimensionalArray output) => d.EvaluateV(input, time, output);
            };
        }
    }
}
