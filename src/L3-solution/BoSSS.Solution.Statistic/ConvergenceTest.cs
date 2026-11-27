using BoSSS.Foundation;
using BoSSS.Solution.Control;
using BoSSS.Solution.Gnuplot;
using ilPSP;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;

namespace BoSSS.Solution.Statistic {

    /// <summary>
    /// Optional settings of <see cref="ConvergenceTest.SolverConvergenceTest(IEnumerable{AppControl}, string, ConvergenceTestOptions, ValueTuple{string, NormType, double, double, double}[])"/>
    /// </summary>
    public class ConvergenceTestOptions {

        /// <summary>
        /// Selects the fields of a (finished) solver which are compared; if null, <see cref="IApplication.IOFields"/> is used.
        /// (E.g., solvers with a time-slab driver provide the complete solution elsewhere.)
        /// </summary>
        public Func<IApplication, IEnumerable<DGField>> FieldSelector = null;

        /// <summary>
        /// If true, the slope must be strictly greater than the expected one (otherwise greater or equal).
        /// </summary>
        public bool StrictSlope = false;

        /// <summary>
        /// If true, the intercept of the regression is not checked.
        /// </summary>
        public bool SlopeOnly = false;

        /// <summary>
        /// If true (default), the convergence plot is written to the file `Convergence-[date].svg` in the current directory
        /// (convenient for debugging a failed test).
        /// </summary>
        public bool WritePlot = true;

        /// <summary>
        /// Physical time of a (finished) solver at which the error against an exact solution is evaluated;
        /// if null, <see cref="ExactSolutionLookup.DefaultFinalTime(AppControl)"/> is used.
        /// </summary>
        public Func<IApplication, double> ExactSolutionTime = null;

        /// <summary>
        /// Quadrature order for the errors against an exact solution, see <see cref="DGField_Norms.ErrorAgainstExact"/>;
        /// if not positive (default), 3 times the polynomial degree plus 3 is used.
        /// (Tests whose reference values were established with another order can set it explicitly.)
        /// </summary>
        public int ExactErrorQuadratureOrder = -1;
    }

    /// <summary>
    /// Utility functions to test for solver convergence
    /// </summary>
    static public class ConvergenceTest {

        /// <summary>
        /// Spatial convergence test of a solver: the solver is run for each control object,
        /// the errors of the specified fields are computed, and the regression slopes and intercepts of the errors over the mesh size are checked.
        /// </summary>
        /// <param name="__CS">
        /// One control object per mesh resolution; all controls must define the same simulation (same solver, same fields), except for the mesh.
        /// </param>
        /// <param name="Title">Title of the convergence plot.</param>
        /// <param name="options">
        /// Optional settings; null is equivalent to the defaults of <see cref="ConvergenceTestOptions"/>.
        /// </param>
        /// <param name="expectedRegressionModels">
        /// Explicit specification, by the developer of the test, for each compared field:
        /// name of the field, norm type, minimal slope, expected intercept and tolerance of the intercept.
        /// There is no default and no heuristic for the norm.
        /// </param>
        /// <remarks>
        /// **Reference solution:** it is chosen per field.
        /// If **all** control objects provide an exact solution for the field (see <see cref="ExactSolutionLookup.TryGetExactSolution(AppControl, DGField, double)"/>, i.e.
        /// `AppControl.ExactSolutions`, for XDG fields `field#species` takes precedence over `field`),
        /// the error is computed against the exact solution (<see cref="DGField_Norms.ErrorAgainstExact"/>, L2 or L2noMean;
        /// at least two meshes are required);
        /// otherwise, the error is computed experimentally, i.e., against the solution on the finest mesh (at least three meshes are required;
        /// the finest mesh is not used in the regression).
        /// H1 norms are always computed experimentally, since the gradient of the exact solution is not available.
        /// </remarks>
        /// <returns>
        /// For each entry of <paramref name="expectedRegressionModels"/>, the name, the regression slope and the intercept.
        /// </returns>
        public static (string Name, double slope, double Intercept)[] SolverConvergenceTest(this IEnumerable<AppControl> __CS, string Title, ConvergenceTestOptions options, params (string FieldName, NormType normType, double Slope, double intercept, double interceptTol)[] expectedRegressionModels) {
            options = options ?? new ConvergenceTestOptions();
            var FieldSelector = options.FieldSelector ?? (solver => solver.IOFields);
            int D = -1;
            var CS = __CS.ToArray();
            int NoOfMeshes = CS.Length;
            int NoOfFields = expectedRegressionModels.Length;

            if(NoOfMeshes < 2)
                throw new ArgumentException("At least two meshes required for a convergence test (three, if the finest solution is used as reference).");
            if(NoOfFields <= 0)
                throw new ArgumentException("No field specified.");

            var Ret = new List<(string Name, double slope, double Intercept)>();

            // step 1: compute solutions on different resolutions
            // ===================================================

            IApplication[] solvers = new IApplication[NoOfMeshes];
            try {
                // fields[k][i]: field no. i on mesh no. k
                var fields = new DGField[NoOfMeshes][];
                for(int k = 0; k < NoOfMeshes; k++) {

                    var C = CS[k];
                    var solverClass = C.GetSolverType();
                    IApplication solver = (IApplication)Activator.CreateInstance(solverClass);
                    solvers[k] = solver;

                    solver.Init(C);
                    solver.RunSolverMode();

                    if(D < 0) {
                        D = solver.Grid.SpatialDimension;
                    } else {
                        if(D != solver.Grid.SpatialDimension)
                            throw new ArgumentException("unable to compare simulations in different spatial dimensions.");
                    }

                    fields[k] = expectedRegressionModels.Select(
                        ttt => FieldSelector(solver).Where(f => f.Identification == ttt.FieldName).Single()).ToArray();
                }

                // step 2: choose reference (exact solution or finest mesh) for each field
                // =======================================================================

                var exactS = new Func<string, ScalarFunction>[NoOfFields][]; // null, if no exact solution is available for the field
                for(int i = 0; i < NoOfFields; i++) {
                    var nt = expectedRegressionModels[i].normType;
                    bool isH1 = nt == NormType.H1 || nt == NormType.H1_embedded || nt == NormType.H1_approximate;

                    var ex = new Func<string, ScalarFunction>[NoOfMeshes];
                    for(int k = 0; k < NoOfMeshes; k++) {
                        if(isH1 || !HasExactSolutions(CS[k]))
                            break;
                        double time = (options.ExactSolutionTime != null) ? options.ExactSolutionTime(solvers[k]) : CS[k].DefaultFinalTime();
                        ex[k] = CS[k].TryGetExactSolution(fields[k][i], time);
                        if(ex[k] == null)
                            break;
                    }
                    exactS[i] = ex.All(e => e != null) ? ex : null;
                }

                // step 3: compute errors in specified norms
                // ===================================================

                double[][] hS = new double[NoOfFields][];
                long[][] DOFs = new long[NoOfFields][];
                double[][] errorS = new double[NoOfFields][];
                string[] normsUsed = new string[NoOfFields];
                string[] reference = new string[NoOfFields];

                // exact solution
                for(int i = 0; i < NoOfFields; i++) {
                    if(exactS[i] == null)
                        continue;

                    var nt = expectedRegressionModels[i].normType;
                    hS[i] = NoOfMeshes.ForLoop(k => GridHelper.ExtractGridData(fields[k][i].GridDat).Cells.h_minGlobal);
                    DOFs[i] = NoOfMeshes.ForLoop(k => (fields[k][i] is ConventionalDGField) ? (long)fields[k][i].Mapping.TotalLength : (long)fields[k][i].Mapping.GetTotalNoOfDOFs());
                    errorS[i] = NoOfMeshes.ForLoop(k => fields[k][i].ErrorAgainstExact(exactS[i][k], nt, options.ExactErrorQuadratureOrder));
                    normsUsed[i] = nt.ToString();
                    reference[i] = "exact solution";
                }

                // experimental convergence
                var iExperimental = NoOfFields.ForLoop(i => i).Where(i => exactS[i] == null).ToArray();
                if(iExperimental.Length > 0) {
                    if(NoOfMeshes < 3)
                        throw new ArgumentException("At least three meshes required for convergence if finest solution is assumed to be exact (experimental convergence); no exact solution available for field(s) " + iExperimental.Select(i => "'" + expectedRegressionModels[i].FieldName + "'").ToConcatString("", ", ", "") + ".");

                    var solutionOnDifferentResolutions = NoOfMeshes.ForLoop(k => (IEnumerable<DGField>)iExperimental.Select(i => fields[k][i]).ToArray()).ToList();
                    var ntS = DGFieldComparison.ResolveAutomatic(solutionOnDifferentResolutions, iExperimental.Select(i => expectedRegressionModels[i].normType).ToArray(), out _);

                    DGFieldComparison.ComputeErrors(solutionOnDifferentResolutions, out var h_exp, out var DOFs_exp, out var errorS_exp, ntS);

                    for(int j = 0; j < iExperimental.Length; j++) {
                        int i = iExperimental[j];
                        string name = expectedRegressionModels[i].FieldName;
                        hS[i] = h_exp;
                        DOFs[i] = DOFs_exp[name];
                        errorS[i] = errorS_exp[name];
                        normsUsed[i] = ntS[j].ToString();
                        reference[i] = "finest mesh";
                    }
                }

                for(int i = 0; i < NoOfFields; i++) {
                    var ttt = expectedRegressionModels[i];
                    Console.WriteLine($"Convergence data for '{ttt.FieldName}' ({normsUsed[i]}, reference: {reference[i]}): h = [{string.Join(", ", hS[i].Select(x => x.ToString("R")))}], DOFs = [{string.Join(", ", DOFs[i].Select(x => x.ToString()))}], error = [{string.Join(", ", errorS[i].Select(x => x.ToString("R")))}]");
                }

                // step 4: check slopes & intercepts
                // ===================================================
                var RegModels = NoOfFields.ForLoop(i => hS[i].LogLogRegression(errorS[i]));
                for(int i = 0; i < NoOfFields; i++) {
                    var ttt = expectedRegressionModels[i];
                    var RegModel = RegModels[i];

                    Console.WriteLine($"Convergence slope for Error of '{ttt.FieldName}': \t{RegModel.Slope}\tIntercept: \t{RegModel.Intercept}\t(Expecting: {ttt.Slope}/{ttt.intercept - ttt.interceptTol} to {ttt.intercept + ttt.interceptTol} in norm {ttt.normType})");

                    Ret.Add((ttt.FieldName, RegModel.Slope, RegModel.Intercept));
                }

                if(options.WritePlot) {
                    var plt = new BoSSS.Solution.Gnuplot.Plot2Ddata();
                    plt.LogX = true;
                    plt.LogY = true;
                    plt.Title = Title;
                    int cnt = 0;
                    var allPoints = Enum.GetValues(typeof(PointTypes));
                    var allColors = Enum.GetValues(typeof(LineColors));
                    for(int i = 0; i < NoOfFields; i++) {
                        var ttt = expectedRegressionModels[i];
                        plt.AddDataGroup(ttt.FieldName + "-" + ttt.normType.ToString(), hS[i], errorS[i]);
                        plt.dataGroups.Last().Format.PointType = (PointTypes)allPoints.GetValue(cnt % allPoints.Length);
                        plt.dataGroups.Last().Format.LineColor = (LineColors)allColors.GetValue(cnt % allColors.Length);
                        cnt++;
                    }

                    string DateNtime = DateTime.Now.ToString("yyyyMMMdd_HHmmss");
                    plt.SaveToSVG($"Convergence-{DateNtime}.svg");
                }

                for(int i = 0; i < NoOfFields; i++) {
                    var ttt = expectedRegressionModels[i];
                    string fieldName = ttt.FieldName;
                    var RegModel = RegModels[i];

                    if(options.StrictSlope)
                        Assert.Greater(RegModel.Slope, ttt.Slope, $"Convergence Slope of {fieldName} is degenerate: got {RegModel.Slope}, expecting more than {ttt.Slope} in norm {ttt.normType}");
                    else
                        Assert.GreaterOrEqual(RegModel.Slope, ttt.Slope, $"Convergence Slope of {fieldName} is degenerate: got {RegModel.Slope}, expecting at lease {ttt.Slope} in norm {ttt.normType}");
                    if(!options.SlopeOnly) {
                        Assert.GreaterOrEqual(RegModel.Intercept, ttt.intercept - ttt.interceptTol, $"Convergence Intercept of {fieldName} is degenerate.");
                        Assert.LessOrEqual(RegModel.Intercept, ttt.intercept + ttt.interceptTol, $"Convergence Intercept of {fieldName} overshoot.");
                    }
                }

                return Ret.ToArray();
            } finally {
                foreach(var sv in solvers) {
                    sv?.Dispose();
                }
            }
        }

        /// <summary>
        /// Overload of <see cref="SolverConvergenceTest(IEnumerable{AppControl}, string, ConvergenceTestOptions, ValueTuple{string, NormType, double, double, double}[])"/> with default options.
        /// </summary>
        public static (string Name, double slope, double Intercept)[] SolverConvergenceTest(this IEnumerable<AppControl> __CS, string Title, params (string FieldName, NormType normType, double Slope, double intercept, double interceptTol)[] expectedRegressionModels) {
            return SolverConvergenceTest(__CS, Title, (ConvergenceTestOptions)null, expectedRegressionModels);
        }

        /// <summary>
        /// true, if the control object contains at least one exact solution
        /// </summary>
        static bool HasExactSolutions(AppControl C) {
            try {
                return C.ExactSolutions_EvaluatorsVec.Count > 0;
            } catch(Exception) {
                return false;
            }
        }

        /// <summary>
        /// Old name of <see cref="SolverConvergenceTest(IEnumerable{AppControl}, string, ValueTuple{string, NormType, double, double, double}[])"/>;
        /// it is no longer restricted to experimental convergence, but uses the exact solution wherever the control objects provide one.
        /// </summary>
        [Obsolete("Use 'SolverConvergenceTest'; the exact solution is now used automatically wherever the control objects provide one.")]
        public static (string Name, double slope, double Intercept)[] SolverConvergenceTest_Experimental(this IEnumerable<AppControl> __CS, string Title, params (string FieldName, NormType normType, double Slope, double intercept, double interceptTol)[] expectedRegressionModels) {
            return SolverConvergenceTest(__CS, Title, (ConvergenceTestOptions)null, expectedRegressionModels);
        }

        /// <summary>
        /// Old name of <see cref="SolverConvergenceTest(IEnumerable{AppControl}, string, ConvergenceTestOptions, ValueTuple{string, NormType, double, double, double}[])"/>.
        /// </summary>
        [Obsolete("Use 'SolverConvergenceTest' with a 'ConvergenceTestOptions' object; the exact solution is now used automatically wherever the control objects provide one.")]
        public static (string Name, double slope, double Intercept)[] SolverConvergenceTest_Experimental(this IEnumerable<AppControl> __CS, string Title, Func<IApplication, IEnumerable<DGField>> FieldSelector, bool strictSlope, bool slopeOnly, params (string FieldName, NormType normType, double Slope, double intercept, double interceptTol)[] expectedRegressionModels) {
            return SolverConvergenceTest(__CS, Title, new ConvergenceTestOptions() { FieldSelector = FieldSelector, StrictSlope = strictSlope, SlopeOnly = slopeOnly }, expectedRegressionModels);
        }

    }
}
