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
    /// Utility functions to test for solver convergence
    /// </summary>
    static public class ConvergenceTest {

        /*
        public static void XNSESolverConvergenceTest(AppControl[] CS, bool useExactSolution, double[] ExpectedSlopes) {
            int D;
            int NoOfMeshes = CS.Length;

            double[] hS = new double[NoOfMeshes];
            MultidimensionalArray errorS = null;
            string[] Names = null;

            IApplication[] solvers = new IApplication[NoOfMeshes];
            if (useExactSolution) {

                if (NoOfMeshes < 2)
                    throw new ArgumentException("At least two meshes required for convergence against exact solution.");

                for (int k = 0; k < CS.Length; k++) {

                    var C = CS[k];
                    //using(var solver = new XNSE()) {
                    var solverClass = C.GetSolverType();
                    IApplication solver = (IApplication) Activator.CreateInstance(solverClass);
                    solvers[k] = solver;
                    {
                        //Console.WriteLine("Warning! - enabled immediate plotting");
                        //C.ImmediatePlotPeriod = 1;
                        //C.SuperSampling = 3;

                        solver.Init(C);
                        solver.RunSolverMode();

                        //-------------------Evaluate Error ---------------------------------------- 
                        var evaluator = new XNSEErrorEvaluator<XNSE_Control>(solver);
                        double[] LastErrors = evaluator.ComputeL2Error(Tst.steady ? 0.0 : Tst.dt, C);
                        double[] ErrThresh = Tst.AcceptableL2Error;

                        if (k == 0) {
                            errorS = MultidimensionalArray.Create(NoOfMeshes, LastErrors.Length);
                            Names = new string[LastErrors.Length];
                            if (ExpectedSlopes.Length != Names.Length)
                                throw new ArgumentOutOfRangeException();
                        } else {
                            if (LastErrors.Length != Names.Length)
                                throw new ApplicationException();
                        }

                        if (LastErrors.Length != ErrThresh.Length)
                            throw new ApplicationException();
                        for (int i = 0; i < ErrThresh.Length; i++) {
                            Console.WriteLine($"L2 error, '{solver.Operator.DomainVar[i]}': \t{LastErrors[i]}");
                            Names[i] = solver.Operator.DomainVar[i];
                        }

                        errorS.SetRow(k, LastErrors);
                        hS[k] = evaluator.GetGrid_h();
                    }

                }
            } else {
                if (NoOfMeshes < 3)
                    throw new ArgumentException("At least three meshes required for convergence if finest solution is assumed to be exact.");
                throw new NotImplementedException("todo");
            }

            for (int i = 0; i < errorS.GetLength(1); i++) {
                var slope = hS.LogLogRegression(errorS.GetColumn(i));

                Console.WriteLine($"Convergence slope for Error of '{Names[i]}': \t{slope}\t(Expecting: {ExpectedSlopes[i]})");
            }

            for (int i = 0; i < errorS.GetLength(1); i++) {
                var slope = hS.LogLogRegression(errorS.GetColumn(i));
                Assert.IsTrue(slope >= ExpectedSlopes[i], $"Convergence Slope of {Names[i]} is degenerate.");
            }

            foreach (var s in solvers) {
                s.Dispose();
            }
        }
        */

        /// <summary>
        /// 
        /// </summary>
        /// <param name="__CS"></param>
        /// <param name="Title"></param>
        /// <param name="expectedRegressionModels">
        /// intercept is ?
        /// </param>
        /// <returns></returns>
        /// <exception cref="ArgumentException"></exception>
        public static (string Name, double slope, double Intercept)[] SolverConvergenceTest_Experimental(this IEnumerable<AppControl> __CS, string Title, params (string FieldName, NormType normType, double Slope, double intercept, double interceptTol)[] expectedRegressionModels) {
            return SolverConvergenceTest_Experimental(__CS, Title, null, false, false, expectedRegressionModels);
        }

        /// <summary>
        /// Variant of <see cref="SolverConvergenceTest_Experimental(IEnumerable{AppControl}, string, ValueTuple{string, NormType, double, double, double}[])"/>
        /// with a customizable selection of the compared fields and slope checks.
        /// </summary>
        /// <param name="__CS"></param>
        /// <param name="Title"></param>
        /// <param name="FieldSelector">
        /// Selects the fields of a (finished) solver which are compared; if null, <see cref="IApplication.IOFields"/> is used.
        /// (E.g., solvers with a time-slab driver provide the complete solution elsewhere.)
        /// </param>
        /// <param name="strictSlope">
        /// If true, the slope must be strictly greater than the expected one (otherwise greater or equal).
        /// </param>
        /// <param name="slopeOnly">
        /// If true, the intercept of the regression is not checked.
        /// </param>
        /// <param name="expectedRegressionModels"></param>
        public static (string Name, double slope, double Intercept)[] SolverConvergenceTest_Experimental(this IEnumerable<AppControl> __CS, string Title, Func<IApplication, IEnumerable<DGField>> FieldSelector, bool strictSlope, bool slopeOnly, params (string FieldName, NormType normType, double Slope, double intercept, double interceptTol)[] expectedRegressionModels) {
            FieldSelector = FieldSelector ?? (solver => solver.IOFields);
            int D = -1;
            var CS = __CS.ToArray();
            int NoOfMeshes = CS.Length;

            if(CS.Length < 3)
                throw new ArgumentException("At least three meshes required for convergence if finest solution is assumed to be exact (experimental convergence).");

            var Ret = new List<(string Name, double slope, double Intercept)>();

            // step 1: compute solutions on different resolutions
            // ===================================================

            IApplication[] solvers = new IApplication[NoOfMeshes];
            try {
            List<IEnumerable<DGField>> solutionOnDifferentResolutions = new List<IEnumerable<DGField>>();
            {

                if (NoOfMeshes < 2)
                    throw new ArgumentException("At least two meshes required for convergence against exact solution.");

                for (int k = 0; k < CS.Length; k++) {

                    var C = CS[k];
                    //using(var solver = new XNSE()) {
                    var solverClass = C.GetSolverType();
                    IApplication solver = (IApplication) Activator.CreateInstance(solverClass);
                    solvers[k] = solver;
                    {
                        //Console.WriteLine("Warning! - enabled immediate plotting");
                        //C.ImmediatePlotPeriod = 1;
                        //C.SuperSampling = 3;

                        solver.Init(C);
                        solver.RunSolverMode();

                        if(D < 0) {
                            D = solver.Grid.SpatialDimension;
                        } else {
                            if(D != solver.Grid.SpatialDimension)
                                throw new ArgumentException("unable to compare simulations in different spatial dimensions.");
                        }

                       

                        var solutionAtResolutions = expectedRegressionModels.Select(
                            ttt => FieldSelector(solver).Where(f => f.Identification == ttt.FieldName).Single());

                        solutionOnDifferentResolutions.Add(solutionAtResolutions.ToArray());
                    }

                }
            }

            // step 2: compute errors in specified norms
            // ===================================================

            DGFieldComparison.ComputeErrors(
                solutionOnDifferentResolutions, out var hS, out var DOFs, out var errorS, expectedRegressionModels.Select(ttt => ttt.normType).ToArray());

            


            foreach(var ttt in expectedRegressionModels) {
                Console.WriteLine($"Convergence data for '{ttt.FieldName}' ({ttt.normType}): h = [{string.Join(", ", hS.Select(x => x.ToString("R")))}], DOFs = [{string.Join(", ", DOFs[ttt.FieldName].Select(x => x.ToString()))}], error = [{string.Join(", ", errorS[ttt.FieldName].Select(x => x.ToString("R")))}]");
            }

            // step 3: check slopes & intercepts
            // ===================================================
            foreach(var ttt in expectedRegressionModels) {
                string fieldName = ttt.FieldName;
                
                var RegModel = hS.LogLogRegression(errorS[fieldName]);

                Console.WriteLine($"Convergence slope for Error of '{fieldName}': \t{RegModel.Slope}\tIntercept: \t{RegModel.Intercept}\t(Expecting: {ttt.Slope}/{ttt.intercept - ttt.interceptTol} to {ttt.intercept + ttt.interceptTol} in norm {ttt.normType})");
                
                

                Ret.Add((fieldName, RegModel.Slope, RegModel.Intercept));
            }

            var plt = new BoSSS.Solution.Gnuplot.Plot2Ddata();
            plt.LogX = true;
            plt.LogY = true;
            plt.Title = Title;
            int cnt = 0;
            var allPoints = Enum.GetValues(typeof(PointTypes));
            var allColors = Enum.GetValues(typeof(LineColors));
            foreach(var ttt in expectedRegressionModels) {
                plt.AddDataGroup(ttt.FieldName + "-" + ttt.normType.ToString(), hS, errorS[ttt.FieldName]);
                plt.dataGroups.Last().Format.PointType = (PointTypes) allPoints.GetValue(cnt % allPoints.Length);
                plt.dataGroups.Last().Format.LineColor = (LineColors) allColors.GetValue(cnt % allColors.Length);
                cnt++;
            }

            string DateNtime = DateTime.Now.ToString("yyyyMMMdd_HHmmss");           
            plt.SaveToSVG($"Convergence-{DateNtime}.svg");



            foreach(var ttt in expectedRegressionModels) {
                string fieldName = ttt.FieldName;
                
                var RegModel = hS.LogLogRegression(errorS[fieldName]);

                if(strictSlope)
                    Assert.Greater(RegModel.Slope, ttt.Slope, $"Convergence Slope of {fieldName} is degenerate: got {RegModel.Slope}, expecting more than {ttt.Slope} in norm {ttt.normType}");
                else
                    Assert.GreaterOrEqual(RegModel.Slope, ttt.Slope, $"Convergence Slope of {fieldName} is degenerate: got {RegModel.Slope}, expecting at lease {ttt.Slope} in norm {ttt.normType}");
                if(!slopeOnly) {
                    Assert.GreaterOrEqual(RegModel.Intercept, ttt.intercept - ttt.interceptTol, $"Convergence Intercept of {fieldName} is degenerate.");
                    Assert.LessOrEqual(RegModel.Intercept, ttt.intercept + ttt.interceptTol, $"Convergence Intercept of {fieldName} overshoot.");
                }
            }

            return Ret.ToArray();
            } finally {
                foreach (var sv in solvers) {
                    sv?.Dispose();
                }
            }
        }

    }
}
