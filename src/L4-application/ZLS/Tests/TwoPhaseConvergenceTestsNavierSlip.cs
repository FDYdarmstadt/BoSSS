using BoSSS.Application.XNSE_Solver;
using BoSSS.Application.XNSE_Solver.Tests;
using ZwoLevelSetSolver.Tests;
using BoSSS.Solution.Control;
using BoSSS.Solution;
using BoSSS.Solution.Statistic;
using ilPSP;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// 
    /// </summary>
    [TestFixture]
    static public class TwoPhaseConvergenceTestsNavierSlip {


        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Experimental_P1() {
            Experimental(1);
        }
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Experimental_P2() {
            Experimental(2);
        }
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P1() {
            Exact(1);
        }
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P2() {
            Exact(2);
        }
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P3() {
            Exact(3);
        }
        //[Test]
        public static void FluidSolidTaylorCouetteNavierSlip_Exact_P4() {
            Exact(4);
        }

        /// <summary>
        /// Diagnostic (2026-11-09, .agent/miao/navier-slip-planar-oldform, Run D): same setup as <see cref="Exact(int)"/>
        /// (<see cref="FSTC.SmallCircleNavierSlip"/>, curved fluid-solid interface with Navier slip, l = 0.5),
        /// one mesh level per test case, no pass/fail gate; reports the L2 errors and the interface slip velocity
        /// (console output, line 'PLANAR-RESULT'); the convergence orders are computed from the reported errors.
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_P2([Values(3, 4, 5, 6)] int h) {
            ErrorReport(h, false);
        }

        /// <summary>
        /// Diagnostic for <see cref="FluidSolidTaylorCouetteNavierSlip_ErrorReport_P2"/>: same, but with the interface kept fixed
        /// (<see cref="LevelSetHandling.None"/>, as in the planar tests) instead of Lie splitting,
        /// to separate effects of the interface motion from those of the coupled discretization.
        /// </summary>
        [Test]
        public static void FluidSolidTaylorCouetteNavierSlip_ErrorReport_FixedInterface_P2([Values(3, 4, 5, 6)] int h) {
            ErrorReport(h, true);
        }

        static void ErrorReport(int h, bool fixedInterface) {
            const int p = 2;
            var Tst = new FSTaylorCouetteNavierSlip();
            BoSSS.Solution.Application.DeleteOldPlotFiles();
            var C = ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, h);
            C.ImmediatePlotPeriod = -1;
            if(fixedInterface)
                C.Timestepper_LevelSetHandling = BoSSS.Solution.XdgTimestepping.LevelSetHandling.None;
            Console.WriteLine($"Level-set handling: {C.Timestepper_LevelSetHandling}");
            var newton = new NewtonIterationMonitor();
            C.NonLinearSolver.CustomIterationCallback += newton.Callback;

            double slipLength = C.PhysicalParameters.mu_A / C.PhysicalParameters.betaS_A;
            double R = 1 + 0.25 * Math.Sqrt(2); // interface radius, see SmallCircleNavierSlip
            // fluid: u_theta(r) = A1*r + B1/r, solid velocity 0 (see FSTaylorCouetteNavierSlip.ExactSol.vA)
            double A1 = 0.678809192607663, B1 = -0.715236770430651;
            double exactSlip = A1 * R + B1 / R;
            double exactShearRate = -2 * B1 / (R * R); // e_theta . (grad u + grad u^T) . e_r
            double[] phiProbe = new[] { 0.3, 1.1, 2.0, 3.5, 5.0 };

            using(var solver = new ZLS()) {
                solver.Init(C);
                Exception solverFailure = null;
                try {
                    solver.RunSolverMode();
                } catch(Exception e) {
                    solverFailure = e;
                    Console.WriteLine($"solver failed: {e.GetType().Name}: {e.Message}");
                }

                // the interface normal and tangent vary along the interface: evaluate point by point
                var results = new List<PlanarCouetteRunResult>();
                foreach(double phi in phiProbe) {
                    double[] er = new[] { Math.Cos(phi), Math.Sin(phi) };
                    double[] et = new[] { -Math.Sin(phi), Math.Cos(phi) };
                    double[] n = new[] { -er[0], -er[1] }; // fluid (outside) -> solid (inside)
                    var Rk = PlanarCouetteDiagnostics.Evaluate(solver, C, newton, $"FluidSolidTaylorCouetteNavierSlip(p={p},h={h},phi={phi}" + (fixedInterface ? ",fixedInterface" : "") + ")", p, h,
                        slipLength, double.NaN, C.dtMax, C.NoOfTimesteps, C.Material.Density,
                        exactSlip, exactShearRate, et, n, new[] { new[] { R * er[0], R * er[1] } }, Tst.GetPress);
                    if(solverFailure != null)
                        Rk.SolverSuccess = false;
                    results.Add(Rk);
                }
                PlanarCouetteDiagnostics.Print(results[0]);
                foreach(var Rk in results.Skip(1))
                    Console.WriteLine(Rk.ToRow());

                if(solverFailure != null)
                    System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(solverFailure).Throw();
            }
        }

        public static void Experimental(int p = 2) {
            //double dt = 1.0e200;
            // --test=ZwoLevelSetSolver.Tests.SolidOnlyTests.RotationConvergenceTest

            BoSSS.Solution.Application.DeleteOldPlotFiles();

            var Tst = new FSTaylorCouetteNavierSlip();

            List<ZLS_Control> controlFiles = new List<ZLS_Control>();

            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 3));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 4));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 5));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 6));
            //if(p < 2)
            //    controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 7));

            //foreach(var c in controlFiles) {
            //    Assert.IsTrue(c.SkipSolveAndEvaluateResidual == false);
            //    c.dtFixed = dt;
            //    Assert.IsTrue(c.TimesteppingMode == BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady);
            //    c.NonLinearSolver.SolverCode = BoSSS.Solution.Control.NonLinearSolverCode.Newton;
            //    c.NonLinearSolver.ConvergenceCriterion = 0.0; // as accurate as possible
            //    c.NonLinearSolver.MaxSolverIterations = 100; 
            //}

            controlFiles.SolverConvergenceTest_Experimental("SolverConvP" + p,
                (VariableNames.DisplacementX, NormType.L2_embedded, p - 1.5, 0, 100000),
                (VariableNames.DisplacementY, NormType.L2_embedded, p - 1.5, 0, 100000),
                (BoSSS.Solution.NSECommon.VariableNames.Pressure, NormType.L2noMean_embedded, p - 1.5, 0, 100000),
                (BoSSS.Solution.NSECommon.VariableNames.VelocityX, NormType.L2_embedded, p - 1.5, 0, 100000),
                (BoSSS.Solution.NSECommon.VariableNames.VelocityY, NormType.L2_embedded, p - 1.5, 0, 100000)
                );

        }

        public static void Exact(int p = 2) {
            //double dt = 1.0e200;
            // --test=ZwoLevelSetSolver.Tests.SolidOnlyTests.RotationConvergenceTest

            var Tst = new FSTaylorCouetteNavierSlip();

            BoSSS.Solution.Application.DeleteOldPlotFiles();
            List<ZLS_Control> controlFiles = new List<ZLS_Control>();
            //var cs = new ZLS_Control[4]

            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 3));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 4));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 5));
            controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 6));
            if(p < 2)
                controlFiles.Add(ZwoLevelSetSolver.Tests.FSTC.SmallCircleNavierSlip(Tst, p, 7));

            var cs = controlFiles.ToArray();

            //foreach(var c in controlFiles) {
            //    Assert.IsTrue(c.SkipSolveAndEvaluateResidual == false);
            //    c.dtFixed = dt;
            //    Assert.IsTrue(c.TimesteppingMode == BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady);
            //    c.NonLinearSolver.SolverCode = BoSSS.Solution.Control.NonLinearSolverCode.Newton;
            //    c.NonLinearSolver.ConvergenceCriterion = 0.0; // as accurate as possible
            //    c.NonLinearSolver.MaxSolverIterations = 100; 
            //}

            SolverConvergenceTest_Exact(Tst, cs, true, new[] {
                ("DisplacementX", p + 1 - 0.6, -1.568, 3.0),
                ("DisplacementY", p + 1 - 0.6, -1.568, 3.0),
                ("VelocityX", p + 1 - 0.5, -1.04, 3.0), 
                ("VelocityY", p + 1 - 0.5, -1.04, 3.0), 
                ("Pressure", p - 0.5, -0.507, 3.0)}
                );

        }

        private static (string Name, double slope, double Intercept)[] SolverConvergenceTest_Exact(IZLSTest Tst, ZLS_Control[] CS, bool useExactSolution, (string Name, double Slope, double intercept, double interceptTol)[] RegResults) {
            int D = Tst.SpatialDimension;
            //var CS = __CS.ToArray();
            int NoOfMeshes = CS.Length;

            //if(RegResults.Length != D + 1)
            //    throw new ArgumentException("Expecting slopes for velocity and pressure.");

            var Ret = new List<(string Name, double slope, double Intercept)>();

            if(useExactSolution) {
                if(NoOfMeshes < 2)
                    throw new ArgumentException("At least two meshes required for convergence against exact solution.");

                MultidimensionalArray errorS = null;
                string[] Names = null;

                double[] hS = new double[NoOfMeshes];
                ZLS[] solvers = new ZLS[NoOfMeshes];
                //IApplication[] solvers = new IApplication[NoOfMeshes];

                for(int k = 0; k < CS.Length; k++) {

                    var C = CS[k];
                    //using(var solver = new XNSE()) {
                    //var solverClass = C.GetSolverType();
                    //IApplication solver = (IApplication)Activator.CreateInstance(solverClass);
                    var solver = new ZLS();
                    solvers[k] = solver;

                    {
                        //Console.WriteLine("Warning! - enabled immediate plotting");
                        //C.ImmediatePlotPeriod = 1;
                        //C.SuperSampling = 3;

                        solver.Init(C);
                        solver.RunSolverMode();

                        //-------------------Evaluate Error ---------------------------------------- 
                        var evaluator = new ZLSErrorEvaluator<ZLS_Control>(solver);
                        double[] LastErrors = evaluator.ComputeL2Error(Tst.steady ? 0.0 : Tst.dt, C);
                        double[] ErrThresh = Tst.AcceptableL2Error;


                        if(k == 0) {
                            errorS = MultidimensionalArray.Create(NoOfMeshes, LastErrors.Length);
                            Names = new string[LastErrors.Length];
                            if(RegResults.Length != Names.Length)
                                throw new ArgumentOutOfRangeException();
                        } else {
                            if(LastErrors.Length != Names.Length)
                                throw new ApplicationException();
                        }

                        if(LastErrors.Length != ErrThresh.Length)
                            throw new ApplicationException();
                        for(int i = 0; i < ErrThresh.Length; i++) {
                            Console.WriteLine($"L2 error, '{solver.Operator.DomainVar[i]}': \t{LastErrors[i]}");
                            Names[i] = solver.Operator.DomainVar[i];
                        }

                        errorS.SetRow(k, LastErrors);
                        hS[k] = evaluator.GetGrid_h();
                    }

                }

                for(int i = 0; i < errorS.GetLength(1); i++) {
                    var RegModel = hS.LogLogRegression(errorS.GetColumn(i));
                    var RegRef = RegResults.Single(ttt => ttt.Name == Names[i]);
                    Console.WriteLine($"Convergence slope for Error of '{Names[i]}': \t{RegModel.Slope}\tIntercept: \t{RegModel.Intercept}\t(Expecting: {RegRef.Slope}, {RegRef.intercept}+/-{RegRef.interceptTol})");
                    Ret.Add((Names[i], RegModel.Slope, RegModel.Intercept));
                }

                for(int i = 0; i < errorS.GetLength(1); i++) {
                    var RegModel = hS.LogLogRegression(errorS.GetColumn(i));
                    var RegRef = RegResults.Single(ttt => ttt.Name == Names[i]);


                    Assert.GreaterOrEqual(RegModel.Slope, RegRef.Slope, $"Convergence Slope of {Names[i]} is degenerate.");
                    Assert.GreaterOrEqual(RegModel.Intercept, RegRef.intercept - RegRef.interceptTol, $"Convergence Intercept of {Names[i]} is degenerate.");
                    Assert.LessOrEqual(RegModel.Intercept, RegRef.intercept + RegRef.interceptTol, $"Convergence Intercept of {Names[i]} overshoot.");
                }

                foreach(var s in solvers) {
                    s.Dispose();
                }
            } else {
                if(NoOfMeshes < 3)
                    throw new ArgumentException("At least three meshes required for convergence if finest solution is assumed to be exact.");



                //BoSSS.Solution.Statistic.ConvergenceTest.SolverConvergenceTest_Experimental(
                //    CS,
                //    "Experimental Convergence",
                //    (D + 1).ForLoop(iVar => (iVar < D ? VariableNames.Velocity_d(iVar) : VariableNames.Pressure,
                //                             iVar < D ? NormType.L2_approximate : NormType.L2noMean_approximate,
                //                             RegResults[iVar].Slope,
                //                             RegResults[iVar].intercept, RegResults[iVar].interceptTol)));

            }



            return Ret.ToArray();


        }



    }
}
