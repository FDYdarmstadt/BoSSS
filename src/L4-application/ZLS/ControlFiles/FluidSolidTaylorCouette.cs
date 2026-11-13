using BoSSS.Application.XNSE_Solver;
using BoSSS.Application.XNSE_Solver.PhysicalBasedTestcases.PrintingNip;
using BoSSS.Application.XNSE_Solver.Tests;
using ZwoLevelSetSolver.Tests;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.IO;
using BoSSS.Solution.Control;
using BoSSS.Solution.LevelSetTools;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using BoSSS.Solution.Timestepping;
using BoSSS.Solution.XdgTimestepping;
using BoSSS.Solution.XNSECommon;
using BoSSS.Solution.Utils;
using ilPSP;
using ilPSP.Utils;
using System;
using System.Collections.Generic;
using ZwoLevelSetSolver.SolidPhase;
using static BoSSS.Solution.Control.AppControl;
using ilPSP.LinSolvers.PARDISO;
using System.CodeDom.Compiler;

namespace ZwoLevelSetSolver.Tests {
    public static class FSTC {

        public static ZLS_Control Circle(int p = 2, int h = 3, int AMRlvl = 0, double BeamDensity = 0.1) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            AppControl._TimesteppingMode compMode = AppControl._TimesteppingMode.Transient;

            // basic database options
            // ======================
            #region db
            //string DbPath = @"C:\Databases\ZLS_GummiLippe";
            C.savetodb = false;
            //C.DbPath = DbPath;
            C.ProjectName = "Fluid-Solid-Taylor-Couette";
            //C.ProjectDescription = "Fluid-Solid-Taylor-Couette";

            C.ContinueOnIoError = false;

            //C.LogValues = XNSE_Control.LoggingValues.MovingContactLine;
            //C.PostprocessingModules.Add(new MovingContactLineLogging());

            // restart
            //Guid restartID = new Guid("1e7248ea-dd9e-49ee-b7c7-ee33c61c2dda");
            //C.RestartInfo = new Tuple<Guid, BoSSS.Foundation.IO.TimestepNumber>(restartID, "83");

            #endregion

            // Physical Parameters
            // ===================
            #region physics

            C.PhysicalParameters.rho_A = 1.3;
            //C.PhysicalParameters.rho_B = 0.1;
            C.PhysicalParameters.mu_A = 0.2;
            //C.PhysicalParameters.mu_B = 0.05;
            C.PhysicalParameters.Sigma = 0.9;

            C.PhysicalParameters.IncludeConvection = true;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = 0.2,
                Lame2 = 10,
                Density = BeamDensity
            };
            #endregion

            // grid generation
            // ===============
            #region grid

            double xLeft = -2;
            double xRight = 2;
            double yTop = 2;
            double yBottom = -2;
            int kelem = Convert.ToInt32(Math.Pow(2, h));

            double[] CutOut1Point1 = new double[2] { 0.5, -0.5 };
            double[] CutOut1Point2 = new double[2] { -0.5, 0.5 };

            var CutOut1 = new BoSSS.Platform.Utils.Geom.BoundingBox(2);
            CutOut1.AddPoint(CutOut1Point1);
            CutOut1.AddPoint(CutOut1Point2);

            //*
            C.GridFunc = delegate () {

                double[] Xnodes = GenericBlas.Linspace(xLeft, xRight, kelem + 1);
                double[] Ynodes = GenericBlas.Linspace(yBottom, yTop, kelem + 1);
                var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, CutOuts: CutOut1);

                grd.EdgeTagNames.Add(1, "wall_lower");
                grd.EdgeTagNames.Add(2, "wall_upper");
                grd.EdgeTagNames.Add(3, "wall_left");
                grd.EdgeTagNames.Add(4, "wall_right");
                grd.EdgeTagNames.Add(5, "wall_inside");

                grd.DefineEdgeTags(delegate (double[] X) {
                    byte et = 5;

                    if(Math.Abs(X[1] - yBottom) <= 1.0e-8)
                        et = 1;
                    if(Math.Abs(X[1] - yTop) <= 1.0e-8)
                        et = 2;
                    if(Math.Abs(X[0] - xLeft) <= 1.0e-8)
                        et = 3;
                    if(Math.Abs(X[0] - xRight) <= 1.0e-8)
                        et = 4;

                    return et;
                });

                return grd;
            };
            //*/


            #endregion

            // Initial Values
            // ==============
            #region init

            Func<double[], double> PhiFunc = (X => -1);
            C.InitialValues_Evaluators.Add("Phi", PhiFunc);

            Func<double[], double> Phi1Func = delegate (double[] X) {
                return -(X[1] * X[1] + X[0] * X[0] - (1 + 0.25 * Math.Sqrt(2)) * (1 + 0.25 * Math.Sqrt(2)));
            };

            C.InitialValues_Evaluators.Add(VariableNames.SolidLevelSetCG, Phi1Func);

            double A1 = 0.922554663967561;
            double B1 = -1.690218655870246;
            double A2 = 0.067608746234810;
            double B2 = -0.033804373117405;

            double InletVelocityX(double[] X, double t, double A, double B) {
                return -(A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[1] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }
            double InletVelocityY(double[] X, double t, double A, double B) {
                return (A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[0] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }

            double PreDisplacementX(double[] X, double t, double A, double B) {
                if(t < 5) {
                    t = 0;
                } else if(t < 15) {
                    t = (t - 5) * 0.1;
                } else { 
                    t = 1; }
                return t * (-(A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[1] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]));
            }
            double PreDisplacementY(double[] X, double t, double A, double B) {
                if(t < 5) {
                    t = 0;
                } else if(t < 15) {
                    t = (t - 5) * 0.1;
                } else {
                    t = 1;
                }
                return t * ((A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[0] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]));
            }

            //C.InitialValues_Evaluators.Add("VelocityX#A", X => InletVelocityX(X));
            //C.InitialValues_Evaluators.Add("VelocityY#A", X => InletVelocityY(X));
            //C.InitialValues_Evaluators.Add("DisplacementX#C", X => PreDisplacementX(X));
            //C.InitialValues_Evaluators.Add("DisplacementY#C", X => PreDisplacementY(X));
            C.InitialValues_Evaluators.Add("Pressure#C", X => 0);

            #endregion

            // boundary conditions
            // ===================
            #region BC
            C.AddBoundaryValue("wall_lower", "VelocityX", (X, t) => InletVelocityX(X, t, A1, B1));
            C.AddBoundaryValue("wall_lower", "VelocityY", (X, t) => InletVelocityY(X, t, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityX", (X, t) => InletVelocityX(X, t, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityY", (X, t) => InletVelocityY(X, t, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityX", (X, t) => InletVelocityX(X, t, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityY", (X, t) => InletVelocityY(X, t, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityX", (X, t) => InletVelocityX(X, t, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityY", (X, t) => InletVelocityY(X, t, A1, B1));
            C.AddBoundaryValue("wall_inside", "DisplacementX", (X, t) => PreDisplacementX(X, t, A2, B2));
            C.AddBoundaryValue("wall_inside", "DisplacementY", (X, t) => PreDisplacementY(X, t, A2, B2));
            #endregion

            // misc. solver options
            // ====================
            #region solver
            C.AdvancedDiscretizationOptions.GNBC_Localization = NavierSlip_Localization.Bulk;
            C.AdvancedDiscretizationOptions.GNBC_SlipLength = NavierSlip_SlipLength.Prescribed_Beta;
            C.PhysicalParameters.sliplength = 0.001;

            //C.AdvancedDiscretizationOptions.CellAgglomerationThreshold = 0.2;
            //C.AdvancedDiscretizationOptions.PenaltySafety = 40;
            //C.AdvancedDiscretizationOptions.UseGhostPenalties = true;

            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 2;
            //C.Solver_MaxIterations = 50;
            C.NonLinearSolver.ConvergenceCriterion = 1e-8;
            //C.Solver_ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.Standard;
            C.AdaptiveMeshRefinement = false;
            C.activeAMRlevelIndicators.Add(new AMRonNarrowband { maxRefinementLevel = AMRlvl });
            C.AMR_startUpSweeps = AMRlvl;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            #endregion

            // Timestepping
            // ============
            #region time

            //C.CheckJumpConditions = true;

            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;

            C.TimesteppingMode = compMode;
            double dt = 1;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = 20;
            C.saveperiod = 1;

            #endregion

            return C;
        }

        public static ZLS_Control SmallCircle(IZLSTest tst, int p = 2, int h = 3, int AMRlvl = 0, double BeamDensity = 0.1) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            // basic database options
            // ======================
            #region db
            //string DbPath = @"C:\Databases\ZLS_GummiLippe";
            C.savetodb = false;
            //C.DbPath = DbPath;
            C.ProjectName = "Fluid-Solid-Taylor-Couette";
            //C.ProjectDescription = "Fluid-Solid-Taylor-Couette";

            C.ContinueOnIoError = false;

            //C.LogValues = XNSE_Control.LoggingValues.MovingContactLine;
            //C.PostprocessingModules.Add(new MovingContactLineLogging());

            // restart
            //Guid restartID = new Guid("1e7248ea-dd9e-49ee-b7c7-ee33c61c2dda");
            //C.RestartInfo = new Tuple<Guid, BoSSS.Foundation.IO.TimestepNumber>(restartID, "83");

            #endregion

            // Physical Parameters
            // ===================
            #region physics

            C.PhysicalParameters.rho_A = 1.3;
            //C.PhysicalParameters.rho_B = 0.1;
            C.PhysicalParameters.mu_A = 0.2;
            //C.PhysicalParameters.mu_B = 0.05;
            C.PhysicalParameters.Sigma = 0.9;

            C.PhysicalParameters.betaS_A = C.PhysicalParameters.mu_A / 0.0;

            C.PhysicalParameters.IncludeConvection = true;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = 0.2,
                Lame2 = 10,
                Density = BeamDensity
            };
            #endregion

            // grid generation
            // ===============
            #region grid

            double xLeft = -2;
            double xRight = 2;
            double yTop = 2;
            double yBottom = -2;
            int kelem = Convert.ToInt32(Math.Pow(2, h));

            double[] CutOut1Point1 = new double[2] { 0.5, -0.5 };
            double[] CutOut1Point2 = new double[2] { -0.5, 0.5 };

            var CutOut1 = new BoSSS.Platform.Utils.Geom.BoundingBox(2);
            CutOut1.AddPoint(CutOut1Point1);
            CutOut1.AddPoint(CutOut1Point2);

            //*
            C.GridFunc = delegate () {

                double[] Xnodes = GenericBlas.Linspace(xLeft, xRight, kelem + 1);
                double[] Ynodes = GenericBlas.Linspace(yBottom, yTop, kelem + 1);
                var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, CutOuts: CutOut1);

                grd.EdgeTagNames.Add(1, "wall_lower");
                grd.EdgeTagNames.Add(2, "wall_upper");
                grd.EdgeTagNames.Add(3, "wall_left");
                grd.EdgeTagNames.Add(4, "wall_right");
                grd.EdgeTagNames.Add(5, "wall_inside");

                grd.DefineEdgeTags(delegate (double[] X) {
                    byte et = 5;

                    if(Math.Abs(X[1] - yBottom) <= 1.0e-8)
                        et = 1;
                    if(Math.Abs(X[1] - yTop) <= 1.0e-8)
                        et = 2;
                    if(Math.Abs(X[0] - xLeft) <= 1.0e-8)
                        et = 3;
                    if(Math.Abs(X[0] - xRight) <= 1.0e-8)
                        et = 4;

                    return et;
                });

                return grd;
            };
            //*/


            #endregion

            // Initial Values
            // ==============
            #region init

            Func<double[], double> PhiFunc = (X => -1);
            C.InitialValues_Evaluators.Add("Phi", PhiFunc);

            Func<double[], double> Phi1Func = delegate (double[] X) {
                return -(X[1] * X[1] + X[0] * X[0] - (1 + 0.25 * Math.Sqrt(2)) * (1 + 0.25 * Math.Sqrt(2)));
            };

            C.InitialValues_Evaluators.Add(VariableNames.SolidLevelSetCG, Phi1Func);

            double A1 = 0.922554663967561;
            double B1 = -1.690218655870246;
            double A2 = 0.135217492469620;
            double B2 = -0.033804373117405;

            double InletVelocityX(double[] X, double A, double B) {
                return -(A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[1] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }
            double InletVelocityY(double[] X, double A, double B) {
                return (A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[0] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }

            //C.InitialValues_Evaluators.Add("VelocityX#A", X => InletVelocityX(X, A1, B1));
            //C.InitialValues_Evaluators.Add("VelocityY#A", X => InletVelocityY(X, A1, B1));
            //C.InitialValues_Evaluators.Add("DisplacementX#C", X => InletVelocityX(X, A2, B2));
            //C.InitialValues_Evaluators.Add("DisplacementY#C", X => InletVelocityY(X, A2, B2));
            //C.InitialValues_Evaluators.Add("Pressure#C", X => 0);


            #endregion

            // boundary conditions
            // ===================
            #region BC
            C.AddBoundaryValue("wall_lower", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_lower", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_inside", "DisplacementX", X => InletVelocityX(X, A2, B2));
            C.AddBoundaryValue("wall_inside", "DisplacementY", X => InletVelocityY(X, A2, B2));

            // initial values and exact solution
            // =================================

            

            int D = tst.SpatialDimension;

            foreach(var spc in new[] { "A", "B", "C" }) {
                C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Pressure, spc, tst.GetPress(spc));
                for(int d = 0; d < D; d++) {
                    C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d), spc, tst.GetU(spc, d));
                    C.AddExactSolution(VariableNames.DisplacementComponent(d), spc, tst.GetDis(spc, d));
                }

                for(int d = 0; d < D; d++) {
                    C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d) + "#" + spc, tst.GetU(spc, d).Convert_Xt2X(0.0));
                    C.InitialValues_Evaluators.Add(VariableNames.DisplacementComponent(d) + "#" + spc, tst.GetDis(spc, d).Convert_Xt2X(0.0));
                    //var Gravity_d = tst.GetF(spc, d).Convert_X2Xt();
                    //C.SetGravity(spc, d, Gravity_d);
                }

                C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Pressure + "#" + spc, tst.GetPress(spc).Convert_Xt2X(0.0));
            }

            #endregion

            // misc. solver options
            // ====================
            #region solver


            //C.AdvancedDiscretizationOptions.CellAgglomerationThreshold = 0.2;
            //C.AdvancedDiscretizationOptions.PenaltySafety = 40;
            //C.AdvancedDiscretizationOptions.UseGhostPenalties = true;

            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 2;
            //C.Solver_MaxIterations = 50;
            C.NonLinearSolver.ConvergenceCriterion = 1e-8;
            //C.Solver_ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            //C.SkipSolveAndEvaluateResidual = true; 

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.Standard;
            C.StokesExtentionUseBCmap = StokesExtentionBoundaryOption.ZeroFlux;
            C.AdaptiveMeshRefinement = false;
            C.activeAMRlevelIndicators.Add(new AMRonNarrowband { maxRefinementLevel = AMRlvl });
            C.AMR_startUpSweeps = AMRlvl;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            #endregion

            // Timestepping
            // ============
            #region time

            //C.CheckJumpConditions = true;

            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;

            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            double dt = 1;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = 20;
            C.saveperiod = 1;

            #endregion

            return C;
        }

        /// <summary>
        /// Steady-state variant of <see cref="SmallCircle"/> (fluid-solid Taylor-Couette flow, no slip):
        /// the steady state is computed in a single step (<see cref="AppControl._TimesteppingMode.Steady"/>),
        /// starting from zero velocity, pressure and displacement, instead of 20 time steps which start from the exact solution.
        ///
        /// In steady mode, the incompressibility constraint of the solid is used in displacement form
        /// (<see cref="SolidIncompressibility.Displacement"/>, selected by the default <see cref="SolidIncompressibility.Auto"/>):
        /// with the rate form, div(u) = 0, the steady problem is singular
        /// (displacement and pressure of the solid are not determined, see <see cref="SolidIncompressibility.Velocity"/>).
        /// The level sets are not evolved; in the exact solution the fluid-solid interface does not move.
        /// </summary>
        public static ZLS_Control SmallCircleSteady(IZLSTest tst, int p = 2, int h = 3) {
            ZLS_Control C = SmallCircle(tst, p, h);
            SteadyFromZero(C, tst.SpatialDimension);
            return C;
        }

        /// <summary>
        /// Steady-state variant of <see cref="SmallCircleNavierSlip"/> (fluid-solid Taylor-Couette flow with Navier slip at the
        /// curved fluid-solid interface): a single step in steady mode, starting from zero velocity, pressure and displacement;
        /// see <see cref="SmallCircleSteady"/>.
        /// The discretization of the Navier-slip condition is the default of <see cref="ZLS_Control.NavierSlipFormulation"/>.
        /// </summary>
        public static ZLS_Control SmallCircleNavierSlipSteady(FSTaylorCouetteNavierSlip tst, int p = 2, int h = 3) {
            ZLS_Control C = SmallCircleNavierSlip(tst, p, h);
            SteadyFromZero(C, tst.SpatialDimension);
            return C;
        }

        /// <summary>
        /// Turns a control object for a time-dependent computation which starts from the exact solution into
        /// one for a steady-state computation (<see cref="AppControl._TimesteppingMode.Steady"/>) which starts from zero.
        /// </summary>
        static void SteadyFromZero(ZLS_Control C, int D) {
            // one implicit Euler step with 1/dt = 0, level sets fixed;
            // with the default SolidIncompressibility.Auto, this selects the displacement form of the incompressibility constraint of the solid
            C.TimesteppingMode = AppControl._TimesteppingMode.Steady;
            if(C.EffectiveSolidIncompressibility != SolidIncompressibility.Displacement)
                throw new ApplicationException("expecting the displacement form of the incompressibility constraint of the solid for a steady-state computation");

            // A single nonlinear solve which starts far from the solution: the residual of the zero state is large
            // (1e3 to 1e5, growing under mesh refinement), and the criterion of the Newton solver is relative to it,
            // residual <= criterion * (initial residual + 1).
            // The round-off level of the residual is about 1e-15 times the initial one, so 1e-13 can be reached.
            // 'As accurate as possible' (criterion 0) is not used here: it accepts a reduction by 1e-6 as soon as the
            // iteration stalls, which happened for p = 3 on the 64x64 mesh (temporary stall of the dogleg method at a residual of 1e-2).
            C.NonLinearSolver.ConvergenceCriterion = 1e-13;
            C.LinearSolver = LinearSolverCode.direct_mumps.GetConfig();

            // initial value (i.e. initial guess of the Newton solver): zero
            foreach(var spc in new[] { "A", "B", "C" }) {
                for(int d = 0; d < D; d++) {
                    C.InitialValues_Evaluators[BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d) + "#" + spc] = X => 0.0;
                    C.InitialValues_Evaluators[VariableNames.DisplacementComponent(d) + "#" + spc] = X => 0.0;
                }
                C.InitialValues_Evaluators[BoSSS.Solution.NSECommon.VariableNames.Pressure + "#" + spc] = X => 0.0;
            }
        }

        /// <summary>
        /// Control file for <see cref="FSTaylorCouetteNavierSlip"/>: fluid-solid Taylor-Couette flow with Navier slip
        /// at the curved fluid-solid interface.
        /// Physical parameters, slip length, interface radius, boundary values, exact solution/initial values
        /// and the viscosity mode (<see cref="FSTaylorCouetteNavierSlip.ViscosityMode"/>, which must match the traction balance of the exact solution)
        /// are taken from <paramref name="tst"/>.
        /// </summary>
        public static ZLS_Control SmallCircleNavierSlip(FSTaylorCouetteNavierSlip tst, int p = 2, int h = 3, int AMRlvl = 0, double BeamDensity = 0.1) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            // basic database options
            // ======================
            #region db
            //string DbPath = @"C:\Databases\ZLS_GummiLippe";
            C.savetodb = false;
            //C.DbPath = DbPath;
            C.ProjectName = "Fluid-Solid-Taylor-Couette";
            //C.ProjectDescription = "Fluid-Solid-Taylor-Couette";

            C.ContinueOnIoError = false;

            //C.LogValues = XNSE_Control.LoggingValues.MovingContactLine;
            //C.PostprocessingModules.Add(new MovingContactLineLogging());

            // restart
            //Guid restartID = new Guid("1e7248ea-dd9e-49ee-b7c7-ee33c61c2dda");
            //C.RestartInfo = new Tuple<Guid, BoSSS.Foundation.IO.TimestepNumber>(restartID, "83");

            #endregion

            // Physical Parameters
            // ===================
            #region physics

            C.PhysicalParameters.rho_A = tst.rho_A;
            C.PhysicalParameters.rho_B = C.PhysicalParameters.rho_A;
            C.PhysicalParameters.mu_A = tst.mu_A;
            C.PhysicalParameters.mu_B = C.PhysicalParameters.mu_A;
            C.PhysicalParameters.Sigma = 0.9;

            C.PhysicalParameters.betaS_A = C.PhysicalParameters.mu_A / tst.SlipLength;
            C.PhysicalParameters.betaS_B = C.PhysicalParameters.betaS_A;

            // optional surface tension of the solid surface: traction jump sigma_s * curvature * n at the fluid-solid interface,
            // i.e. the Laplace pressure p_C - p_A = sigma_s / R in the exact solution (velocity and displacement unchanged)
            if(tst.SolidSurfaceTension != 0.0) {
                C.UseSolidSurfaceTension = true;
                C.PhysicalParameters.Sigma_AC = tst.SolidSurfaceTension;
                C.PhysicalParameters.Sigma_BC = tst.SolidSurfaceTension; // no species B in this test
            }

            C.PhysicalParameters.IncludeConvection = true;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = C.PhysicalParameters.mu_A,
                Lame2 = tst.ShearModulus,
                Density = BeamDensity
            };
            #endregion

            // grid generation
            // ===============
            #region grid

            double xLeft = -2;
            double xRight = 2;
            double yTop = 2;
            double yBottom = -2;
            int kelem = Convert.ToInt32(Math.Pow(2, h));

            double[] CutOut1Point1 = new double[2] { 0.5, -0.5 };
            double[] CutOut1Point2 = new double[2] { -0.5, 0.5 };

            var CutOut1 = new BoSSS.Platform.Utils.Geom.BoundingBox(2);
            CutOut1.AddPoint(CutOut1Point1);
            CutOut1.AddPoint(CutOut1Point2);

            //*
            C.GridFunc = delegate () {

                double[] Xnodes = GenericBlas.Linspace(xLeft, xRight, kelem + 1);
                double[] Ynodes = GenericBlas.Linspace(yBottom, yTop, kelem + 1);
                var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, CutOuts: CutOut1);

                grd.EdgeTagNames.Add(1, "wall_lower");
                grd.EdgeTagNames.Add(2, "wall_upper");
                grd.EdgeTagNames.Add(3, "wall_left");
                grd.EdgeTagNames.Add(4, "wall_right");
                grd.EdgeTagNames.Add(5, "wall_inside");

                grd.DefineEdgeTags(delegate (double[] X) {
                    byte et = 5;

                    if(Math.Abs(X[1] - yBottom) <= 1.0e-8)
                        et = 1;
                    if(Math.Abs(X[1] - yTop) <= 1.0e-8)
                        et = 2;
                    if(Math.Abs(X[0] - xLeft) <= 1.0e-8)
                        et = 3;
                    if(Math.Abs(X[0] - xRight) <= 1.0e-8)
                        et = 4;

                    return et;
                });

                return grd;
            };
            //*/


            #endregion

            // Initial Values
            // ==============
            #region init

            Func<double[], double> PhiFunc = (X => -1);
            C.InitialValues_Evaluators.Add("Phi", PhiFunc);

            // fluid-solid interface: circle with radius R, quadratic level set (negative in the fluid, i.e. outside)
            string Rstr = tst.InterfaceRadius.ToString("R", System.Globalization.CultureInfo.InvariantCulture);
            C.AddInitialValue("Phi2", $"X => -(X[1] * X[1] + X[0] * X[0] - {Rstr} * {Rstr});", TimeDependent: false);

            // exact solution: fluid velocity u_theta(r) = A1*r + B1/r, solid displacement w_theta(r) = A2*r + B2/r,
            // see FSTaylorCouetteNavierSlip
            (double A1, double B1, double A2, double B2) = tst.Coefficients;

            double InletVelocityX(double[] X, double A, double B) {
                return -(A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[1] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }
            double InletVelocityY(double[] X, double A, double B) {
                return (A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[0] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }


            #endregion

            // boundary conditions
            // ===================
            #region BC
            C.AddBoundaryValue("wall_lower", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_lower", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_inside", "DisplacementX", X => InletVelocityX(X, A2, B2));
            C.AddBoundaryValue("wall_inside", "DisplacementY", X => InletVelocityY(X, A2, B2));

            // initial values and exact solution
            // =================================



            int D = tst.SpatialDimension;

            foreach(var spc in new[] { "A", "B", "C" }) {
                C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Pressure, spc, tst.GetPress(spc));
                for(int d = 0; d < D; d++) {
                    C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d), spc, tst.GetU(spc, d));
                    C.AddExactSolution(VariableNames.DisplacementComponent(d), spc, tst.GetDis(spc, d));
            }

                for(int d = 0; d < D; d++) {
                    C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(d) + "#" + spc, tst.GetU(spc, d).Convert_Xt2X(0.0));
                    C.InitialValues_Evaluators.Add(VariableNames.DisplacementComponent(d) + "#" + spc, tst.GetDis(spc, d).Convert_Xt2X(0.0));
                    //var Gravity_d = tst.GetF(spc, d).Convert_X2Xt();
                    //C.SetGravity(spc, d, Gravity_d);
                }

                C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Pressure + "#" + spc, tst.GetPress(spc).Convert_Xt2X(0.0));
            }

            #endregion

            // misc. solver options
            // ====================
            #region solver


            //C.AdvancedDiscretizationOptions.CellAgglomerationThreshold = 0.2;
            //C.AdvancedDiscretizationOptions.PenaltySafety = 40;
            //C.AdvancedDiscretizationOptions.UseGhostPenalties = true;

            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 4;
            //C.Solver_MaxIterations = 50;
            C.NonLinearSolver.ConvergenceCriterion = 1e-9;
            //C.Solver_ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            C.SkipSolveAndEvaluateResidual = false;

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            // must match the traction balance of the exact solution (natural condition of the viscous terms of the fluid)
            C.AdvancedDiscretizationOptions.ViscosityMode = tst.ViscosityMode;
            C.StokesExtentionUseBCmap = StokesExtentionBoundaryOption.ZeroFlux;
            C.AdaptiveMeshRefinement = false;
            C.activeAMRlevelIndicators.Add(new AMRonNarrowband { maxRefinementLevel = AMRlvl });
            C.AMR_startUpSweeps = AMRlvl;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            #endregion

            // Timestepping
            // ============
            #region time

            //C.CheckJumpConditions = true;

            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;

            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            double dt = 1;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = 20;
            C.saveperiod = 1;

            #endregion

            return C;
        }

        public static ZLS_Control SmallCircleFreeSlip(IZLSTest tst, int p = 2, int h = 3, int AMRlvl = 0, double BeamDensity = 0.1) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            // basic database options
            // ======================
            #region db
            //string DbPath = @"C:\Databases\ZLS_GummiLippe";
            C.savetodb = false;
            //C.DbPath = DbPath;
            C.ProjectName = "Fluid-Solid-Taylor-Couette";
            //C.ProjectDescription = "Fluid-Solid-Taylor-Couette";

            C.ContinueOnIoError = false;

            //C.LogValues = XNSE_Control.LoggingValues.MovingContactLine;
            //C.PostprocessingModules.Add(new MovingContactLineLogging());

            // restart
            //Guid restartID = new Guid("1e7248ea-dd9e-49ee-b7c7-ee33c61c2dda");
            //C.RestartInfo = new Tuple<Guid, BoSSS.Foundation.IO.TimestepNumber>(restartID, "83");

            #endregion

            // Physical Parameters
            // ===================
            #region physics

            C.PhysicalParameters.rho_A = 1.3;
            C.PhysicalParameters.rho_B = C.PhysicalParameters.rho_A;
            C.PhysicalParameters.mu_A = 0.2;
            C.PhysicalParameters.mu_B = C.PhysicalParameters.mu_A;
            C.PhysicalParameters.Sigma = 0.9;

            C.PhysicalParameters.betaS_A = 0;
            C.PhysicalParameters.betaS_B = 0;

            C.PhysicalParameters.IncludeConvection = true;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = 0.2,
                Lame2 = 10,
                Density = BeamDensity
            };
            #endregion

            // grid generation
            // ===============
            #region grid

            double xLeft = -2;
            double xRight = 2;
            double yTop = 2;
            double yBottom = -2;
            int kelem = Convert.ToInt32(Math.Pow(2, h));

            double[] CutOut1Point1 = new double[2] { 0.5, -0.5 };
            double[] CutOut1Point2 = new double[2] { -0.5, 0.5 };

            var CutOut1 = new BoSSS.Platform.Utils.Geom.BoundingBox(2);
            CutOut1.AddPoint(CutOut1Point1);
            CutOut1.AddPoint(CutOut1Point2);

            //*
            C.GridFunc = delegate () {

                double[] Xnodes = GenericBlas.Linspace(xLeft, xRight, kelem + 1);
                double[] Ynodes = GenericBlas.Linspace(yBottom, yTop, kelem + 1);
                var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, CutOuts: CutOut1);

                grd.EdgeTagNames.Add(1, "wall_lower");
                grd.EdgeTagNames.Add(2, "wall_upper");
                grd.EdgeTagNames.Add(3, "wall_left");
                grd.EdgeTagNames.Add(4, "wall_right");
                grd.EdgeTagNames.Add(5, "wall_inside");

                grd.DefineEdgeTags(delegate (double[] X) {
                    byte et = 5;

                    if(Math.Abs(X[1] - yBottom) <= 1.0e-8)
                        et = 1;
                    if(Math.Abs(X[1] - yTop) <= 1.0e-8)
                        et = 2;
                    if(Math.Abs(X[0] - xLeft) <= 1.0e-8)
                        et = 3;
                    if(Math.Abs(X[0] - xRight) <= 1.0e-8)
                        et = 4;

                    return et;
                });

                return grd;
            };
            //*/


            #endregion

            // Initial Values
            // ==============
            #region init

            Func<double[], double> PhiFunc = (X => -1);
            C.InitialValues_Evaluators.Add("Phi", PhiFunc);

            Func<double[], double> Phi1Func = delegate (double[] X) {
                return -(X[1] * X[1] + X[0] * X[0] - (1 + 0.25 * Math.Sqrt(2)) * (1 + 0.25 * Math.Sqrt(2)));
            };

            //C.InitialValues_Evaluators.Add(VariableNames.SolidLevelSetCG, Phi1Func);
            C.AddInitialValue("Phi2", "X => -(X[1] * X[1] + X[0] * X[0] - (1 + 0.25 * Math.Sqrt(2)) * (1 + 0.25 * Math.Sqrt(2)));", TimeDependent: false);

            //double A1 = 0.989246814183938;
            //double B1 = -1.956987256735753;
            //double A2 = 0.150775722130773;
            //double B2 = -0.037693930532693;

            //double A1 = 0.871863705195938;
            //double B1 = -1.487454820783754;
            //double A2 = 0.123392089093746;
            //double B2 = -0.030848022273437;
            double A1 = 0.500000000000000;
            double B1 = 0.000000000000000;
            double A2 = 0.036642135623731;
            double B2 = -0.009160533905933;

            double InletVelocityX(double[] X, double A, double B) {
                return -(A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[1] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }
            double InletVelocityY(double[] X, double A, double B) {
                return (A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[0] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }

            //C.InitialValues_Evaluators.Add("VelocityX#A", X => InletVelocityX(X, A1, B1));
            //C.InitialValues_Evaluators.Add("VelocityY#A", X => InletVelocityY(X, A1, B1));
            //C.InitialValues_Evaluators.Add("DisplacementX#C", X => InletVelocityX(X, A2, B2));
            //C.InitialValues_Evaluators.Add("DisplacementY#C", X => InletVelocityY(X, A2, B2));
            //C.InitialValues_Evaluators.Add("Pressure#C", X => 0);


            #endregion

            // boundary conditions
            // ===================
            #region BC
            C.AddBoundaryValue("wall_lower", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_lower", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_upper", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_left", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_right", "VelocityY", X => InletVelocityY(X, A1, B1));
            C.AddBoundaryValue("wall_inside", "DisplacementX", X => InletVelocityX(X, A2, B2));
            C.AddBoundaryValue("wall_inside", "DisplacementY", X => InletVelocityY(X, A2, B2));

            // initial values and exact solution
            // =================================




            int D = tst.SpatialDimension;


            #endregion

            // misc. solver options
            // ====================
            #region solver


            //C.AdvancedDiscretizationOptions.CellAgglomerationThreshold = 0.2;
            //C.AdvancedDiscretizationOptions.PenaltySafety = 40;
            //C.AdvancedDiscretizationOptions.UseGhostPenalties = true;

            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 4;
            //C.Solver_MaxIterations = 50;
            C.NonLinearSolver.ConvergenceCriterion = 1e-9;
            //C.Solver_ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            C.SkipSolveAndEvaluateResidual = false;

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.Standard;
            C.AdaptiveMeshRefinement = false;
            C.activeAMRlevelIndicators.Add(new AMRonNarrowband { maxRefinementLevel = AMRlvl });
            C.AMR_startUpSweeps = AMRlvl;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            #endregion

            // Timestepping
            // ============
            #region time

            //C.CheckJumpConditions = true;

            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;

            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            double dt = 1;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = 20;
            C.saveperiod = 1;

            #endregion

            return C;
        }

        public static ZLS_Control CouetteNavierSlip(int p = 2, int h = 1, int AMRlvl = 0, double BeamDensity = 0.1) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            // basic database options
            // ======================
            #region db
            //string DbPath = @"C:\Databases\ZLS_GummiLippe";
            C.savetodb = false;
            //C.DbPath = DbPath;
            C.ProjectName = "Fluid-Solid-Taylor-Couette";
            //C.ProjectDescription = "Fluid-Solid-Taylor-Couette";

            C.ContinueOnIoError = false;

            //C.LogValues = XNSE_Control.LoggingValues.MovingContactLine;
            //C.PostprocessingModules.Add(new MovingContactLineLogging());

            // restart
            //Guid restartID = new Guid("1e7248ea-dd9e-49ee-b7c7-ee33c61c2dda");
            //C.RestartInfo = new Tuple<Guid, BoSSS.Foundation.IO.TimestepNumber>(restartID, "83");

            #endregion

            // Physical Parameters
            // ===================
            #region physics

            C.PhysicalParameters.rho_A = 1.3;
            C.PhysicalParameters.rho_B = C.PhysicalParameters.rho_A;
            C.PhysicalParameters.mu_A = 0.2;
            C.PhysicalParameters.mu_B = C.PhysicalParameters.mu_A;
            C.PhysicalParameters.Sigma = 0.9;

            C.PhysicalParameters.betaS_A = C.PhysicalParameters.mu_A / 5e-1;
            C.PhysicalParameters.betaS_B = C.PhysicalParameters.betaS_A;

            C.PhysicalParameters.IncludeConvection = true;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = 0.2,
                Lame2 = 10.0,
                Density = BeamDensity
            };
            #endregion

            // grid generation
            // ===============
            #region grid

            double xLeft = -2.0;
            double xRight = 2.0;
            double yTop = 2;
            double yBottom = -2;
            int kelem = Convert.ToInt32(Math.Pow(2, h));

            //*
            C.GridFunc = delegate () {

                double[] Xnodes = GenericBlas.Linspace(xLeft, xRight, 4);
                double[] Ynodes = GenericBlas.Linspace(yBottom, yTop, 4);
                var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, periodicX: true);

                grd.EdgeTagNames.Add(1, "wall_lower");
                grd.EdgeTagNames.Add(2, "wall_upper");
                //grd.EdgeTagNames.Add(3, "wall_left");
                //grd.EdgeTagNames.Add(4, "wall_right");

                grd.DefineEdgeTags(delegate (double[] X) {
                    byte et = 0;

                    if(Math.Abs(X[1] - yBottom) <= 1.0e-8)
                        et = 1;
                    if(Math.Abs(X[1] - yTop) <= 1.0e-8)
                        et = 2;

                    return et;
                });

                return grd;
            };
            //*/


            #endregion

            // Initial Values
            // ==============
            #region init

            Func<double[], double> PhiFunc = (X => -1);
            C.InitialValues_Evaluators.Add("Phi", PhiFunc);

            Func<double[], double> Phi1Func = delegate (double[] X) {
                //return -(X[1] * X[1] + X[0] * X[0] - (1 + 0.25 * Math.Sqrt(2)) * (1 + 0.25 * Math.Sqrt(2)));
                //return -(X[1] + 0e-2);
                return -(X[1]);
            };

            C.InitialValues_Evaluators.Add(VariableNames.SolidLevelSetCG, Phi1Func);



            #endregion

            // boundary conditions
            // ===================
            #region BC
            C.AddBoundaryValue("wall_lower", "VelocityX", X => 0.0);
            C.AddBoundaryValue("wall_lower", "VelocityY", X => 0.0);
            C.AddBoundaryValue("wall_upper", "VelocityX", X => 1.0);
            C.AddBoundaryValue("wall_upper", "VelocityY", X => 0.0);

            // initial values and exact solution
            // =================================

            //C.InitialValues_Evaluators.Add("VelocityX#A", X => InletVelocityX(X, A1, B1));
            //C.InitialValues_Evaluators.Add("VelocityY#A", X => InletVelocityY(X, A1, B1));
            //C.InitialValues_Evaluators.Add("DisplacementX#C", X => InletVelocityX(X, A2, B2));
            //C.InitialValues_Evaluators.Add("DisplacementY#C", X => InletVelocityY(X, A2, B2));
            //C.InitialValues_Evaluators.Add("Pressure#C", X => 0);

            #endregion

            // misc. solver options
            // ====================
            #region solver


            //C.AdvancedDiscretizationOptions.CellAgglomerationThreshold = 0.2;
            //C.AdvancedDiscretizationOptions.PenaltySafety = 40;
            //C.AdvancedDiscretizationOptions.UseGhostPenalties = true;

            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 2;
            //C.Solver_MaxIterations = 50;
            //C.NonLinearSolver.ConvergenceCriterion = 1e-8;
            //C.Solver_ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.Standard;
            C.AdaptiveMeshRefinement = false;
            C.activeAMRlevelIndicators.Add(new AMRonNarrowband { maxRefinementLevel = AMRlvl });
            C.AMR_startUpSweeps = AMRlvl;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            #endregion

            // Timestepping
            // ============
            #region time

            //C.CheckJumpConditions = true;

            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;

            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            double dt = 1e1;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = 30;
            C.saveperiod = 1;

            #endregion

            return C;
        }

        /// <summary>
        /// Control file for <see cref="ZwoLevelSetSolver.Tests.PlanarCouetteNavierSlip"/>:
        /// a flat (R=infinity) fluid/solid interface with Navier-slip, closed-form linear exact
        /// solution -- used to isolate the Navier-slip weak form from curvature/polar effects.
        /// Ported (2026-11-09) from the Leidenfrost-NavierSlip clone; the slip length reaches
        /// <see cref="Boundary.NavierCauchyBoundary"/> via betaS_A = mu_A / slipLength
        /// (see <see cref="ZLS"/>: sliplength = mu_A / betaS_A).
        /// The initial value is the exact solution.
        /// </summary>
        public static ZLS_Control PlanarCouetteNavierSlip(ZwoLevelSetSolver.Tests.PlanarCouetteNavierSlip tst, int p = 2, int h = 3, double BeamDensity = 0.1, int NoOfTimesteps = 20, double dt = 1.0) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            #region db
            C.savetodb = false;
            C.ProjectName = "Planar-Couette-NavierSlip";
            C.ContinueOnIoError = false;
            #endregion

            #region physics
            C.PhysicalParameters.rho_A = tst.rho_A;
            C.PhysicalParameters.rho_B = tst.rho_B;
            C.PhysicalParameters.mu_A = tst.mu_A;
            C.PhysicalParameters.mu_B = tst.mu_B;
            C.PhysicalParameters.Sigma = 0.0;

            C.PhysicalParameters.betaS_A = tst.mu_A / tst.slipLength;
            C.PhysicalParameters.betaS_B = C.PhysicalParameters.betaS_A;

            C.PhysicalParameters.IncludeConvection = tst.IncludeConvection;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = tst.mu_A,
                Lame2 = tst.G,
                Density = BeamDensity
            };
            #endregion

            #region grid
            C.GridFunc = () => tst.CreateGrid(h);
            #endregion

            #region init
            C.InitialValues_Evaluators.Add("Phi", X => -1.0);
            if(tst.noSolid)
                C.InitialValues_Evaluators.Add("Phi2", X => -(X[1] + 1000.0));
            else if(tst.noFluid)
                C.InitialValues_Evaluators.Add("Phi2", X => (X[1] + 1000.0));
            else
                C.AddInitialValue("Phi2", "X => -X[1];", TimeDependent: false);

            int D = tst.SpatialDimension;
            foreach(var spc in new[] { "A", "B", "C" }) {
                C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Pressure, spc, tst.GetPress(spc));
                for(int dd = 0; dd < D; dd++) {
                    C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(dd), spc, tst.GetU(spc, dd));
                    C.AddExactSolution(VariableNames.DisplacementComponent(dd), spc, tst.GetDis(spc, dd));

                    C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(dd) + "#" + spc, tst.GetU(spc, dd).Convert_Xt2X(0.0));
                    C.InitialValues_Evaluators.Add(VariableNames.DisplacementComponent(dd) + "#" + spc, tst.GetDis(spc, dd).Convert_Xt2X(0.0));
                }
                C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Pressure + "#" + spc, tst.GetPress(spc).Convert_Xt2X(0.0));
            }
            #endregion

            #region BC
            // must match tst.CreateGrid()'s edge tag names -- "Wall" prefix (not "Velocity_Inlet",
            // see NOTE in PlanarCouetteNavierSlip.cs)
            string wallLowerTag = BoSSS.Solution.NSECommon.IncompressibleBcType.Wall.ToString() + "_lower";
            string wallUpperTag = BoSSS.Solution.NSECommon.IncompressibleBcType.Wall.ToString() + "_upper";

            if(tst.noFluid) {
                C.AddBoundaryValue(wallUpperTag, "DisplacementX", X => tst.uC(tst.H));
                C.AddBoundaryValue(wallUpperTag, "DisplacementY", X => 0.0);
            } else {
                C.AddBoundaryValue(wallUpperTag, "VelocityX", X => tst.UWall);
                C.AddBoundaryValue(wallUpperTag, "VelocityY", X => 0.0);
            }

            if(tst.noSolid) {
                C.AddBoundaryValue(wallLowerTag, "VelocityX", X => tst.uA(-tst.Dp));
                C.AddBoundaryValue(wallLowerTag, "VelocityY", X => 0.0);
            } else {
                C.AddBoundaryValue(wallLowerTag, "DisplacementX", X => 0.0);
                C.AddBoundaryValue(wallLowerTag, "DisplacementY", X => 0.0);
            }
            #endregion

            #region solver
            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 4;
            C.NonLinearSolver.ConvergenceCriterion = 1e-9;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            C.SkipSolveAndEvaluateResidual = false;

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.Standard;
            C.AdaptiveMeshRefinement = false;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            C.StokesExtentionUseBCmap = StokesExtentionBoundaryOption.ZeroFlux;
            #endregion

            #region time
            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.None; // interface is flat and static -- pin it
            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = NoOfTimesteps;
            C.saveperiod = 1;
            #endregion

            return C;
        }

        /// <summary>
        /// Tilted-but-flat counterpart of <see cref="PlanarCouetteNavierSlip"/>
        /// -- see <see cref="ZwoLevelSetSolver.Tests.PlanarCouetteNavierSlipTilted"/> for the
        /// geometry/rationale. Kept as a separate function (not a parameter on
        /// <see cref="PlanarCouetteNavierSlip"/>) since the grid/BC structure genuinely differs
        /// (non-periodic 4-tag box vs. the periodic 2-tag original).
        /// Ported (2026-11-09) from the Leidenfrost-NavierSlip clone.
        /// </summary>
        public static ZLS_Control PlanarCouetteNavierSlipTilted(ZwoLevelSetSolver.Tests.PlanarCouetteNavierSlipTilted tst, int p = 2, int h = 3, double BeamDensity = 0.1, int NoOfTimesteps = 20, double dt = 1.0) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            #region db
            C.savetodb = false;
            C.ProjectName = "Planar-Couette-NavierSlip-Tilted";
            C.ContinueOnIoError = false;
            #endregion

            #region physics
            C.PhysicalParameters.rho_A = tst.rho_A;
            C.PhysicalParameters.rho_B = tst.rho_B;
            C.PhysicalParameters.mu_A = tst.mu_A;
            C.PhysicalParameters.mu_B = tst.mu_B;
            C.PhysicalParameters.Sigma = 0.0;

            C.PhysicalParameters.betaS_A = tst.mu_A / tst.slipLength;
            C.PhysicalParameters.betaS_B = C.PhysicalParameters.betaS_A;

            C.PhysicalParameters.IncludeConvection = tst.IncludeConvection;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = tst.mu_A,
                Lame2 = tst.G,
                Density = BeamDensity
            };
            #endregion

            #region grid
            C.GridFunc = () => tst.CreateGrid(h);
            #endregion

            #region init
            C.InitialValues_Evaluators.Add("Phi", X => -1.0);
            C.InitialValues_Evaluators.Add("Phi2", X => -tst.Eta(X));

            int D = tst.SpatialDimension;
            foreach(var spc in new[] { "A", "B", "C" }) {
                C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Pressure, spc, tst.GetPress(spc));
                for(int dd = 0; dd < D; dd++) {
                    C.AddExactSolution(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(dd), spc, tst.GetU(spc, dd));
                    C.AddExactSolution(VariableNames.DisplacementComponent(dd), spc, tst.GetDis(spc, dd));

                    C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(dd) + "#" + spc, tst.GetU(spc, dd).Convert_Xt2X(0.0));
                    C.InitialValues_Evaluators.Add(VariableNames.DisplacementComponent(dd) + "#" + spc, tst.GetDis(spc, dd).Convert_Xt2X(0.0));
                }
                C.InitialValues_Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Pressure + "#" + spc, tst.GetPress(spc).Convert_Xt2X(0.0));
            }
            #endregion

            #region BC
            // must match tst.CreateGrid()'s edge tag names -- 4 tags: top (pure fluid), bottom
            // (pure solid), side_fluid/side_solid (left+right, separated by species).
            string wallTopTag = BoSSS.Solution.NSECommon.IncompressibleBcType.Wall.ToString() + "_top";
            string wallBottomTag = BoSSS.Solution.NSECommon.IncompressibleBcType.Wall.ToString() + "_bottom";
            string wallSideFluidTag = BoSSS.Solution.NSECommon.IncompressibleBcType.Wall.ToString() + "_side_fluid";
            string wallSideSolidTag = BoSSS.Solution.NSECommon.IncompressibleBcType.Wall.ToString() + "_side_solid";

            C.AddBoundaryValue(wallTopTag, "VelocityX", X => tst.uA(tst.Eta(X)) * tst.tx);
            C.AddBoundaryValue(wallTopTag, "VelocityY", X => tst.uA(tst.Eta(X)) * tst.ty);

            C.AddBoundaryValue(wallBottomTag, "DisplacementX", X => tst.uC(tst.Eta(X)) * tst.tx);
            C.AddBoundaryValue(wallBottomTag, "DisplacementY", X => tst.uC(tst.Eta(X)) * tst.ty);

            C.AddBoundaryValue(wallSideFluidTag, "VelocityX", X => tst.uA(tst.Eta(X)) * tst.tx);
            C.AddBoundaryValue(wallSideFluidTag, "VelocityY", X => tst.uA(tst.Eta(X)) * tst.ty);

            C.AddBoundaryValue(wallSideSolidTag, "DisplacementX", X => tst.uC(tst.Eta(X)) * tst.tx);
            C.AddBoundaryValue(wallSideSolidTag, "DisplacementY", X => tst.uC(tst.Eta(X)) * tst.ty);
            #endregion

            #region solver
            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 4;
            C.NonLinearSolver.ConvergenceCriterion = 1e-9;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            C.SkipSolveAndEvaluateResidual = false;

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.Standard;
            C.AdaptiveMeshRefinement = false;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            C.StokesExtentionUseBCmap = StokesExtentionBoundaryOption.ZeroFlux;
            #endregion

            #region time
            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.None; // interface is flat and static -- pin it
            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = NoOfTimesteps;
            C.saveperiod = 1;
            #endregion

            return C;
        }

        public static ZLS_Control CircleCircle(int p = 2, int h = 3, int AMRlvl = 0, double BeamDensity = 0.1) {
            ZLS_Control C = new ZLS_Control(p);
            C.ImmediatePlotPeriod = 1;
            C.SuperSampling = 3;
            C.AgglomerationThreshold = 0.2;
            C.NoOfMultigridLevels = 1;

            AppControl._TimesteppingMode compMode = AppControl._TimesteppingMode.Transient;

            // basic database options
            // ======================
            #region db
            //string DbPath = @"C:\Databases\ZLS_GummiLippe";
            C.savetodb = false;
            //C.DbPath = DbPath;
            C.ProjectName = "Fluid-Solid-Taylor-Couette";
            //C.ProjectDescription = "Fluid-Solid-Taylor-Couette";

            C.ContinueOnIoError = false;

            //C.LogValues = XNSE_Control.LoggingValues.MovingContactLine;
            //C.PostprocessingModules.Add(new MovingContactLineLogging());

            // restart
            //Guid restartID = new Guid("1e7248ea-dd9e-49ee-b7c7-ee33c61c2dda");
            //C.RestartInfo = new Tuple<Guid, BoSSS.Foundation.IO.TimestepNumber>(restartID, "83");

            #endregion

            // Physical Parameters
            // ===================
            #region physics

            C.PhysicalParameters.rho_A = 1.3;
            C.PhysicalParameters.rho_B = 0.1;
            C.PhysicalParameters.mu_A = 0.2;
            C.PhysicalParameters.mu_B = 0.05;
            C.PhysicalParameters.Sigma = 0.9;

            C.PhysicalParameters.IncludeConvection = true;
            C.PhysicalParameters.Material = false;

            C.Material = new Solid {
                Viscosity = 0.2,
                Lame2 = 10,
                Density = BeamDensity
            };
            #endregion

            // grid generation
            // ===============
            #region grid

            double xLeft = -3;
            double xRight = 3;
            double yTop = 3;
            double yBottom = -3;
            int kelem = Convert.ToInt32(Math.Pow(2, h));

            double[] CutOut1Point1 = new double[2] { 0.5, -0.5 };
            double[] CutOut1Point2 = new double[2] { -0.5, 0.5 };

            var CutOut1 = new BoSSS.Platform.Utils.Geom.BoundingBox(2);
            CutOut1.AddPoint(CutOut1Point1);
            CutOut1.AddPoint(CutOut1Point2);

            //*
            C.GridFunc = delegate () {

                double[] Xnodes = GenericBlas.Linspace(xLeft, xRight, 3 * kelem + 1);
                double[] Ynodes = GenericBlas.Linspace(yBottom, yTop, 3 * kelem + 1);
                var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, CutOuts: CutOut1);

                grd.EdgeTagNames.Add(1, "wall_lower");
                grd.EdgeTagNames.Add(2, "wall_upper");
                grd.EdgeTagNames.Add(3, "wall_left");
                grd.EdgeTagNames.Add(4, "wall_right");
                grd.EdgeTagNames.Add(5, "wall_inside");

                grd.DefineEdgeTags(delegate (double[] X) {
                    byte et = 5;

                    if(Math.Abs(X[1] - yBottom) <= 1.0e-8)
                        et = 1;
                    if(Math.Abs(X[1] - yTop) <= 1.0e-8)
                        et = 2;
                    if(Math.Abs(X[0] - xLeft) <= 1.0e-8)
                        et = 3;
                    if(Math.Abs(X[0] - xRight) <= 1.0e-8)
                        et = 4;

                    return et;
                });

                return grd;
            };
            //*/


            #endregion

            // Initial Values
            // ==============
            #region init

            Func<double[], double> PhiFunc = delegate (double[] X) {
                return (X[1] * X[1] + X[0] * X[0] - 2 * 2);
            };

            C.InitialValues_Evaluators.Add("Phi", PhiFunc);

            Func<double[], double> Phi1Func = delegate (double[] X) {
                return -(X[1] * X[1] + X[0] * X[0] - (1 + 0.25 * Math.Sqrt(2)) * (1 + 0.25 * Math.Sqrt(2)));
            };

            C.InitialValues_Evaluators.Add(VariableNames.SolidLevelSetCG, Phi1Func);

            double A1 = 0.005872850876260;
            double B1 = -0.002936425438130;
            double A2 = 0.320551778780949;
            double B2 = -0.587285087625986;
            double A3 = 0.761015594500438;
            double B3 = -2.349140350503944;

            double InletVelocityX(double[] X, double A, double B) {
                return -(A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[1] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }
            double InletVelocityY(double[] X, double A, double B) {
                return (A * Math.Sqrt(X[0] * X[0] + X[1] * X[1]) + B / Math.Sqrt(X[0] * X[0] + X[1] * X[1])) * X[0] / Math.Sqrt(X[0] * X[0] + X[1] * X[1]);
            }


            C.InitialValues_Evaluators.Add("VelocityX#A", X => InletVelocityX(X, A2, B2));
            C.InitialValues_Evaluators.Add("VelocityY#A", X => InletVelocityY(X, A2, B2));
            C.InitialValues_Evaluators.Add("VelocityX#B", X => InletVelocityX(X, A3, B3));
            C.InitialValues_Evaluators.Add("VelocityY#B", X => InletVelocityY(X, A3, B3));
            C.InitialValues_Evaluators.Add("DisplacementX#C", X => InletVelocityX(X, A1, B1));
            C.InitialValues_Evaluators.Add("DisplacementY#C", X => InletVelocityY(X, A1, B1));
            C.InitialValues_Evaluators.Add("Pressure#C", X => 0);

            #endregion

            // boundary conditions
            // ===================
            #region BC
            C.AddBoundaryValue("wall_lower", "VelocityX", X => InletVelocityX(X, A3, B3));
            C.AddBoundaryValue("wall_lower", "VelocityY", X => InletVelocityY(X, A3, B3));
            C.AddBoundaryValue("wall_upper", "VelocityX", X => InletVelocityX(X, A3, B3));
            C.AddBoundaryValue("wall_upper", "VelocityY", X => InletVelocityY(X, A3, B3));
            C.AddBoundaryValue("wall_left", "VelocityX", X => InletVelocityX(X, A3, B3));
            C.AddBoundaryValue("wall_left", "VelocityY", X => InletVelocityY(X, A3, B3));
            C.AddBoundaryValue("wall_right", "VelocityX", X => InletVelocityX(X, A3, B3));
            C.AddBoundaryValue("wall_right", "VelocityY", X => InletVelocityY(X, A3, B3));
            C.AddBoundaryValue("wall_inside", "DisplacementX", X => InletVelocityX(X, A1, B1));
            C.AddBoundaryValue("wall_inside", "DisplacementY", X => InletVelocityY(X, A1, B1));
            #endregion

            // misc. solver options
            // ====================
            #region solver


            //C.AdvancedDiscretizationOptions.CellAgglomerationThreshold = 0.2;
            //C.AdvancedDiscretizationOptions.PenaltySafety = 40;
            //C.AdvancedDiscretizationOptions.UseGhostPenalties = true;

            C.NonLinearSolver.MaxSolverIterations = 80;
            C.NonLinearSolver.MinSolverIterations = 2;
            //C.Solver_MaxIterations = 50;
            C.NonLinearSolver.ConvergenceCriterion = 1e-8;
            //C.Solver_ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.Standard;
            C.AdaptiveMeshRefinement = false;
            C.activeAMRlevelIndicators.Add(new AMRonNarrowband { maxRefinementLevel = AMRlvl });
            C.AMR_startUpSweeps = AMRlvl;
            C.DynamicLoadBalancing_On = false;
            C.DynamicLoadBalancing_RedistributeAtStartup = false;
            C.GridPartType = GridPartType.METIS;
            #endregion

            // Timestepping
            // ============
            #region time

            //C.CheckJumpConditions = true;

            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;

            C.TimesteppingMode = compMode;
            double dt = 1;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = 20;
            C.saveperiod = 1;

            #endregion

            return C;
        }

    }
}
