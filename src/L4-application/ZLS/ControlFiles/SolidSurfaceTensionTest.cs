using BoSSS.Application.XNSE_Solver;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.IO;
using BoSSS.Solution.Control;
using BoSSS.Solution.LevelSetTools;
using BoSSS.Solution.Timestepping;
using BoSSS.Solution.XdgTimestepping;
using BoSSS.Solution.XNSECommon;
using ilPSP.Utils;
using System;
using System.Globalization;
using ZwoLevelSetSolver.SolidPhase;

namespace ZwoLevelSetSolver.ControlFiles {

    /// <summary>
    /// Verification of the surface tension of the solid surface (<see cref="ZLS_Control.UseSolidSurfaceTension"/>):
    /// a solid disk (2D) of radius R at rest in a single fluid (species A everywhere, no A-B interface).
    /// The solid is incompressible, so the exact solution is u = 0, no deformation and a constant pressure jump
    /// p_C - p_A = sigma_AC / R across the solid surface.
    /// </summary>
    public static class SolidSurfaceTensionTest {

        /// <summary>
        /// grid on [-1,1]^2: no-slip walls left, right and bottom, pressure outlet (reference pressure 0) on top
        /// </summary>
        public static GridCommons CreateGrid(int kelem = 16) {
            double[] nodes = GenericBlas.Linspace(-1, 1, kelem + 1);
            var grd = Grid2D.Cartesian2DGrid(nodes, nodes);

            grd.EdgeTagNames.Add(1, "wall_lower");
            grd.EdgeTagNames.Add(2, "pressure_outlet_upper");
            grd.EdgeTagNames.Add(3, "wall_left");
            grd.EdgeTagNames.Add(4, "wall_right");

            grd.DefineEdgeTags(delegate (double[] X) {
                byte et = 0;
                if(Math.Abs(X[1] + 1) <= 1.0e-8)
                    et = 1;
                if(Math.Abs(X[1] - 1) <= 1.0e-8)
                    et = 2;
                if(Math.Abs(X[0] + 1) <= 1.0e-8)
                    et = 3;
                if(Math.Abs(X[0] - 1) <= 1.0e-8)
                    et = 4;
                return et;
            });

            return grd;
        }

        /// <summary>
        /// Static solid disk with surface tension; expected pressure jump p_C - p_A = <paramref name="sigmaSolid"/> / <paramref name="R"/>.
        /// </summary>
        /// <param name="grid">
        /// grid from <see cref="CreateGrid"/> (needed for BoSSSpad jobs);
        /// if null, the grid is created via <see cref="AppControl.GridFunc"/>, which only works for direct runs
        /// </param>
        public static ZLS_Control StaticDisk(int p = 2, int kelem = 16, double R = 0.5, double sigmaSolid = 0.1, IGridInfo grid = null) {
            ZLS_Control C = new ZLS_Control(p);
            C.AgglomerationThreshold = 0.3;
            C.NoOfMultigridLevels = 1;

            #region db
            C.savetodb = true;
            C.ProjectName = "SolidSurfaceTension";
            C.SessionName = $"StaticDisk-p{p}-k{kelem}-R{R}-sigma{sigmaSolid}";
            C.ContinueOnIoError = false;
            #endregion

            #region physics
            C.PhysicalParameters.rho_A = 1;
            C.PhysicalParameters.rho_B = 1;
            C.PhysicalParameters.mu_A = 1;
            C.PhysicalParameters.mu_B = 1;
            C.PhysicalParameters.Sigma = sigmaSolid; // no A-B interface, not used
            C.PhysicalParameters.IncludeConvection = false;
            C.PhysicalParameters.Material = false;

            // no-slip at the solid surface (slip length mu / betaS = 0)
            C.PhysicalParameters.betaS_A = double.PositiveInfinity;
            C.PhysicalParameters.betaS_B = double.PositiveInfinity;
            C.PhysicalParameters.betaL = 0;
            C.AdvancedDiscretizationOptions.IBM_BoundaryType = IBM_BoundaryType.NoSlip;

            // the quantity under test
            C.UseSolidSurfaceTension = true;
            C.PhysicalParameters.Sigma_AC = sigmaSolid;
            C.PhysicalParameters.Sigma_BC = sigmaSolid;

            C.Material = new Solid() {
                Density = 1,
                Lame2 = 10,
                Viscosity = 1
            };
            #endregion

            #region grid
            if(grid != null) {
                C.SetGrid(grid);
            } else {
                C.GridFunc = () => CreateGrid(kelem);
            }
            #endregion

            #region init
            // species A everywhere (Phi < 0); solid disk C where Phi2 > 0 (signed distance)
            string Rs = R.ToString("R", CultureInfo.InvariantCulture);
            C.AddInitialValue("Phi", new Formula("X => -1.0"));
            C.AddInitialValue("Phi2", new Formula($"X => {Rs} - Math.Sqrt(X[0]*X[0] + X[1]*X[1])"));
            C.Option_LevelSetEvolution = LevelSetEvolution.None; // there is no A-B interface
            #endregion

            #region BC
            C.AddBoundaryValue("wall_lower");
            C.AddBoundaryValue("pressure_outlet_upper");
            C.AddBoundaryValue("wall_left");
            C.AddBoundaryValue("wall_right");
            #endregion

            #region solver
            C.NonLinearSolver.MaxSolverIterations = 20;
            C.NonLinearSolver.MinSolverIterations = 2;
            C.NonLinearSolver.ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;
            C.NonLinearSolver.Globalization = BoSSS.Solution.AdvancedSolvers.Newton.GlobalizationOption.Dogleg;
            C.LinearSolver = LinearSolverCode.direct_mumps.GetConfig();

            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.FullySymmetric;
            C.AdvancedDiscretizationOptions.SST_isotropicMode = SurfaceStressTensor_IsotropicMode.LaplaceBeltrami_ContactLine;

            C.AdaptiveMeshRefinement = false;
            C.DynamicLoadBalancing_On = false;
            #endregion

            #region time
            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            double dt = 1e-2;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = 20;
            C.saveperiod = 1;
            #endregion

            return C;
        }
    }
}
