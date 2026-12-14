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
    /// a solid disk (2D) or sphere (3D) of radius R at rest in a single fluid (species A everywhere, no A-B interface).
    /// The solid is incompressible, so the exact solution is u = 0, no deformation and a constant pressure jump
    /// p_C - p_A = sigma_AC / R (2D) resp. 2 * sigma_AC / R (3D) across the solid surface.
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
            ZLS_Control C = StaticSolid(p, sigmaSolid);
            C.SessionName = $"StaticDisk-p{p}-k{kelem}-R{R}-sigma{sigmaSolid}";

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
            #endregion

            #region BC
            C.AddBoundaryValue("wall_lower");
            C.AddBoundaryValue("pressure_outlet_upper");
            C.AddBoundaryValue("wall_left");
            C.AddBoundaryValue("wall_right");
            #endregion

            C.NoOfTimesteps = 20;
            return C;
        }

        /// <summary>
        /// grid on the octant [0,1]^3: symmetry planes (free slip) x = 0, y = 0 and z = 0 (as the quarter domain of the 3D droplet),
        /// no-slip walls x = 1 and z = 1, pressure outlet (reference pressure 0) y = 1
        /// </summary>
        public static GridCommons CreateOctantGrid(int kelem = 10) {
            double[] nodes = GenericBlas.Linspace(0, 1, kelem + 1);
            var grd = Grid3D.Cartesian3DGrid(nodes, nodes, nodes);

            grd.EdgeTagNames.Add(1, "freeslip_lower");
            grd.EdgeTagNames.Add(2, "pressure_outlet_upper");
            grd.EdgeTagNames.Add(3, "freeslip_left");
            grd.EdgeTagNames.Add(4, "wall_right");
            grd.EdgeTagNames.Add(5, "freeslip_front");
            grd.EdgeTagNames.Add(6, "wall_back");

            grd.DefineEdgeTags(delegate (double[] X) {
                byte et = 0;
                if(Math.Abs(X[1]) <= 1.0e-8)
                    et = 1;
                if(Math.Abs(X[1] - 1) <= 1.0e-8)
                    et = 2;
                if(Math.Abs(X[0]) <= 1.0e-8)
                    et = 3;
                if(Math.Abs(X[0] - 1) <= 1.0e-8)
                    et = 4;
                if(Math.Abs(X[2]) <= 1.0e-8)
                    et = 5;
                if(Math.Abs(X[2] - 1) <= 1.0e-8)
                    et = 6;
                return et;
            });

            return grd;
        }

        /// <summary>
        /// 3D version of <see cref="StaticDisk"/>: solid sphere of radius R around the origin, computed on the octant <see cref="CreateOctantGrid"/>;
        /// expected pressure jump p_C - p_A = 2 * <paramref name="sigmaSolid"/> / <paramref name="R"/> (total curvature 2/R);
        /// sigmaSolid / R would mean that the mean curvature (kappa1 + kappa2)/2 is used instead of the total curvature.
        /// </summary>
        /// <param name="grid">grid from <see cref="CreateOctantGrid"/>, see <see cref="StaticDisk"/></param>
        public static ZLS_Control StaticSphere(int p = 2, int kelem = 10, double R = 0.5, double sigmaSolid = 0.1, IGridInfo grid = null) {
            ZLS_Control C = StaticSolid(p, sigmaSolid);
            C.SessionName = $"StaticSphere-p{p}-k{kelem}-R{R}-sigma{sigmaSolid}";

            #region grid
            if(grid != null) {
                C.SetGrid(grid);
            } else {
                C.GridFunc = () => CreateOctantGrid(kelem);
            }
            #endregion

            #region init
            // species A everywhere (Phi < 0); solid sphere C where Phi2 > 0 (signed distance)
            string Rs = R.ToString("R", CultureInfo.InvariantCulture);
            C.AddInitialValue("Phi", new Formula("X => -1.0"));
            C.AddInitialValue("Phi2", new Formula($"X => {Rs} - Math.Sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2])"));
            #endregion

            #region BC
            C.AddBoundaryValue("freeslip_lower");
            C.AddBoundaryValue("pressure_outlet_upper");
            C.AddBoundaryValue("freeslip_left");
            C.AddBoundaryValue("wall_right");
            C.AddBoundaryValue("freeslip_front");
            C.AddBoundaryValue("wall_back");
            #endregion

            C.NoOfTimesteps = 5;
            return C;
        }

        /// <summary>
        /// common settings of <see cref="StaticDisk"/> and <see cref="StaticSphere"/>: solid at rest in a single fluid A (no A-B interface),
        /// surface tension sigmaSolid on the solid surface
        /// </summary>
        static ZLS_Control StaticSolid(int p, double sigmaSolid) {
            ZLS_Control C = new ZLS_Control(p);
            C.AgglomerationThreshold = 0.3;
            C.NoOfMultigridLevels = 1;

            #region db
            C.savetodb = true;
            C.ProjectName = "SolidSurfaceTension";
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

            C.Option_LevelSetEvolution = LevelSetEvolution.None; // there is no A-B interface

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
            C.saveperiod = 1;
            #endregion

            return C;
        }

        /// <summary>
        /// position of the vertical liquid-gas interface in <see cref="FlatContactLine"/> (off the grid lines)
        /// </summary>
        public const double FlatCL_x0 = 0.017;

        /// <summary>
        /// position of the flat solid surface in <see cref="FlatContactLine"/> (off the grid lines)
        /// </summary>
        public const double FlatCL_y0 = 0.011;

        /// <summary>
        /// grid for <see cref="FlatContactLine"/> on [-1,1] x [-0.5,1]: the solid layer at the bottom is fixed (wall_lower),
        /// free slip left and right, pressure outlet on top
        /// </summary>
        public static GridCommons CreateFlatGrid(int kelem = 32) {
            double[] xNodes = GenericBlas.Linspace(-1, 1, kelem + 1);
            double[] yNodes = GenericBlas.Linspace(-0.5, 1.0, (kelem * 3) / 4 + 1);
            var grd = Grid2D.Cartesian2DGrid(xNodes, yNodes);

            grd.EdgeTagNames.Add(1, "wall_lower");
            grd.EdgeTagNames.Add(2, "pressure_outlet_upper");
            grd.EdgeTagNames.Add(3, "freeslip_left");
            grd.EdgeTagNames.Add(4, "freeslip_right");

            grd.DefineEdgeTags(delegate (double[] X) {
                byte et = 0;
                if(Math.Abs(X[1] + 0.5) <= 1.0e-8)
                    et = 1;
                if(Math.Abs(X[1] - 1.0) <= 1.0e-8)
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
        /// Test of the tangential line force (sigma_BC - sigma_AC) * t_s of the solid surface tensions
        /// (<see cref="ZLS_Control.UseSolidSurfaceTensionLineForce"/>): a flat soft solid layer (y &lt; <see cref="FlatCL_y0"/>, fixed at the bottom),
        /// liquid A left and gas B right of a vertical interface (x = <see cref="FlatCL_x0"/>), static contact angle 90 degrees,
        /// so the liquid-gas pull on the solid is purely normal. A and B have the same density and viscosity.
        /// Expected: the solid surface at the contact line is displaced horizontally towards the side with the larger solid surface tension,
        /// i.e. DisplacementX has the sign of (sigma_BC - sigma_AC), changes sign if sigma_AC and sigma_BC are swapped,
        /// is (about) proportional to (sigma_BC - sigma_AC), and vanishes for sigma_AC = sigma_BC (symmetry).
        /// Without the line force (<paramref name="lineForce"/> = false), the horizontal displacement at the contact line should not show this behavior.
        /// </summary>
        public static ZLS_Control FlatContactLine(double sigma_AC = 0.9, double sigma_BC = 0.7, bool lineForce = true, int p = 2, int kelem = 32, IGridInfo grid = null) {
            ZLS_Control C = new ZLS_Control(p);
            C.AgglomerationThreshold = 0.3;
            C.NoOfMultigridLevels = 1;

            #region db
            C.savetodb = true;
            C.ProjectName = "SolidSurfaceTension";
            C.SessionName = $"FlatCL-sAC{sigma_AC}-sBC{sigma_BC}-{(lineForce ? "lineForce" : "noLineForce")}-p{p}-k{kelem}";
            C.ContinueOnIoError = false;
            #endregion

            #region physics
            C.PhysicalParameters.rho_A = 1;
            C.PhysicalParameters.rho_B = 1;
            C.PhysicalParameters.mu_A = 1;
            C.PhysicalParameters.mu_B = 1;
            C.PhysicalParameters.Sigma = 1.0; // liquid-gas
            C.PhysicalParameters.IncludeConvection = false;
            C.PhysicalParameters.Material = false;

            // Navier slip at the solid, GNBC with a static contact angle of 90 degrees
            double SL = 0.05;
            C.PhysicalParameters.betaS_A = C.PhysicalParameters.mu_A / SL;
            C.PhysicalParameters.betaS_B = C.PhysicalParameters.mu_B / SL;
            C.PhysicalParameters.betaL = 0;
            C.PhysicalParameters.theta_e = Math.PI / 2;
            C.UseSurfaceTensionsForContactAngle = false;
            C.AdvancedDiscretizationOptions.GNBC_Localization = NavierSlip_Localization.Bulk;
            C.AdvancedDiscretizationOptions.GNBC_SlipLength = NavierSlip_SlipLength.Prescribed_Beta;
            C.AdvancedDiscretizationOptions.IBM_BoundaryType = IBM_BoundaryType.NavierSlip;

            // the quantity under test
            C.UseSolidSurfaceTension = true;
            C.UseSolidSurfaceTensionLineForce = lineForce;
            C.PhysicalParameters.Sigma_AC = sigma_AC;
            C.PhysicalParameters.Sigma_BC = sigma_BC;

            C.Material = new Solid() {
                Density = 1,
                Lame2 = 20,
                Viscosity = 1
            };
            #endregion

            #region grid
            if(grid != null) {
                C.SetGrid(grid);
            } else {
                C.GridFunc = () => CreateFlatGrid(kelem);
            }
            #endregion

            #region init
            // liquid A for x < x0, gas B for x > x0; solid C for y < y0
            string x0 = FlatCL_x0.ToString("R", CultureInfo.InvariantCulture);
            string y0 = FlatCL_y0.ToString("R", CultureInfo.InvariantCulture);
            C.AddInitialValue("Phi", new Formula($"X => X[0] - {x0}"));
            C.AddInitialValue("Phi2", new Formula($"X => {y0} - X[1]"));
            #endregion

            #region BC
            C.AddBoundaryValue("wall_lower");
            C.AddBoundaryValue("pressure_outlet_upper");
            C.AddBoundaryValue("freeslip_left");
            C.AddBoundaryValue("freeslip_right");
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
            C.NoOfTimesteps = 50; // solid relaxation time Viscosity / Lame2 = 0.05
            C.saveperiod = 5;
            #endregion

            return C;
        }
    }
}
