using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Solution.Control;
using BoSSS.Solution.LevelSetTools;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using BoSSS.Solution.Timestepping;
using BoSSS.Solution.XdgTimestepping;
using BoSSS.Solution.XNSECommon;
using ilPSP.Utils;
using NUnit.Framework;
using System;
using ZwoLevelSetSolver.ContactLine;
using ZwoLevelSetSolver.SolidPhase;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// Tests of the contact-line forces on the solid distributed over a band (<see cref="ZLS_Control.ContactLineForceWidth"/>).
    /// </summary>
    [TestFixture]
    public static class ContactLineBandTests {

        /// <summary>
        /// 2D half droplet (symmetry at x = 0), a circular cap at exactly the static angle theta_s of the GNBC
        /// (<see cref="ContactAngleFromSurfaceTensions"/>), on a stiff solid layer (sigma/G = 1e-4, far below the cell size), with Navier slip,
        /// solid surface tension with sigma_AC != sigma_BC, the contact-line forces distributed over a band and the reaction of the GNBC on the
        /// solid. This is a static equilibrium of the continuous model: the fluids at rest, the Laplace pressure in the liquid, the GNBC force zero.
        /// The tangential part of the band force, sigma_AB (cos theta_Y - cos theta_s) (independent of the angle with the reaction), acts on the solid.
        /// Surface tensions sigma_AB = 1, sigma_AC = 0.4, sigma_BC = 0.8: theta_s = 76.4 deg, Young 66.4 deg, tangential band force 0.166 sigma_AB.
        /// </summary>
        /// <param name="nitscheRobinCorrection"><see cref="ZLS_Control.ContactLineBandNitscheRobinCorrection"/></param>
        /// <param name="p">DG degree of velocity and displacement</param>
        /// <param name="AMRlvl">refinement level at the contact line (base cell size 0.25)</param>
        /// <param name="NoOfTimesteps">number of time steps with dt = 0.02</param>
        /// <param name="formulation">discretization of the Navier-slip condition</param>
        public static ZLS_Control StaticCapOnStiffSolid(bool nitscheRobinCorrection, int p = 2, int AMRlvl = 3, int NoOfTimesteps = 5,
            NavierSlipFormulation formulation = NavierSlipFormulation.NitscheRobin) {

            const double sigmaAB = 1.0, sigmaAC = 0.4, sigmaBC = 0.8;
            double thetaS = ContactAngleFromSurfaceTensions.Compute(sigmaAB, sigmaAC, sigmaBC).ThetaS;

            ZLS_Control C = new ZLS_Control(p);
            C.savetodb = false;
            C.ProjectName = "ZLS-ContactLineBand";
            C.SessionName = $"StaticCap-{formulation}-correction{nitscheRobinCorrection}";
            C.AgglomerationThreshold = 0.3;
            C.NoOfMultigridLevels = 1;

            // physics
            const double slipLength = 0.05; // about 1.6 cells at AMR level 3, as l/h = 1.4 in the 2D droplet runs
            C.PhysicalParameters.rho_A = 1.0;
            C.PhysicalParameters.rho_B = 0.1;
            C.PhysicalParameters.mu_A = 1.0;
            C.PhysicalParameters.mu_B = 0.1;
            C.PhysicalParameters.Sigma = sigmaAB;
            C.PhysicalParameters.betaS_A = C.PhysicalParameters.mu_A / slipLength;
            C.PhysicalParameters.betaS_B = C.PhysicalParameters.mu_B / slipLength;
            C.PhysicalParameters.betaL = 0.0; // not used by ZLS
            C.PhysicalParameters.IncludeConvection = true;
            C.PhysicalParameters.Material = false;

            C.UseSurfaceTensionsForContactAngle = true;
            C.PhysicalParameters.Sigma_AC = sigmaAC;
            C.PhysicalParameters.Sigma_BC = sigmaBC;
            C.PhysicalParameters.theta_e = thetaS;
            C.UseSolidSurfaceTension = true;
            C.SolidCurvatureFilter = ZLS_Control.PatchRecoveredSolidCurvature;
            C.ContactLineForceWidth = 0.1; // about 3 cells at AMR level 3
            C.GNBCReactionOnSolid = true;
            C.NavierSlipFormulation = formulation;
            C.ContactLineBandNitscheRobinCorrection = nitscheRobinCorrection;

            C.Material = new Solid() {
                Density = 1.0,
                Lame2 = 1.0e4,
                Viscosity = 1.0
            };

            // grid: x in [-1.5, 0], solid layer -0.25 < y < 0, fluids 0 < y < 1
            const double xSize = 1.5, yBottom = -0.25, yTop = 1.0;
            C.GridFunc = delegate () {
                double[] Xnodes = GenericBlas.Linspace(-xSize, 0, 7);
                double[] Ynodes = GenericBlas.Linspace(yBottom, yTop, 6);
                var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes);
                grd.EdgeTagNames.Add(1, "wall_lower");
                grd.EdgeTagNames.Add(2, "pressure_outlet_upper");
                grd.EdgeTagNames.Add(3, "freeslip_left");
                grd.EdgeTagNames.Add(4, "freeslip_right"); // symmetry
                grd.DefineEdgeTags(delegate (double[] X) {
                    byte et = 0;
                    if(Math.Abs(X[1] - yBottom) <= 1.0e-8)
                        et = 1;
                    if(Math.Abs(X[1] - yTop) <= 1.0e-8)
                        et = 2;
                    if(Math.Abs(X[0] + xSize) <= 1.0e-8)
                        et = 3;
                    if(Math.Abs(X[0]) <= 1.0e-8)
                        et = 4;
                    return et;
                });
                return grd;
            };

            // initial values: cap with angle theta_s through the liquid and the area of the semicircle of radius 0.4;
            // inside the solid (y < 0) continued with the same value and gradient at y = 0 (as in the 2D droplet worksheets)
            double area = 0.5 * Math.PI * 0.4 * 0.4;
            double R = Math.Sqrt(area / (thetaS - Math.Sin(thetaS) * Math.Cos(thetaS)));
            double yc = -R * Math.Cos(thetaS);
            double a = R * Math.Sin(thetaS);
            C.InitialValues_Evaluators.Add("Phi", X => X[1] >= 0 ? X[0] * X[0] + (X[1] - yc) * (X[1] - yc) - R * R : X[0] * X[0] - a * a - 2.0 * X[1] * yc);
            C.InitialValues_Evaluators.Add(VariableNames.SolidLevelSetCG, X => -X[1]);
            C.InitialValues_Evaluators.Add("Pressure#A", X => sigmaAB / R);
            C.InitialValues_Evaluators.Add("Pressure#B", X => 0.0);

            // boundary conditions
            C.AddBoundaryValue("wall_lower");
            C.AddBoundaryValue("pressure_outlet_upper");
            C.AddBoundaryValue("freeslip_left");
            C.AddBoundaryValue("freeslip_right");

            C.AdvancedDiscretizationOptions.GNBC_Localization = NavierSlip_Localization.Bulk;
            C.AdvancedDiscretizationOptions.GNBC_SlipLength = NavierSlip_SlipLength.Prescribed_Beta;
            C.AdvancedDiscretizationOptions.IBM_BoundaryType = IBM_BoundaryType.NavierSlip;
            C.AdvancedDiscretizationOptions.FilterConfiguration = CurvatureAlgorithms.FilterConfiguration.NoFilter;
            C.AdvancedDiscretizationOptions.ViscosityMode = ViscosityMode.FullySymmetric;
            C.AdvancedDiscretizationOptions.SST_isotropicMode = SurfaceStressTensor_IsotropicMode.LaplaceBeltrami_ContactLine;

            // solver
            C.NonLinearSolver.MaxSolverIterations = 20;
            C.NonLinearSolver.MinSolverIterations = 2;
            C.NonLinearSolver.ConvergenceCriterion = 1e-8;
            C.LevelSet_ConvergenceCriterion = 1e-12;
            C.NonLinearSolver.Globalization = BoSSS.Solution.AdvancedSolvers.Newton.GlobalizationOption.Dogleg;

            C.AdaptiveMeshRefinement = true;
            C.AMR_startUpSweeps = AMRlvl;
            C.activeAMRlevelIndicators.Add(new AMRnearInnerContactLine { maxRefinementLevel = AMRlvl, levelSets = new[] { 0, 1 }, RefineWidth = 2, CoarsenWidth = 2.5 });
            C.activeAMRlevelIndicators.Add(new AMRonNarrowband { levelSet = 0, maxRefinementLevel = 1, bandwidth = 0 });

            // time stepping
            C.TimeSteppingScheme = TimeSteppingScheme.BDF2;
            C.Timestepper_BDFinit = TimeStepperInit.SingleInit;
            C.Timestepper_LevelSetHandling = LevelSetHandling.LieSplitting;
            C.TimesteppingMode = AppControl._TimesteppingMode.Transient;
            double dt = 0.02;
            C.dtMax = dt;
            C.dtMin = dt;
            C.NoOfTimesteps = NoOfTimesteps;
            C.Endtime = NoOfTimesteps * dt * 1.0001;

            return C;
        }

        /// <summary>
        /// Runs <see cref="StaticCapOnStiffSolid"/> and returns the L2 norms of the velocity of the liquid (A) and the gas (B)
        /// (shadow fields, i.e. the polynomials of the species on the cells where it is present).
        /// </summary>
        static (double A, double B, double total) RunStaticCap(ZLS_Control C) {
            using(var S = new ZLS()) {
                S.Init(C);
                S.RunSolverMode();

                double velA = 0, velB = 0, velTotal = 0;
                for(int d = 0; d < 2; d++) {
                    velA += Math.Pow(S.Velocity[d].GetSpeciesShadowField("A").L2Norm(), 2);
                    velB += Math.Pow(S.Velocity[d].GetSpeciesShadowField("B").L2Norm(), 2);
                    velTotal += Math.Pow(S.Velocity[d].L2Norm(), 2);
                }
                return (Math.Sqrt(velA), Math.Sqrt(velB), Math.Sqrt(velTotal));
            }
        }

        /// <summary>
        /// <see cref="ZLS_Control.ContactLineBandNitscheRobinCorrection"/>: in the static cap of <see cref="StaticCapOnStiffSolid"/>, the
        /// uncorrected Nitsche-Robin discretization puts about half of the tangential band force on the fluids (eta l = 6 for the liquid,
        /// 60 for the gas), which drives a flow along the solid surface at the contact line; with the correction, it acts on the solid,
        /// and only the discretization errors of the static state (curvature, angle at the contact line) remain.
        /// Two runs of about 35 s each in Release (Debug: 17 min in total, therefore a test only in Release).
        /// </summary>
#if RELEASE
        [Test]
#endif
        public static void StaticCap_BandForce_NitscheRobinCorrection() {
            var off = RunStaticCap(StaticCapOnStiffSolid(false));
            var on = RunStaticCap(StaticCapOnStiffSolid(true));

            Console.WriteLine("Static cap at theta_s, band force with GNBC reaction, Nitsche-Robin slip: L2 norm of the velocity after 5 steps");
            Console.WriteLine($"  without correction: liquid {off.A:e4}, gas {off.B:e4}, total {off.total:e4}");
            Console.WriteLine($"  with correction:    liquid {on.A:e4}, gas {on.B:e4}, total {on.total:e4}");
            Console.WriteLine($"  ratio (with / without): liquid {on.A / off.A:g4}, gas {on.B / off.B:g4}, total {on.total / off.total:g4}");

            // Release, 2026-11-16: without 4.97e-3, with 2.71e-5 (total), ratio 0.0055 (liquid 0.042, gas 0.011)
            Assert.Less(on.total, 0.05 * off.total, "Nitsche-Robin correction of the band force does not reduce the spurious flow at the contact line.");
        }
    }
}
