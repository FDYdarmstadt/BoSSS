using System;
using System.Collections.Generic;
using System.Linq;
using BoSSS.Application.XNSE_Solver;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.XDG;
using BoSSS.Foundation.XDG.OperatorFactory;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.Control;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using ZwoLevelSetSolver.Boundary;
using ZwoLevelSetSolver.SolidPhase;
using ZwoLevelSetSolver.ContactLine;
using NSEVariableNames = BoSSS.Solution.NSECommon.VariableNames;
using BoSSS.Solution.XNSECommon;
using ilPSP;
using NUnit.Framework;
using BoSSS.Solution;
using BoSSS.Solution.LevelSetTools;
using ilPSP.Tracing;


namespace ZwoLevelSetSolver {

    /// <summary>
    /// ZLS: Two-Level-Set-Solver;
    /// - Main purpose seems to be Euler/Euler fluid-structure interaction
    /// - Original author: Lauritz Beck
    /// </summary>
    public class ZLS : XNSE<ZLS_Control> {

        /// <summary>
        /// DG polynomial degree of the displacement variable.
        /// 
        /// Note: Usually, the term "DG order of the calculation" means the velocity degree.
        /// despite dis, displacement fields or the pressure might have other DG polynomial degrees.
        /// </summary>
        protected int DisplacementDegree() {
            int pDspl;
            if(this.Control.FieldOptions.TryGetValue("Displacement*", out FieldOpts v)) {
                pDspl = v.Degree;
            } else if(this.Control.FieldOptions.TryGetValue(VariableNames.DisplacementX, out FieldOpts v1)) {
                pDspl = v1.Degree;
            } else {
                throw new Exception("MultigridOperator.ChangeOfBasisConfig: Degree of Velocity not found");
            }
            return pDspl;
        }

        /// <summary>
        /// with <see cref="ZLS_Control.FluidLevelSetC1ExtensionDepth"/> &gt; 0, the fluid level set is re-defined inside the solid after each
        /// level-set step (<see cref="SolidRegionLevelSetC1Extension"/>)
        /// </summary>
        protected override LevelSetUpdater InstantiateLevelSetUpdater() {
            var lsUpdater = base.InstantiateLevelSetUpdater();
            if(Control.FluidLevelSetC1ExtensionDepth > 0.0) {
                var evolver = lsUpdater.Updaters[NSEVariableNames.LevelSetCG].GetLsMover() as StokesExtensionEvolver;
                if(evolver == null)
                    throw new NotSupportedException("FluidLevelSetC1ExtensionDepth requires Option_LevelSetEvolution = StokesExtension for the fluid level set.");
                var solidDG = lsUpdater.Updaters[VariableNames.SolidLevelSetCG].phaseInterface.DGLevelSet;
                evolver.LevelSetPostProcessing = new SolidRegionLevelSetC1Extension(solidDG, Control.FluidLevelSetC1ExtensionDepth).Apply;
                // the zero set of the fluid level set must be able to move through cells which contain only solid:
                // continuity projection on the whole near band, not only where liquid or gas are present
                lsUpdater.Updaters[NSEVariableNames.LevelSetCG].ProjectOnFullNearBand = true;
                Console.WriteLine($"Fluid level set: C1 continuation into the solid after each level-set step, saturation depth {Control.FluidLevelSetC1ExtensionDepth} (FluidLevelSetC1ExtensionDepth).");
            }
            return lsUpdater;
        }

        protected override void AddMultigridConfigLevel(List<MultigridOperator.ChangeOfBasisConfig> configsLevel, int iLevel) {
            int D = this.GridData.SpatialDimension;
            int pVel = VelocityDegree();
            int pPrs = PressureDegree();
            int pDispl = DisplacementDegree();

            // configurations for velocity
            for (int d = 0; d < D; d++) {
                var configVel_d = new MultigridOperator.ChangeOfBasisConfig() {
                    DegreeS = new int[] { pVel },
                    mode = MultigridOperator.Mode.IdMass,
                    VarIndex = new int[] { this.XOperator.DomainVar.IndexOf(NSEVariableNames.VelocityVector(D)[d]) }
                };
                configsLevel.Add(configVel_d);
            }
            // configuration for pressure
            var configPres = new MultigridOperator.ChangeOfBasisConfig() {
                DegreeS = new int[] { pPrs },
                mode = MultigridOperator.Mode.IdMass,
                VarIndex = new int[] { this.XOperator.DomainVar.IndexOf(NSEVariableNames.Pressure) }
            };
            configsLevel.Add(configPres);
            // configuration for displacements
            for (int d = 0; d < D; d++) {
                var configDisplacement = new MultigridOperator.ChangeOfBasisConfig() {
                    DegreeS = new int[] { pDispl},
                    mode = MultigridOperator.Mode.IdMass,
                    VarIndex = new int[] { this.XOperator.DomainVar.IndexOf(VariableNames.DisplacementVector(D)[d]) }
                };
                configsLevel.Add(configDisplacement);
            }
        }

        protected override void SetInitial(double t) {
            base.SetInitial(t);
            //
        }

        protected override void DefineSystem(int D, OperatorFactory opFactory, LevelSetUpdater lsUpdater) {
            base.DefineSystem(D, opFactory, lsUpdater);
            if(this.Control.NonLinearSolver.SolverCode != NonLinearSolverCode.Newton) {
                throw new NotSupportedException();
            }
            DefineSolidPhase(D, opFactory, lsUpdater);
        }

        void DefineSolidPhase(int D, OperatorFactory opFactory, LevelSetUpdater lsUpdater) {
            IncompressibleMultiphaseBoundaryCondMap boundaryMap = this.boundaryMap;

            for(int d = 0; d < D; ++d) {
                opFactory.AddEquation(new NavierCauchy("C", Control.Material, d, D, boundaryMap));
                opFactory.AddEquation(new DisplacementEvolution("C", Control.Material, d, D, boundaryMap));
                opFactory.AddEquation(new Dummy("A", VariableNames.DisplacementVector(D)[d], EquationNames.DisplacementEvolutionComponent(d)));
                opFactory.AddEquation(new Dummy("B", VariableNames.DisplacementVector(D)[d], EquationNames.DisplacementEvolutionComponent(d)));
                opFactory.AddParameter(Gravity.CreateFrom("C", d, D, Control, Control.Material.Density, Control.GetGravity("C", d)));
            }
            // form of the incompressibility constraint of the solid: by default (Auto) rate form for time-dependent
            // and displacement form for steady-state computations
            SolidIncompressibility solidIncompressibility = Control.EffectiveSolidIncompressibility;
            if(PrintSolidIncompressibilityOnlyOnce) {
                PrintSolidIncompressibilityOnlyOnce = false;
                bool steady = Control.TimesteppingMode == AppControl._TimesteppingMode.Steady && Control.dtMin > 1e100; // as in ZLS_Control.EffectiveSolidIncompressibility
                if(solidIncompressibility == SolidIncompressibility.Displacement)
                    Console.WriteLine("Incompressibility constraint of the solid in displacement form, div(displacement) = 0"
                        + (Control.SolidIncompressibility == SolidIncompressibility.Auto ? " (selected automatically for the steady-state computation)." : "."));
                if(steady && solidIncompressibility == SolidIncompressibility.Velocity)
                    Console.WriteLine("WARNING: steady-state computation with the rate form of the incompressibility constraint of the solid, div(velocity) = 0: "
                        + "displacement and pressure of the solid are not determined uniquely (singular system). "
                        + $"Use {nameof(ZLS_Control)}.{nameof(ZLS_Control.SolidIncompressibility)} = {nameof(SolidIncompressibility.Auto)} or {nameof(SolidIncompressibility.Displacement)} for steady-state computations.");
                if(!steady && solidIncompressibility == SolidIncompressibility.Displacement)
                    Console.WriteLine("WARNING: the displacement form of the incompressibility constraint of the solid is intended for steady-state computations: "
                        + "in a transient computation the solid velocity is not solenoidal, which is not compatible with an enclosed incompressible fluid "
                        + "(the Newton solver may not converge unless the time step is very large).");
            }
            var continuityEquation = new SolidPhase.Continuity("C", D, Control.Material, solidIncompressibility, boundaryMap);

            opFactory.AddEquation( continuityEquation);

        }

        protected override void FinalOperatorSettings(XDifferentialOperatorMk2 XOP, int D) {
            base.FinalOperatorSettings(XOP, D);
            //XOP.FreeMeanValue[NSEVariableNames.Pressure] = false;
            XOP.IsLinear = false;

            // Pressure reference point (if the pressure has a floating mean value) only in the fluid:
            // the solver replaces the continuity equation of one cell by the condition for the pressure;
            // with the displacement form of the solid constraint, div(w) = 0, the equation of a solid cell is not redundant
            // (w.n at the fluid-solid interface is not prescribed), so the reference point must be in the fluid,
            // whose continuity equations sum up to the flux of the boundary data.
            // Otherwise the Jacobian stays singular and the Newton solver stalls; this happened in MPI runs,
            // where the reference cell depends on the partitioning (see .agent/miao/zls-steady-state/FINDINGS.md, section 10).
            // In the rate form, div(u) = 0, any species is suitable; there, the default is kept.
            if(Control.EffectiveSolidIncompressibility == SolidIncompressibility.Displacement)
                XOP.ReferencePointSpecies = XOP.Species.Where(spc => spc != "C").ToArray();
        }

        protected override void DefineSystemImmersedBoundary(int D, OperatorFactory opFactory, LevelSetUpdater lsUpdater) {
            XNSE_OperatorConfiguration config = new XNSE_OperatorConfiguration(this.Control);

            // surface tension of the solid surface (optional)
            double sigma_AC = Control.UseSolidSurfaceTension ? config.physParams.Sigma_AC : 0.0;
            double sigma_BC = Control.UseSolidSurfaceTension ? config.physParams.Sigma_BC : 0.0;
            bool solidLineForce = Control.UseSolidSurfaceTension && Control.UseSolidSurfaceTensionLineForce;
            var solidCurvatureFilter = Control.SolidCurvatureFilter ?? CurvatureAlgorithms.FilterConfiguration.NoFilter;
            if(Control.UseSolidSurfaceTension && PrintSolidSurfaceTensionOnlyOnce) {
                PrintSolidSurfaceTensionOnlyOnce = false;
                Console.WriteLine($"Solid surface tension on level set 1: sigma_AC = {sigma_AC}, sigma_BC = {sigma_BC}, "
                    + (solidLineForce ? $"tangential line force (sigma_BC - sigma_AC) = {sigma_BC - sigma_AC} at the contact line" : "without tangential line force at the contact line"));
                Console.WriteLine($"Curvature of the solid surface: gradient {solidCurvatureFilter.gradOpt}, Hessian {solidCurvatureFilter.hessOpt}, "
                    + $"filtered gradient {solidCurvatureFilter.useFiltLevSetGrad}, filtered Hessian {solidCurvatureFilter.useFiltLevSetHess}, "
                    + $"patch-recovery sweeps {solidCurvatureFilter.NoOfPatchRecoverySweeps}, source {solidCurvatureFilter.LevelSetSource}");
            }

            // hint if the Navier-slip condition is active (0 < slip length < infinity) with the former default discretization
            double slipLengthA = config.physParams.mu_A / config.physParams.betaS_A, slipLengthB = config.physParams.mu_B / config.physParams.betaS_B;
            bool navierSlip = (slipLengthA > 0.0 && !double.IsInfinity(slipLengthA)) || (slipLengthB > 0.0 && !double.IsInfinity(slipLengthB));
            if(navierSlip && Control.NavierSlipFormulation == NavierSlipFormulation.ResidualPenalty && PrintNavierSlipFormulationOnlyOnce) {
                PrintNavierSlipFormulationOnlyOnce = false;
                Console.WriteLine($"NOTE: the Navier-slip condition at the fluid-solid interface is discretized with {nameof(ZLS_Control.NavierSlipFormulation)} = "
                    + $"{nameof(NavierSlipFormulation.ResidualPenalty)}. This penalty ties the slip to the local velocity gradient, so that a point force at a "
                    + "moving contact line (GNBC) is taken up by the penalty instead of producing slip, and the contact line moves several times too slowly. "
                    + $"Recommended: {nameof(ZLS_Control.NavierSlipFormulation)} = {nameof(NavierSlipFormulation.NitscheRobin)} (the default).");
            }

            // free slip (slip length infinity, i.e. betaS = 0; the default of ZLS_Control is no slip, betaS = infinity): only the normal velocity is coupled (see NavierCauchyBoundary)
            bool freeSlipA = double.IsPositiveInfinity(slipLengthA), freeSlipB = double.IsPositiveInfinity(slipLengthB);
            if((freeSlipA || freeSlipB) && PrintFreeSlipOnlyOnce) {
                PrintFreeSlipOnlyOnce = false;
                string species = freeSlipA && freeSlipB ? "A and B" : (freeSlipA ? "A" : "B");
                Console.WriteLine($"NOTE: free slip at the fluid-solid interface for species {species} (betaS = 0; "
                    + "no slip, the default of ZLS_Control, is betaS = infinity, Navier slip betaS = mu / slip length).");
                // without a tangential interface term, the tangential condition is the natural condition of the viscous terms of the fluid:
                // the physical one, P (grad u + grad u^T) n = 0, only for the fully symmetric form (Standard: P (grad u) n = 0, which differs on curved interfaces)
                if(Control.AdvancedDiscretizationOptions.ViscosityMode != ViscosityMode.FullySymmetric)
                    Console.WriteLine($"WARNING: free slip with ViscosityMode = {Control.AdvancedDiscretizationOptions.ViscosityMode}: the tangential condition is "
                        + "P mu (grad u) n = 0 instead of P mu (grad u + grad u^T) n = 0, which differs on curved interfaces. "
                        + $"Use ViscosityMode = {nameof(ViscosityMode.FullySymmetric)} with free slip.");
            }

            for(int d = 0; d < D; ++d) {
                opFactory.AddEquation(new Boundary.NavierCauchyBoundary("A", "C", d, D, Control.Material, config.physParams.rho_A, config.physParams.mu_A, config.physParams.mu_A / config.physParams.betaS_A, sigma_AC, Control.NavierSlipFormulation));
                opFactory.AddEquation(new Boundary.NavierCauchyBoundary("B", "C", d, D, Control.Material, config.physParams.rho_B, config.physParams.mu_B, config.physParams.mu_B / config.physParams.betaS_B, sigma_BC, Control.NavierSlipFormulation));
                //opFactory.AddEquation(new DisplacementBoundary(LsTrk, "A", "C", d, D, Control.ArtificialViscosity, config.physParams.mu_A, Control.Material));
                //opFactory.AddEquation(new DisplacementBoundary(LsTrk, "B", "C", d, D, Control.ArtificialViscosity, config.physParams.mu_B, Control.Material));
            }


            opFactory.AddEquation(new ContinuityBoundary("A", "C", D));
            opFactory.AddEquation(new ContinuityBoundary("B", "C", D));


            if(Control.UseSurfaceTensionsForContactAngle && PrintContactAngleOnlyOnce) {
                PrintContactAngleOnlyOnce = false;
                PrintContactAngleFromSurfaceTensions(config.dntParams);
            }

            //*
            if(config.dntParams.SST_isotropicMode == SurfaceStressTensor_IsotropicMode.LaplaceBeltrami_ContactLine) {

                PhysicalParameters physParamsGNBC = GetContactLinePhysParams(this.Control);

                // contact-line forces on the solid: at the line (default) or distributed over a band of half-width ContactLineForceWidth
                double clWidth = Control.ContactLineForceWidth;
                bool distributed = clWidth > 0.0;
                if(distributed && PrintContactLineForceWidthOnlyOnce) {
                    PrintContactLineForceWidthOnlyOnce = false;
                    Console.WriteLine($"Contact-line forces on the solid distributed over a band of half-width {clWidth} on the solid surface.");
                }

                // reaction of the GNBC force on the solid (optional, see ZLS_Control.GNBCReactionOnSolid): same sigma and theta_e as the GNBC
                bool gnbcActive = config.dntParams.IBM_BoundaryType != IBM_BoundaryType.NoSlip;
                double gnbcReactionSigma = (gnbcActive && Control.GNBCReactionOnSolid) ? physParamsGNBC.Sigma : 0.0;
                double gnbcThetaE = physParamsGNBC.theta_e;
                if(Control.GNBCReactionOnSolid && PrintGNBCReactionOnlyOnce) {
                    PrintGNBCReactionOnlyOnce = false;
                    if(gnbcActive)
                        Console.WriteLine($"Reaction of the GNBC force on the solid: sigma_AB (cos theta - cos theta_e) t_s, sigma_AB = {physParamsGNBC.Sigma}, "
                            + $"theta_e = {gnbcThetaE * 180.0 / Math.PI:F4} deg, " + (distributed ? $"distributed over the contact-line band (half-width {clWidth})" : "at the contact line"));
                    else
                        Console.WriteLine($"WARNING: GNBCReactionOnSolid is set, but the GNBC is inactive (IBM_BoundaryType = {config.dntParams.IBM_BoundaryType}): no effect.");
                }

                // correction of the band force for the Nitsche-Robin discretization of the Navier slip (optional, see ZLS_Control.ContactLineBandNitscheRobinCorrection);
                // for free slip (slip length +infinity), the tangential part acts on the solid only (s = 1), independent of NavierSlipFormulation
                bool robinCorrection = distributed && Control.ContactLineBandNitscheRobinCorrection && Control.NavierSlipFormulation == NavierSlipFormulation.NitscheRobin;
                bool freeSlipCorrection = distributed && Control.ContactLineBandNitscheRobinCorrection;
                double robinSlipLengthA = (robinCorrection && slipLengthA > 0.0 && !double.IsInfinity(slipLengthA)) ? slipLengthA : ((freeSlipCorrection && freeSlipA) ? slipLengthA : 0.0);
                double robinSlipLengthB = (robinCorrection && slipLengthB > 0.0 && !double.IsInfinity(slipLengthB)) ? slipLengthB : ((freeSlipCorrection && freeSlipB) ? slipLengthB : 0.0);
                // (default true, so only reported where it has an effect, or where it was switched off although it would have one)
                if((robinSlipLengthA > 0.0 || robinSlipLengthB > 0.0) && PrintBandRobinCorrectionOnlyOnce) {
                    PrintBandRobinCorrectionOnlyOnce = false;
                    Console.WriteLine($"Nitsche-Robin correction of the contact-line band force: tangential part acts on the solid "
                        + $"(slip lengths A: {robinSlipLengthA}, B: {robinSlipLengthB}; 0 = no correction, infinity = free slip, acts on the solid only).");
                }
                if(distributed && !Control.ContactLineBandNitscheRobinCorrection
                    && ((Control.NavierSlipFormulation == NavierSlipFormulation.NitscheRobin && navierSlip) || freeSlipA || freeSlipB)
                    && PrintBandRobinCorrectionOnlyOnce) {
                    PrintBandRobinCorrectionOnlyOnce = false;
                    Console.WriteLine($"WARNING: {nameof(ZLS_Control.ContactLineBandNitscheRobinCorrection)} is switched off: with the Nitsche-Robin slip or free slip, "
                        + "about half of the tangential contact-line band force acts on the fluid instead of the solid (for comparison with older runs only).");
                }

                for(int d = 0; d < D; ++d) {
                    if(solidLineForce)
                        opFactory.AddEquation(new EquilibriumContactLine(d, D, config.physParams.betaL, config.physParams.theta_e, sigma_AC, sigma_BC, solidForcesAtLine: !distributed,
                            gnbcReactionSigma: gnbcReactionSigma, gnbcThetaE: gnbcThetaE));
                    else
                        opFactory.AddEquation(new EquilibriumContactLine(d, D, config.physParams.betaL, config.physParams.theta_e, solidForcesAtLine: !distributed,
                            gnbcReactionSigma: gnbcReactionSigma, gnbcThetaE: gnbcThetaE));
                    if(distributed) {
                        double sigmaDiff = solidLineForce ? sigma_BC - sigma_AC : 0.0;
                        opFactory.AddEquation(new DistributedContactLineForce("A", d, D, config.physParams.Sigma, sigmaDiff, clWidth, gnbcReactionSigma, gnbcThetaE,
                            robinSlipLengthA, config.physParams.mu_A, Control.Material.Viscosity));
                        opFactory.AddEquation(new DistributedContactLineForce("B", d, D, config.physParams.Sigma, sigmaDiff, clWidth, gnbcReactionSigma, gnbcThetaE,
                            robinSlipLengthB, config.physParams.mu_B, Control.Material.Viscosity));
                    }
                    //opFactory.AddEquation(new EquilibriumContactLine1(d, D, config.physParams.betaL, config.physParams.theta_e));
                    // surface tension on IBM
                    //if(config.dntParams.SST_isotropicMode == SurfaceStressTensor_IsotropicMode.LaplaceBeltrami_ContactLine && config.physParams.Sigma != 0.0) {
                    //    opFactory.AddEquation(new NSEimmersedBoundary_SurfaceTension("A", "B", d, D, 1));
                    //}

                    //GNBC
                    if(config.dntParams.IBM_BoundaryType != IBM_BoundaryType.NoSlip) {
                        opFactory.AddEquation(new NSEimmersedBoundary_GNBC("A", "B", d, D, physParamsGNBC, 1));
                    }
                }

                if(distributed) {
                    int fluidLsDegree = ((LevelSet)lsUpdater.Tracker.LevelSets[0]).Basis.Degree;
                    var clCoordinate = new ContactLineCoordinate(D, fluidLsDegree);
                    opFactory.AddParameter(clCoordinate);
                    lsUpdater.AddLevelSetParameter(NSEVariableNames.LevelSetCG, clCoordinate);
                }
            }

            //*/
            // curvature of the solid surface, for the solid surface tension
            if(sigma_AC != 0.0 || sigma_BC != 0.0) {
                int solidLsDegree = ((LevelSet)lsUpdater.Tracker.LevelSets[1]).Basis.Degree;
                var solidCurvature = new GradientAndCurvature(VariableNames.SolidLevelSetCG, solidLsDegree, solidLsDegree, QuadOrder(), D,
                    SurfaceStressTensor_IsotropicMode.LaplaceBeltrami_ContactLine, solidCurvatureFilter);
                opFactory.AddParameter(solidCurvature);
                lsUpdater.AddLevelSetParameter(VariableNames.SolidLevelSetCG, solidCurvature);
            }

            //var normalsParameter = new BoSSS.Solution.XNSECommon.Normals(D, ((LevelSet)lsUpdater.Tracker.LevelSets[1]).Basis.Degree, VariableNames.SolidLevelSetCG);
            var normalsParameter = new Normals(VariableNames.SolidLevelSetCG, D, ((LevelSet)lsUpdater.Tracker.LevelSets[1]).Basis.Degree);

            opFactory.AddParameter(normalsParameter);
            lsUpdater.AddLevelSetParameter(VariableNames.SolidLevelSetCG, normalsParameter);
        }

        /// <summary>
        /// Physical parameters for the GNBC at the contact line on the immersed boundary:
        /// if <see cref="ZLS_Control.UseSurfaceTensionsForContactAngle"/> is set, a copy of the control's parameters where
        /// <see cref="PhysicalParameters.theta_e"/> is replaced by the angle from <see cref="ContactAngleFromSurfaceTensions"/>;
        /// otherwise, the control's parameters themselves.
        /// </summary>
        internal static PhysicalParameters GetContactLinePhysParams(ZLS_Control C) {
            if(!C.UseSurfaceTensionsForContactAngle)
                return C.PhysicalParameters;

            var physParams = C.PhysicalParameters;
            var physParamsGNBC = (PhysicalParameters)physParams.Clone();
            physParamsGNBC.theta_e = ContactAngleFromSurfaceTensions.Compute(physParams.Sigma, physParams.Sigma_AC, physParams.Sigma_BC).ThetaS;
            return physParamsGNBC;
        }

        bool PrintContactAngleOnlyOnce = true;

        bool PrintSolidIncompressibilityOnlyOnce = true;

        bool PrintSolidSurfaceTensionOnlyOnce = true;

        bool PrintContactLineForceWidthOnlyOnce = true;

        bool PrintGNBCReactionOnlyOnce = true;

        bool PrintBandRobinCorrectionOnlyOnce = true;

        bool PrintNavierSlipFormulationOnlyOnce = true;

        bool PrintFreeSlipOnlyOnce = true;

        /// <summary>
        /// console output for <see cref="ZLS_Control.UseSurfaceTensionsForContactAngle"/>
        /// </summary>
        void PrintContactAngleFromSurfaceTensions(DoNotTouchParameters dntParams) {
            var physParams = Control.PhysicalParameters;
            var R = ContactAngleFromSurfaceTensions.Compute(physParams.Sigma, physParams.Sigma_AC, physParams.Sigma_BC);

            double toDeg = 180.0 / Math.PI;
            Console.WriteLine($"Contact angle from surface tensions (sigma_AB = {physParams.Sigma}, sigma_AC = {physParams.Sigma_AC}, sigma_BC = {physParams.Sigma_BC}): "
                + $"beta = {R.Beta * toDeg:F4} deg, theta_s = {R.ThetaS * toDeg:F4} deg (through fluid A), normal components n_AC = {R.n_AC:G6}, n_BC = {R.n_BC:G6}, n_AB = {R.n_AB:G6}");
            if(physParams.theta_e != R.ThetaS)
                Console.WriteLine($"WARNING: manual static contact angle theta_e = {physParams.theta_e * toDeg:F4} deg is ignored for the GNBC.");
            if(dntParams.SST_isotropicMode != SurfaceStressTensor_IsotropicMode.LaplaceBeltrami_ContactLine || dntParams.IBM_BoundaryType == IBM_BoundaryType.NoSlip)
                Console.WriteLine($"WARNING: GNBC is inactive (SST_isotropicMode = {dntParams.SST_isotropicMode}, IBM_BoundaryType = {dntParams.IBM_BoundaryType}): the computed contact angle has no effect.");
        }

        internal bool LastSolverSuccess;

        protected override double RunSolverOneStep(int TimestepNo, double phystime, double dt) {
            using(new FuncTrace()) {
                //Update Calls
                dt = GetTimestep();
                Console.WriteLine($"Starting time step {TimestepNo}, t = {phystime:g4}, dt = {dt:g4} ...");

                LastSolverSuccess = Timestepping.Solve(phystime, dt, this.Control.SkipSolveAndEvaluateResidual);
                Console.WriteLine($"done with time step {TimestepNo}, Solver success? {LastSolverSuccess}");
                Assert.IsTrue(LastSolverSuccess, "Solver did not converge");



                return dt;
            }
        }

        protected override ILevelSetParameter GetLevelSetVelocity(int iLevSet) {
            int D = GridData.SpatialDimension;

            if(iLevSet == 0) {
                string[] lsVelocityName = BoSSS.Solution.NSECommon.VariableNames.AsLevelSetVariable(
                    NSEVariableNames.LevelSetCG, NSEVariableNames.VelocityVector(D)).ToArray();
                ILevelSetParameter levelSetVelocity = new SinglePhaseFieldVariableCopy("A", NSEVariableNames.VelocityVector(D), lsVelocityName);
                return levelSetVelocity;
            } else if(iLevSet == 1) {
                string[] lsVelocityName = BoSSS.Solution.NSECommon.VariableNames.AsLevelSetVariable(
                    VariableNames.SolidLevelSetCG, NSEVariableNames.VelocityVector(D)).ToArray();
                ILevelSetParameter levelSetVelocity = new SinglePhaseFieldVariableCopy("C" ,NSEVariableNames.VelocityVector(D), lsVelocityName);
                return levelSetVelocity;
            } else {
                throw new ArgumentOutOfRangeException();
            }
        }

        /// <summary>
        /// automatized analysis of condition number 
        /// </summary>
        public override IDictionary<string, double> OperatorAnalysis(OperatorAnalysisConfig config) {
            int D = this.Grid.SpatialDimension;

            int[] varGroup_all = (2 * D + 1).ForLoop(i => i);

            int[][] groups = new[] {
                varGroup_all
            };
            

            var res = this.Timestepping.OperatorAnalysis(config, groups);

            // filter only those results that we want;
            // this is a DG app, but it uses the LevelSetTracker; therefore, we want to filter analysis results for cut cells and only return uncut cells resutls
            var ret = new Dictionary<string, double>();
            foreach(var kv in res) {
                if(kv.Key.ToLowerInvariant().Contains("innercut") || kv.Key.ToLowerInvariant().Contains("bndycut")) {
                    // ignore
                } else {
                    ret.Add(kv.Key, kv.Value);
                }
            }

            return ret;
        }
    }
}

