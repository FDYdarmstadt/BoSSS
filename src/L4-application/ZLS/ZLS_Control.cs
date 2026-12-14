using BoSSS.Application.XNSE_Solver;
using BoSSS.Solution.Control;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using Newtonsoft.Json;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.Serialization;
using System.Text;
using System.Threading.Tasks;
using ZwoLevelSetSolver.SolidPhase;


namespace ZwoLevelSetSolver {

    /// <summary>
    /// Discretization of the Navier-slip condition (0 &lt; slip length &lt; infinity) at the fluid-solid interface,
    /// see <see cref="Boundary.NavierCauchyBoundary"/> and <see cref="ZLS_Control.NavierSlipFormulation"/>.
    /// </summary>
    public enum NavierSlipFormulation {

        /// <summary>
        /// Penalty of the residual of the Navier-slip condition, formed with the shear stress of the fluid,
        /// with a penalty factor proportional to 1/h (<see cref="Boundary.NavierSlipVelocityPenaltyForm"/>).
        /// The default until 2026-11-14: the penalty ties the slip to the local velocity gradient, so that a point force at a moving
        /// contact line (GNBC) is taken up by the penalty instead of producing slip; the contact line then moves several times too slowly
        /// (see .agent/miao/gnbc-reaction/FINDINGS.md, section 4).
        /// </summary>
        ResidualPenalty = 0,

        /// <summary>
        /// Nitsche-type formulation for Robin conditions (Juntunen and Stenberg 2009; Winter, Schott, Massing and Wall 2018),
        /// without adjoint-consistency terms (<see cref="Boundary.NavierSlipNitscheRobinForm"/>):
        /// the penalty factor is scaled with 1/(1 + eta*l) and the residual is formed with the average traction, so that
        /// for slip lengths l which are large compared to the cell size the Navier-slip condition is imposed weakly, as a friction law.
        /// Default since 2026-11-14.
        /// </summary>
        NitscheRobin = 1
    }

    /// <summary>
    /// Form of the incompressibility constraint (continuity equation) in the solid,
    /// see <see cref="SolidPhase.Continuity"/> and <see cref="ZLS_Control.SolidIncompressibility"/>.
    /// </summary>
    public enum SolidIncompressibility {

        /// <summary>
        /// Default: the form which is suitable for the kind of computation, i.e.
        /// the rate form (<see cref="Velocity"/>) for time-dependent computations and
        /// the displacement form (<see cref="Displacement"/>) for steady-state computations
        /// (<see cref="BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady"/>);
        /// see <see cref="ZLS_Control.EffectiveSolidIncompressibility"/>.
        /// </summary>
        Auto = 0,

        /// <summary>
        /// Rate form, div(u) = 0 for the solid velocity u; the form for time-dependent computations.
        /// The displacement w is only constrained through its evolution equation, d/dt w = u, i.e. through its history:
        /// in the steady limit (u = 0) the constraint is void, and the volumetric part of the displacement and the solid pressure are not determined.
        /// Therefore, a steady state cannot be computed with <see cref="BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady"/>
        /// (singular system), and the steady state which is reached by time stepping depends on the initial value
        /// and on the time-integration error of the path to it.
        /// </summary>
        Velocity = 1,

        /// <summary>
        /// Displacement form, div(w) = 0 for the displacement w: the incompressibility constraint of linear elasticity,
        /// consistent with the linear stress G (grad w + grad w^T) of the solid.
        /// The steady problem is well-posed, i.e. a steady state can be computed with
        /// <see cref="BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady"/> (a single nonlinear solve), independent of the initial value.
        ///
        /// Intended for steady-state computations only: in a transient computation the solid velocity, (I - grad w)^-1 dw/dt,
        /// is not solenoidal, which is not compatible with an enclosed incompressible fluid
        /// (the mismatch is proportional to 1/dt; for time steps of the order of the physical time scales the Newton solver does not converge).
        /// Not exact for finite strains: there, incompressibility is det(I - grad w) = 1.
        /// </summary>
        Displacement = 2
    }

    public class ZLS_Control : XNSE_Control {
        [DataMember]
        public Solid Material = new AllOne();

        /// <summary>
        /// Form of the incompressibility constraint in the solid; default: <see cref="SolidIncompressibility.Auto"/>,
        /// i.e. rate form for time-dependent and displacement form for steady-state computations.
        /// </summary>
        [DataMember]
        public SolidIncompressibility SolidIncompressibility = SolidIncompressibility.Auto;

        /// <summary>
        /// The form of the incompressibility constraint in the solid which is actually used:
        /// <see cref="SolidIncompressibility"/>, where <see cref="SolidIncompressibility.Auto"/> is resolved as
        /// <see cref="SolidIncompressibility.Displacement"/> for a steady-state computation and
        /// <see cref="SolidIncompressibility.Velocity"/> otherwise.
        /// </summary>
        /// <remarks>
        /// A computation counts as steady only if <see cref="BoSSS.Solution.Control.AppControl.TimesteppingMode"/> is
        /// <see cref="BoSSS.Solution.Control.AppControl._TimesteppingMode.Steady"/> **and** the time step is infinite
        /// (<see cref="BoSSS.Solution.Control.AppControl.dtMin"/> &gt; 1e100, as set by the steady mode):
        /// the constructor of <see cref="XNSE_Control"/> sets the steady mode by default, and assigning
        /// <see cref="BoSSS.Solution.Control.AppControl.dtMin"/>/<see cref="BoSSS.Solution.Control.AppControl.dtMax"/>
        /// directly does not reset it, so the mode alone does not tell whether time steps are taken.
        /// </remarks>
        [JsonIgnore]
        public SolidIncompressibility EffectiveSolidIncompressibility {
            get {
                if(SolidIncompressibility != SolidIncompressibility.Auto)
                    return SolidIncompressibility;
                bool steady = TimesteppingMode == _TimesteppingMode.Steady && dtMin > 1e100;
                return steady ? SolidIncompressibility.Displacement : SolidIncompressibility.Velocity;
            }
        }

        /// <summary>
        /// Discretization of the Navier-slip condition at the fluid-solid interface; only relevant for a positive and finite slip length
        /// (<see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.betaS_A"/>, <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.betaS_B"/>;
        /// slip length mu/betaS: betaS = infinity (default, see <see cref="ZLS_Control()"/>) no slip, betaS = 0 free slip, which is the limit of <see cref="NavierSlipFormulation.NitscheRobin"/>
        /// for an infinite slip length and does not depend on this setting).
        /// Default <see cref="NavierSlipFormulation.NitscheRobin"/> (since 2026-11-14; before: <see cref="NavierSlipFormulation.ResidualPenalty"/>,
        /// with which a contact line driven by the GNBC moves several times too slowly).
        /// </summary>
        [DataMember]
        public NavierSlipFormulation NavierSlipFormulation = NavierSlipFormulation.NitscheRobin;

        [DataMember]
        public int Degree { get; private set; }

        /// <summary>
        /// If true, the static contact angle for the GNBC on the immersed boundary is computed from
        /// <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma"/> (A-B), <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_AC"/>
        /// and <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_BC"/> (see <see cref="ContactLine.ContactAngleFromSurfaceTensions"/>)
        /// instead of taken from <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.theta_e"/>; default false.
        /// </summary>
        [DataMember]
        public bool UseSurfaceTensionsForContactAngle = false;

        /// <summary>
        /// If true, the fluid-solid surface tensions <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_AC"/> (A-C)
        /// and <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_BC"/> (B-C) act on the solid surface (level set 1)
        /// as a jump sigma * curvature * n of the traction; default false, i.e. they only enter the contact angle
        /// (see <see cref="UseSurfaceTensionsForContactAngle"/>).
        /// </summary>
        [DataMember]
        public bool UseSolidSurfaceTension = false;

        /// <summary>
        /// Only with <see cref="UseSolidSurfaceTension"/>: if true (default), the tangential line force
        /// (Sigma_BC - Sigma_AC) * t_s of the solid surface tensions acts on the solid at the contact line
        /// (see <see cref="ContactLine.SolidSurfaceTensionContactLineForm"/>); false only for comparison.
        /// </summary>
        [DataMember]
        public bool UseSolidSurfaceTensionLineForce = true;

        /// <summary>
        /// If positive, the contact-line forces on the solid (pull of the A-B interface and, with <see cref="UseSolidSurfaceTensionLineForce"/>,
        /// the tangential solid line force) act as a surface traction distributed over a band of this half-width around the contact line
        /// on the solid surface (<see cref="ContactLine.DistributedContactLineForce"/>), instead of as line forces; default 0 (line forces).
        /// The refinement at the contact line should cover the band, i.e. a width of at least 3 cells.
        /// </summary>
        [DataMember]
        public double ContactLineForceWidth = 0.0;

        /// <summary>
        /// Only with the GNBC (Navier slip on the solid surface, i.e. <c>AdvancedDiscretizationOptions.IBM_BoundaryType</c> != NoSlip,
        /// and <c>SST_isotropicMode = LaplaceBeltrami_ContactLine</c>): if true, the reaction of the GNBC force acts on the solid.
        /// The GNBC (<see cref="BoSSS.Solution.XNSECommon.NSEimmersedBoundary_GNBC"/>, taken over from the rigid immersed boundary of XNSE)
        /// applies the uncompensated Young force sigma_AB (cos theta_e - cos theta) t_s to the fluids at the contact line. At a rigid wall,
        /// the wall takes up its reaction; here, the solid already receives the full sum of the tensions at the contact line
        /// (<see cref="ContactLine.EquilibriumContactLine"/>, <see cref="UseSolidSurfaceTensionLineForce"/>), so without the reaction the
        /// uncompensated force acts on the system a second time while the angle differs from theta_e (it vanishes at equilibrium).
        /// With this switch, -sigma_AB (cos theta_e - cos theta) t_s acts on the solid: at the contact line
        /// (<see cref="ContactLine.GNBCReactionContactLineForm"/>), or, with <see cref="ContactLineForceWidth"/> &gt; 0, distributed over the
        /// same band as the other contact-line forces on the solid (angle from the local normals in the band).
        /// Default false (as before 2026-11-14).
        /// </summary>
        [DataMember]
        public bool GNBCReactionOnSolid = false;

        /// <summary>
        /// Only with <see cref="ContactLineForceWidth"/> &gt; 0, <see cref="NavierSlipFormulation"/> = <see cref="NavierSlipFormulation.NitscheRobin"/>
        /// and a positive, finite slip length: if true, the tangential part of the contact-line band force is tested such that it acts on the solid
        /// (<see cref="ContactLine.DistributedContactLineForceForm"/>, remarks).
        /// <see cref="Boundary.NavierSlipNitscheRobinForm"/> forms the residual of the Navier-slip condition with the average traction of fluid and solid,
        /// which is consistent only without a tangential surface force on the solid surface. The band force is such a force (its tangential part is
        /// sigma_AB (cos theta_Y - cos theta_e) with <see cref="GNBCReactionOnSolid"/>, otherwise (sigma_BC - sigma_AC) - sigma_AB cos theta); without the
        /// correction, in the friction limit (slip length much larger than the cell size over (p+1)^2) half of it acts on the fluid in the band,
        /// independent of the mesh size. <see cref="NavierSlipFormulation.ResidualPenalty"/> uses the traction of the fluid and needs no correction.
        /// Free slip (infinite slip length, betaS = 0), independent of <see cref="NavierSlipFormulation"/>: the tangential part of the band force acts
        /// on the solid only (the limit of the Nitsche-Robin correction); without it, half of it acts on the fluid.
        /// Default true (since 2026-11-16; before, the band force was always tested with the average of the fluid and solid test functions);
        /// false only for comparison with older runs.
        /// </summary>
        [DataMember]
        public bool ContactLineBandNitscheRobinCorrection = true;

        /// <summary>
        /// Only with <c>Option_LevelSetEvolution = StokesExtension</c>: if positive, the fluid level set (level set 0) is re-defined inside the solid
        /// after each level-set step as a smooth continuation from the solid surface (<see cref="ContactLine.SolidRegionLevelSetC1Extension"/>):
        /// phi(x) = phi(x_s) + L tanh(d / L) dphi/dn(x_s), with the foot point x_s on the solid surface, the depth d and the normal n of the solid
        /// level set, and L = this value. Value and normal derivative are continuous across the solid surface; for d &gt;&gt; L the change saturates.
        /// Near the contact line, the normal derivative of the contact-line cells is used, the zero contour continues the interface straight
        /// over the depth of one cell (so the contact-line cell sees a straight interface and the GNBC the right angle) and then turns towards
        /// the solid normal (bending length min(L, h tan(alpha)), C1, no kink);
        /// this continuation of the liquid-gas interface is the only zero set in the solid (no islands or strips).
        /// Fluid cells are not changed; in cells cut by the solid surface (including the contact-line cells) only the solid part is re-defined,
        /// the fluid part and the liquid-gas interface in it are kept. Sets
        /// <see cref="BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater.LevelSetUpdater.SingleLevelSetUpdater.ProjectOnFullNearBand"/>
        /// for the fluid level set.
        /// Without it, the level set inside the solid is only advected and accumulates folds, islands and zero contours along the bottom of the
        /// solid layer, which led to degenerate double-cut cells and aborts ("unable to compute change-of-basis", 2026-11-14; a velocity
        /// extension constant along the solid normals was tried as well and did not help).
        /// A reasonable value is a few times the cell size at the contact line (0.05 = 3 to 4 cells of the finest level in the 2D droplet tests).
        /// Default 0 (off).
        /// </summary>
        [DataMember]
        public double FluidLevelSetC1ExtensionDepth = 0.0;

        /// <summary>
        /// Only with <see cref="UseSolidSurfaceTension"/>: filter for the curvature of the solid surface (level set 1) in the traction jump
        /// sigma * curvature * n. The default, <see cref="BoSSS.Solution.LevelSetTools.CurvatureAlgorithms.FilterConfiguration.NoFilter"/>,
        /// computes the curvature cellwise from the level set, so a kink of the solid surface at a cell face does not contribute:
        /// the restoring force of a ridge apex that sits on a cell face is lost, while the concave flanks still pull the surface up,
        /// so the ridge grows at cell faces. <see cref="PatchRecoveredSolidCurvature"/> computes the curvature from the L2-patch-recovered,
        /// nearly continuous gradient on the cut cells of level set 1, so that the turning at a cell face is spread over the adjacent cut cells.
        /// </summary>
        [DataMember]
        public BoSSS.Solution.LevelSetTools.CurvatureAlgorithms.FilterConfiguration SolidCurvatureFilter = BoSSS.Solution.LevelSetTools.CurvatureAlgorithms.FilterConfiguration.NoFilter;

        /// <summary>
        /// Filter for <see cref="SolidCurvatureFilter"/>: curvature from the L2-patch-recovered gradient, i.e.
        /// <see cref="BoSSS.Solution.LevelSetTools.CurvatureAlgorithms.FilterConfiguration.Default"/> without filtering the Hessian.
        /// Do not use useFiltLevSetHess = true: CurvatureAlgorithms.CurvatureDriver calls ComputeHessian with the same variable
        /// for both out arguments, so the filtered Hessian, and with it the curvature, is zero.
        /// </summary>
        public static BoSSS.Solution.LevelSetTools.CurvatureAlgorithms.FilterConfiguration PatchRecoveredSolidCurvature {
            get {
                var f = BoSSS.Solution.LevelSetTools.CurvatureAlgorithms.FilterConfiguration.Default;
                f.useFiltLevSetHess = false;
                return f;
            }
        }

        /// <summary>
        /// Defaults of the ZLS solver; among them no slip at the fluid-solid interface:
        /// <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.betaS_A"/> = <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.betaS_B"/> = +infinity
        /// (slip length mu/betaS = 0), since 2026-11-18. The default of <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters"/> itself, betaS = 0,
        /// means free slip in ZLS (see <see cref="Boundary.NavierCauchyBoundary"/>); before, a control which did not set betaS ran the free-slip branch
        /// (from 2025-08 on; before that, the coupling was always no slip, independent of betaS).
        /// A control re-loaded from a database or a job (deserialization) keeps the betaS it was saved with.
        /// </summary>
        public ZLS_Control() : base() {
            // no slip at the fluid-solid interface (slip length mu/betaS = 0); betaS = 0 means free slip
            PhysicalParameters.betaS_A = double.PositiveInfinity;
            PhysicalParameters.betaS_B = double.PositiveInfinity;

            NonLinearSolver.SolverCode = NonLinearSolverCode.Newton;
            UseImmersedBoundary = true;
            Option_LevelSetEvolution = BoSSS.Solution.LevelSetTools.LevelSetEvolution.StokesExtension;
            Option_LevelSetEvolution2 = BoSSS.Solution.LevelSetTools.LevelSetEvolution.StokesExtension;
            AdvancedDiscretizationOptions.ViscosityMode = BoSSS.Solution.XNSECommon.ViscosityMode.FullySymmetric;
            AdvancedDiscretizationOptions.PenaltySafety = 1;
            base.StokesExtentionUseBCmap = StokesExtentionBoundaryOption.useBcMap;
            base.CutCellQuadratureType = BoSSS.Foundation.XDG.CutCellQuadratureMethod.Saye;
        }

        public override Type GetSolverType() {
            return typeof(ZLS);
        }

        public ZLS_Control(int p) : this() {
            
            Degree = p;
            SetDGdegree(p);

            FieldOptions.Add(VariableNames.DisplacementX, new FieldOpts() {
                //Degree = p + DisplacementDegOffset,
                Degree = p,
                SaveToDB = FieldOpts.SaveToDBOpt.TRUE
            });

            FieldOptions.Add(VariableNames.DisplacementY, new FieldOpts() {
                //Degree = p + DisplacementDegOffset,
                Degree = p,
                SaveToDB = FieldOpts.SaveToDBOpt.TRUE
            });

            FieldOptions.Add(VariableNames.DisplacementZ, new FieldOpts() {
                //Degree = p + DisplacementDegOffset,
                Degree = p,
                SaveToDB = FieldOpts.SaveToDBOpt.TRUE
            });

        }

    }


}
