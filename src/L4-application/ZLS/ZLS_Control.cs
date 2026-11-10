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
        /// Default: penalty of the residual of the Navier-slip condition, formed with the shear stress of the fluid,
        /// with a penalty factor proportional to 1/h (<see cref="Boundary.NavierSlipVelocityPenaltyForm"/>).
        /// </summary>
        ResidualPenalty = 0,

        /// <summary>
        /// Nitsche-type formulation for Robin conditions (Juntunen and Stenberg 2009; Winter, Schott, Massing and Wall 2018),
        /// without adjoint-consistency terms (<see cref="Boundary.NavierSlipNitscheRobinForm"/>):
        /// the penalty factor is scaled with 1/(1 + eta*l) and the residual is formed with the average traction, so that
        /// for slip lengths l which are large compared to the cell size the Navier-slip condition is imposed weakly, as a friction law.
        /// </summary>
        NitscheRobin = 1
    }

    public class ZLS_Control : XNSE_Control {
        [DataMember]
        public Solid Material = new AllOne();

        /// <summary>
        /// Discretization of the Navier-slip condition at the fluid-solid interface; only relevant for a positive and finite slip length
        /// (<see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.betaS_A"/>, <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.betaS_B"/>).
        /// </summary>
        [DataMember]
        public NavierSlipFormulation NavierSlipFormulation = NavierSlipFormulation.ResidualPenalty;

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

        public ZLS_Control() : base() {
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
