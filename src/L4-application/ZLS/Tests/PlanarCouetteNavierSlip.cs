using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Solution.Control;
using BoSSS.Solution.NSECommon;
using ilPSP;
using ilPSP.Utils;
using System;
using System.Collections.Generic;

namespace ZwoLevelSetSolver.Tests {

    /// <summary>
    /// Planar (flat-interface) fluid-solid Couette flow with Navier slip at a straight
    /// fluid/solid interface -- the R=infinity limit of <see cref="FSTaylorCouetteNavierSlip"/>,
    /// with a trivial closed-form (linear) exact solution, to isolate the Navier-slip weak form
    /// from all curvature/polar-coordinate complexity.
    ///
    /// Ported (2026-11-09) from the Leidenfrost-NavierSlip clone (commits aab532d4e4, 265e762ad1),
    /// to verify the Navier-slip formulation of this repository
    /// (<see cref="Boundary.NavierCauchyBoundary"/>, i.e. residual penalty of the Navier-slip condition,
    /// <c>NavierSlipVelocityPenaltyForm</c>, plus normal penalty <c>NoSlipVelocityPenaltyFormNormal</c>
    /// and the traction consistency term <c>NeoHookeanBoundaryForm</c>), which is unchanged.
    /// See <c>.agent/miao/navier-slip-planar-oldform/</c>.
    ///
    /// Geometry: fluid (species A) occupies 0 &lt;= y &lt;= H, solid (species C) occupies
    /// -Dp &lt;= y &lt;= 0, interface at y=0, periodic in x.
    /// Fluid top wall (y=H) driven at VelocityX=UWall; solid bottom wall (y=-Dp) fixed
    /// (DisplacementX=DisplacementY=0).
    ///
    /// Steady governing equations reduce to straight lines (no 1/r terms):
    ///   fluid:  u(y) = a*y + b
    ///   solid:  w(y) = c*y + d
    /// with, from Navier-slip (beta*(u(0)-0) = muA*u'(0)), stress continuity
    /// (muA*u'(0) = G*w'(0)) and the two outer BCs (u(H)=UWall, w(-Dp)=0):
    ///   a = UWall/(H+L),  b = a*L,  c = muA*a/G,  d = c*Dp
    /// (L = slip length, G = solid Lame2/shear modulus). The solid velocity is 0, the pressure is 0.
    /// </summary>
    public class PlanarCouetteNavierSlip : IZLSTest {

        public double muA = 0.2;
        public double G = 10.0;
        public double slipLength = 0.5;
        public double H = 2.0;
        public double Dp = 2.0;
        public double UWall = 1.0;

        /// <summary>
        /// Diagnostic mode: when true, the solid is removed entirely (interface pushed far
        /// below the domain), so species A (fluid) fills the whole [-Dp,H] range with plain
        /// Dirichlet velocity BCs top and bottom, matching the same linear profile u(y)=a*y+b
        /// extended over the whole domain. Used to check whether a large residual persists with
        /// zero contribution from any interface/Navier-slip code -- i.e. whether it's coming from
        /// the bulk fluid equations / boundary-condition machinery instead.
        /// </summary>
        public bool noSolid = false;

        /// <summary>
        /// Diagnostic mode: mirror image of <see cref="noSolid"/> -- the fluid is removed
        /// entirely (interface pushed far above the domain), so species C (solid) fills the
        /// whole [-Dp,H] range with plain Dirichlet displacement BCs top and bottom, matching
        /// the same linear profile w(y)=c*y+d extended over the whole domain (top BC uses
        /// w(H) instead of the usual w(0)=d at the removed interface). Used to check whether
        /// the solid's own bulk equations, in isolation (no real interface/cut-cell coupling),
        /// reproduce the exact solution correctly.
        /// </summary>
        public bool noFluid = false;

        // Computed properties (not set once in a constructor): slipLength etc. may be changed
        // after construction (slip-length sweep), so these must reflect the current field values.

        /// <summary> fluid velocity gradient du/dy </summary>
        public double a => UWall / (H + slipLength);

        /// <summary> fluid velocity at the interface, i.e. the exact slip velocity (solid velocity is 0) </summary>
        public double b => a * slipLength;

        /// <summary> solid displacement gradient dw/dy </summary>
        public double c => muA * a / G;

        /// <summary> solid displacement at the interface </summary>
        public double d => c * Dp;

        public double mu_A => muA;

        public double mu_B => muA;

        public double Sigma => 0.0;

        public bool TestImmersedBoundary => false;

        public int SpatialDimension => 2;

        public double dt => 1.0;

        public double rho_A => 1.3;

        public double rho_B => 1.3;

        public bool Material => true;

        public bool steady => false;

        public bool IncludeConvection => true;

        public int LevelsetPolynomialDegree => 2;

        public double[] AcceptableL2Error => new double[] { 1, 1, 1, 1, 1 };

        public double[] AcceptableResidual => new double[] { 1, 1, 1, 1, 1 };

        /// <summary> fluid tangential velocity profile, 0 &lt;= y &lt;= H </summary>
        public double uA(double y) => a * y + b;

        /// <summary> solid tangential displacement profile, -Dp &lt;= y &lt;= 0 </summary>
        public double uC(double y) => c * y + d;

        public Func<double[], double> GetF(string species, int dd) {
            return (double[] X) => 0.0;
        }

        // NOTE (2026-09-21): must use the "Wall" prefix, not "Velocity_Inlet" -- SolidPhase/SIPForm.cs's
        // BoundaryEdgeForm treats IncompressibleBcType.Velocity_Inlet as a no-op (no consistency,
        // symmetry or penalty term at all), so a Dirichlet displacement BC tagged that way is
        // silently never enforced by the solid's elasticity/viscosity operator.
        string wallLowerTag = IncompressibleBcType.Wall.ToString() + "_lower";

        string wallUpperTag = IncompressibleBcType.Wall.ToString() + "_upper";

        /// <summary>
        /// Number of grid nodes per direction for a given resolution; the grid has (NoOfNodes - 1) square cells per direction
        /// on [-2,2] x [-Dp,H] (an odd number, so the interface y=0 cuts the middle row of cells in half).
        /// </summary>
        public static int NoOfNodes(int Resolution) {
            int kelem = Math.Max(2, Resolution);
            return 2 * kelem;
        }

        public GridCommons CreateGrid(int Resolution) {
            double[] Xnodes = GenericBlas.Linspace(-2, 2, NoOfNodes(Resolution));
            double[] Ynodes = GenericBlas.Linspace(-Dp, H, NoOfNodes(Resolution));
            var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, periodicX: true);

            grd.EdgeTagNames.Add(1, wallLowerTag);
            grd.EdgeTagNames.Add(2, wallUpperTag);

            grd.DefineEdgeTags(delegate (double[] X) {
                if(Math.Abs(X[1] - (-Dp)) <= 1.0e-8)
                    return wallLowerTag;
                if(Math.Abs(X[1] - H) <= 1.0e-8)
                    return wallUpperTag;
                throw new ArgumentOutOfRangeException("error in DefineEdgeTags");
            });

            return grd;
        }

        public IDictionary<string, AppControl.BoundaryValueCollection> GetBoundaryConfig() {
            var config = new Dictionary<string, AppControl.BoundaryValueCollection>();

            config.Add(wallUpperTag, new AppControl.BoundaryValueCollection());
            config[wallUpperTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(0) + "#A", (double[] X, double t) => UWall);
            config[wallUpperTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(1) + "#A", (double[] X, double t) => 0.0);

            config.Add(wallLowerTag, new AppControl.BoundaryValueCollection());
            config[wallLowerTag].Evaluators.Add(ZwoLevelSetSolver.VariableNames.DisplacementComponent(0) + "#C", (double[] X, double t) => 0.0);
            config[wallLowerTag].Evaluators.Add(ZwoLevelSetSolver.VariableNames.DisplacementComponent(1) + "#C", (double[] X, double t) => 0.0);

            return config;
        }

        /// <summary>
        /// Fluid/fluid level set (level set 0): constant -1, i.e. species A everywhere; species B never appears.
        /// </summary>
        public Func<double[], double, double> GetPhi() {
            return (X, t) => -1.0;
        }

        /// <summary> Interface at y=0: fluid (A) for y&gt;0 (negative), solid (C) for y&lt;0 (positive).
        /// In noSolid mode, the interface is pushed far below the domain so species A fills
        /// everything. </summary>
        public Func<double[], double, double> GetPhi2() {
            if(noSolid)
                return (X, t) => -(X[1] + 1000.0);
            if(noFluid)
                return (X, t) => (X[1] + 1000.0);
            return (X, t) => -X[1];
        }

        public Func<double[], double, double> GetPhi2U(int dd) {
            switch(dd) {
                case 0: return (X, t) => uA(X[1]);
                case 1: return (X, t) => 0.0;
                default: throw new ArgumentOutOfRangeException();
            }
        }

        public Func<double[], double, double> GetPress(string species) {
            return (X, t) => 0.0;
        }

        public Func<double[], double, double> GetU(string species, int dd) {
            switch(dd) {
                case 0:
                switch(species) {
                    case "A": return (X, t) => uA(X[1]);
                    case "B": return (X, t) => 0.0;
                    case "C": return (X, t) => 0.0;
                    default: throw new ArgumentOutOfRangeException();
                }
                case 1: return (X, t) => 0.0;
                default: throw new ArgumentOutOfRangeException();
            }
        }

        public Func<double[], double, double> GetDis(string species, int dd) {
            switch(dd) {
                case 0:
                switch(species) {
                    case "A": return (X, t) => 0.0;
                    case "B": return (X, t) => 0.0;
                    case "C": return (X, t) => uC(X[1]);
                    default: throw new ArgumentOutOfRangeException();
                }
                case 1: return (X, t) => 0.0;
                default: throw new ArgumentOutOfRangeException();
            }
        }
    }
}
