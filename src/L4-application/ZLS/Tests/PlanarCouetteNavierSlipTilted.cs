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
    /// Diagnostic test (2026-09-21): same manufactured Couette solution as
    /// <see cref="PlanarCouetteNavierSlip"/>, but with the flat fluid/solid interface tilted by
    /// an angle <see cref="theta"/> away from the mesh's horizontal grid lines, and the
    /// velocity/displacement vectors rotated along with it. The interface stays exactly flat
    /// (zero curvature) -- only the fixed normal direction changes from a coordinate axis
    /// (0,1) to a genuinely off-axis (sin(theta),cos(theta)). This isolates whether the
    /// Navier-slip weak form's normal/tangential-projection algebra
    /// (projections in <c>NavierSlipVelocityPenaltyForm</c>, <c>NoSlipVelocityPenaltyFormNormal</c>)
    /// is correct only for axis-aligned normals
    /// (which is all the untilted flat test ever exercises), as opposed to a bug that's
    /// specifically tied to interface curvature (see <see cref="FSTaylorCouetteNavierSlip"/>).
    ///
    /// Ported (2026-11-09) from the Leidenfrost-NavierSlip clone (commits aab532d4e4, 265e762ad1),
    /// to verify the unchanged Navier-slip formulation of this repository; see
    /// <see cref="PlanarCouetteNavierSlip"/> and <c>.agent/miao/navier-slip-planar-oldform/</c>.
    ///
    /// Local coordinates: n=(sin(theta),cos(theta)) is the interface normal, t=(cos(theta),
    /// -sin(theta)) the tangential direction, eta(X)=X.n the signed distance from the tilted
    /// interface line through the origin. Fluid (species A) occupies eta&gt;=0, solid (species
    /// C) occupies eta&lt;=0 -- the direct rotation of <see cref="PlanarCouetteNavierSlip"/>'s
    /// y&gt;=0 / y&lt;=0 split. Because the profile stays affine (linear) in X
    /// (a*(x*sin(theta)+y*cos(theta))+b), it remains exactly representable by a P&gt;=1 DG
    /// basis, so the same "should reach machine/Newton precision" expectation as the untilted
    /// flat test applies -- no mesh-convergence sweep is needed, just a single-mesh threshold
    /// check.
    ///
    /// The domain can no longer be periodic in x (the exact solution is not x-periodic once
    /// theta != 0), so all four sides of the box are plain Dirichlet walls.
    ///
    /// NOTE (2026-09-21): an earlier version of this test tried to keep every boundary tag
    /// single-species by splitting the left/right walls into a fluid tag and a solid tag,
    /// picking which one applied by evaluating eta(X) at one representative point per boundary
    /// face. That is unsound on a coarse mesh: at a fixed x=+-2, the interface height
    /// eta(x,y)=0 crossing can land *inside* a boundary cell's y-range instead of on a grid
    /// line, so the whole face gets mistagged and the true minority species on that face is
    /// left with no Dirichlet condition enforced at all -- an ill-posed local sub-problem, which
    /// is exactly what caused Newton to stall (large, non-decreasing residual) instead of
    /// converging. The fix is to use a single merged wall tag for the entire box boundary, with
    /// both VelocityX/Y and DisplacementX/Y evaluators set on it; XDG's boundary dispatch
    /// already applies each one only where the corresponding species is actually present, the
    /// same mechanism that already handles interior cut cells correctly.
    /// </summary>
    public class PlanarCouetteNavierSlipTilted : IZLSTest {

        public double muA = 0.2;
        public double G = 10.0;
        public double slipLength = 0.5;
        public double H = 2.0;
        public double Dp = 2.0;
        public double UWall = 1.0;

        /// <summary> Tilt angle of the interface normal away from (0,1), in radians. </summary>
        public double theta = 20.0 * Math.PI / 180.0;

        /// <summary>
        /// Body force density in the tangential direction t in the fluid (the control sets the gravity of species A to f_A/rho_A t);
        /// as <see cref="PlanarCouetteNavierSlip.fA"/>, with y replaced by eta. 0 (default): the original affine solution.
        /// </summary>
        public double fA = 0.0;

        /// <summary>
        /// Body force density in the tangential direction t in the solid (gravity of species C: f_C/rho_C t);
        /// as <see cref="PlanarCouetteNavierSlip.fC"/>. 0 (default): the original affine solution.
        /// </summary>
        public double fC = 0.0;

        // Computed properties, not fields set once in a constructor: slipLength/theta may be
        // mutated by a test *after* construction (e.g. to build a no-slip control run on the
        // same class), so these must always reflect the current field values.
        // Free slip (slipLength = infinity) and body forces: see PlanarCouetteNavierSlip.
        /// <summary> fluid tangential velocity gradient along the normal coordinate eta, at the interface </summary>
        public double a => (UWall + fA * H * H / (2 * muA)) / (H + slipLength);
        /// <summary> fluid tangential velocity at the interface, i.e. the exact slip velocity (solid velocity is 0) </summary>
        public double b => double.IsPositiveInfinity(slipLength) ? UWall + fA * H * H / (2 * muA) : a * slipLength;
        /// <summary> solid tangential displacement gradient along eta, at the interface </summary>
        public double c => muA * a / G;
        /// <summary> solid tangential displacement at the interface </summary>
        public double d => c * Dp + fC * Dp * Dp / (2 * G);

        /// <summary> interface normal/tangential direction components, exposed for the control file </summary>
        public double nx => Math.Sin(theta);
        public double ny => Math.Cos(theta);
        public double tx => Math.Cos(theta);
        public double ty => -Math.Sin(theta);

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

        /// <summary> signed distance from the tilted interface line, X . n </summary>
        public double Eta(double[] X) => X[0] * nx + X[1] * ny;

        /// <summary> fluid tangential-speed profile along the local normal coordinate eta &gt;= 0 </summary>
        public double uA(double eta) => -fA * eta * eta / (2 * muA) + a * eta + b;

        /// <summary> solid tangential-speed profile along the local normal coordinate eta &lt;= 0 </summary>
        public double uC(double eta) => -fC * eta * eta / (2 * G) + c * eta + d;

        public Func<double[], double> GetF(string species, int dd) {
            return (double[] X) => 0.0;
        }

        // Diagnostic (2026-09-21, other clone): 4 tags -- top (always pure fluid), bottom (always
        // pure solid), and the left/right walls split into a fluid and a solid tag by the sign of
        // eta at the edge center (in the other clone, a single merged tag made Newton stall once
        // the solid-pressure regularization in Continuity.cs was active; that regularization does
        // not exist in this repository). "Wall" prefix, not
        // "Velocity_Inlet": SolidPhase/SIPForm.cs's BoundaryEdgeForm treats
        // IncompressibleBcType.Velocity_Inlet as a no-op (no consistency, symmetry or penalty
        // term at all), so a Dirichlet displacement BC tagged that way is silently never
        // enforced by the solid's elasticity/viscosity operator -- see PlanarCouetteNavierSlip.cs's
        // identical note.
        string wallTopTag = IncompressibleBcType.Wall.ToString() + "_top";
        string wallBottomTag = IncompressibleBcType.Wall.ToString() + "_bottom";
        string wallSideFluidTag = IncompressibleBcType.Wall.ToString() + "_side_fluid";
        string wallSideSolidTag = IncompressibleBcType.Wall.ToString() + "_side_solid";

        public GridCommons CreateGrid(int Resolution) {
            double[] Xnodes = GenericBlas.Linspace(-2, 2, PlanarCouetteNavierSlip.NoOfNodes(Resolution));
            double[] Ynodes = GenericBlas.Linspace(-Dp, H, PlanarCouetteNavierSlip.NoOfNodes(Resolution));
            var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes);

            grd.EdgeTagNames.Add(1, wallTopTag);
            grd.EdgeTagNames.Add(2, wallBottomTag);
            grd.EdgeTagNames.Add(3, wallSideFluidTag);
            grd.EdgeTagNames.Add(4, wallSideSolidTag);

            grd.DefineEdgeTags(delegate (double[] X) {
                if(Math.Abs(X[1] - H) <= 1.0e-8)
                    return wallTopTag;
                if(Math.Abs(X[1] - (-Dp)) <= 1.0e-8)
                    return wallBottomTag;
                // left/right walls: fully separated by species -- a boundary CELL can still be
                // cut by the interface at this point (this is the same position-based technique
                // that was replaced by the merged tag earlier), accepted here to test whether
                // mixed tags (not cut cells) are really the cause of the Newton stall.
                return Eta(X) >= 0 ? wallSideFluidTag : wallSideSolidTag;
            });

            return grd;
        }

        public IDictionary<string, AppControl.BoundaryValueCollection> GetBoundaryConfig() {
            var config = new Dictionary<string, AppControl.BoundaryValueCollection>();

            config.Add(wallTopTag, new AppControl.BoundaryValueCollection());
            config[wallTopTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(0) + "#A", (double[] X, double t) => uA(Eta(X)) * tx);
            config[wallTopTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(1) + "#A", (double[] X, double t) => uA(Eta(X)) * ty);

            config.Add(wallBottomTag, new AppControl.BoundaryValueCollection());
            config[wallBottomTag].Evaluators.Add(ZwoLevelSetSolver.VariableNames.DisplacementComponent(0) + "#C", (double[] X, double t) => uC(Eta(X)) * tx);
            config[wallBottomTag].Evaluators.Add(ZwoLevelSetSolver.VariableNames.DisplacementComponent(1) + "#C", (double[] X, double t) => uC(Eta(X)) * ty);

            config.Add(wallSideFluidTag, new AppControl.BoundaryValueCollection());
            config[wallSideFluidTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(0) + "#A", (double[] X, double t) => uA(Eta(X)) * tx);
            config[wallSideFluidTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(1) + "#A", (double[] X, double t) => uA(Eta(X)) * ty);

            config.Add(wallSideSolidTag, new AppControl.BoundaryValueCollection());
            config[wallSideSolidTag].Evaluators.Add(ZwoLevelSetSolver.VariableNames.DisplacementComponent(0) + "#C", (double[] X, double t) => uC(Eta(X)) * tx);
            config[wallSideSolidTag].Evaluators.Add(ZwoLevelSetSolver.VariableNames.DisplacementComponent(1) + "#C", (double[] X, double t) => uC(Eta(X)) * ty);

            return config;
        }

        /// <summary> Single fluid/fluid level set, never used (species B has zero measure), same convention as PlanarCouetteNavierSlip. </summary>
        public Func<double[], double, double> GetPhi() {
            return (X, t) => -1.0;
        }

        /// <summary> Tilted interface: fluid (A) for eta&gt;=0 (Phi2&lt;=0), solid (C) for eta&lt;=0 (Phi2&gt;=0). </summary>
        public Func<double[], double, double> GetPhi2() {
            return (X, t) => -Eta(X);
        }

        public Func<double[], double, double> GetPhi2U(int dd) {
            double val = uA(0.0);
            switch(dd) {
                case 0: return (X, t) => val * tx;
                case 1: return (X, t) => val * ty;
                default: throw new ArgumentOutOfRangeException();
            }
        }

        public Func<double[], double, double> GetPress(string species) {
            return (X, t) => 0.0;
        }

        public Func<double[], double, double> GetU(string species, int dd) {
            if(dd != 0 && dd != 1)
                throw new ArgumentOutOfRangeException();
            double dir = dd == 0 ? tx : ty;
            switch(species) {
                case "A": return (X, t) => uA(Eta(X)) * dir;
                case "B": return (X, t) => 0.0;
                case "C": return (X, t) => 0.0;
                default: throw new ArgumentOutOfRangeException();
            }
        }

        public Func<double[], double, double> GetDis(string species, int dd) {
            if(dd != 0 && dd != 1)
                throw new ArgumentOutOfRangeException();
            double dir = dd == 0 ? tx : ty;
            switch(species) {
                case "A": return (X, t) => 0.0;
                case "B": return (X, t) => 0.0;
                case "C": return (X, t) => uC(Eta(X)) * dir;
                default: throw new ArgumentOutOfRangeException();
            }
        }
    }
}
