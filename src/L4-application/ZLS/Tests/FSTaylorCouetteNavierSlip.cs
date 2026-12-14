using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Platform.Utils.Geom;
using BoSSS.Solution.Control;
using BoSSS.Solution.NSECommon;
using BoSSS.Solution.XNSECommon;
using ilPSP;
using ilPSP.Utils;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;

namespace ZwoLevelSetSolver.Tests {


    /// <summary>
    /// Fluid-solid Taylor-Couette flow with Navier slip at the curved fluid-solid interface
    /// (control file: <see cref="FSTC.SmallCircleNavierSlip"/>):
    /// - fluid (species A) outside of the circle r = R (<see cref="InterfaceRadius"/>),
    ///   solid (species C) inside;
    /// - steady exact solution in polar coordinates (r, theta), see <see cref="ExactSol"/>:
    ///   fluid velocity u = u(r) e_theta, u(r) = A1 r + B1/r;
    ///   solid at rest, displacement w = w(r) e_theta, w(r) = A2 r + B2/r;
    ///   pressure p_A(r) with p_A' = rho_A u^2/r, p_A(R) = 0, p_C = sigma_s / R (constant; zero without solid surface tension).
    /// - conditions which determine the coefficients:
    ///   u(Ra) = Ua (<see cref="OuterRadius"/>, <see cref="OuterVelocity"/>),
    ///   w(Ri) = 0 (<see cref="InnerRadius"/>),
    ///   Navier slip at r = R, with the symmetric strain rate: u(R) = l (u' - u/r)(R)  (l: <see cref="SlipLength"/>, the solid is at rest),
    ///   balance of the tangential traction at r = R, see <see cref="TractionVariant"/>;
    ///   balance of the normal traction at r = R: the normal viscous and elastic stresses vanish for this flow,
    ///   so p_C - p_A = sigma_s / R, the Laplace pressure of the surface tension sigma_s of the solid surface (<see cref="SolidSurfaceTension"/>),
    ///   which does not change velocity and displacement.
    /// - the computational domain is the box [-2,2]^2 without the square [-0.5,0.5]^2;
    ///   Dirichlet values on both boundaries are taken from the exact solution.
    /// </summary>
    /// <remarks>
    /// See <c>.agent/miao/navier-slip-taylor-couette/FINDINGS.md</c> for the derivation.
    /// </remarks>
    public class FSTaylorCouetteNavierSlip : IZLSTest {

        /// <summary>
        /// Which fluid traction enters the balance of the tangential traction at the fluid-solid interface;
        /// this must match the natural (traction) condition of the viscous terms of the fluid, i.e., the <see cref="BoSSS.Solution.XNSECommon.ViscosityMode"/>.
        /// </summary>
        public enum TractionVariant {

            /// <summary>
            /// Physical balance, mu_A (u' - u/r) = G (w' - w/r), i.e. with the fluid traction mu_A (grad u + grad u^T) n;
            /// this is the natural condition of <see cref="ViscosityMode.FullySymmetric"/> (default of <see cref="ZLS_Control"/>).
            /// </summary>
            Symmetric = 0,

            /// <summary>
            /// mu_A u' = G (w' - w/r), i.e. with the fluid traction mu_A (grad u) n;
            /// this is the natural condition of <see cref="ViscosityMode.Standard"/>, where the viscous term of the fluid is div(mu grad u).
            /// These are the coefficients which were hard-coded in this test until 2026-11.
            /// </summary>
            GradUOnly = 1
        }

        /// <summary>
        /// ctor
        /// </summary>
        /// <param name="variant">see <see cref="TractionVariant"/></param>
        /// <param name="slipLength">
        /// Navier slip length l, positive; +infinity: free slip (the control sets betaS = mu/l = 0);
        /// then, for <see cref="TractionVariant.Symmetric"/>, the fluid rotates rigidly (B1 = 0, u(R) = 0.677) and the solid is unloaded (w = 0).
        /// With <see cref="TractionVariant.GradUOnly"/>, l = infinity gives the coefficients of the former free-slip test (FSTaylorCouetteFreeSlip, removed 2026-11),
        /// in which the solid carries the tangential traction mu_A u'(R) = 0.1: that is not a free-slip solution for any viscosity mode
        /// (with <see cref="ViscosityMode.Standard"/>, free slip would mean u'(R) = 0).
        /// </param>
        /// <param name="interfaceRadius">radius R of the fluid-solid interface; if NaN, 1 + sqrt(2)/4</param>
        /// <param name="solidSurfaceTension">surface tension sigma_s of the fluid-solid interface (solid surface tension), see <see cref="SolidSurfaceTension"/></param>
        public FSTaylorCouetteNavierSlip(TractionVariant variant = TractionVariant.Symmetric, double slipLength = 0.5, double interfaceRadius = double.NaN, double solidSurfaceTension = 0.0) {
            if(double.IsNaN(interfaceRadius))
                interfaceRadius = 1 + 0.25 * Math.Sqrt(2);
            this.Variant = variant;
            exS = new ExactSol(variant, interfaceRadius, slipLength, solidSurfaceTension);
        }

        /// <summary>
        /// Surface tension sigma_s of the fluid-solid interface (solid surface tension, <see cref="ZLS_Control.UseSolidSurfaceTension"/>,
        /// <see cref="BoSSS.Solution.XNSECommon.PhysicalParameters.Sigma_AC"/>); it causes the Laplace pressure jump p_C - p_A = sigma_s / R.
        /// Zero (default): no solid surface tension.
        /// </summary>
        public double SolidSurfaceTension => exS.sigmaS;

        /// <summary>
        /// see <see cref="TractionVariant"/>
        /// </summary>
        public TractionVariant Variant {
            get;
            private set;
        }

        /// <summary>
        /// The viscosity mode for which <see cref="Variant"/> is the exact solution.
        /// </summary>
        public ViscosityMode ViscosityMode {
            get {
                switch(Variant) {
                    case TractionVariant.Symmetric: return ViscosityMode.FullySymmetric;
                    case TractionVariant.GradUOnly: return ViscosityMode.Standard;
                    default: throw new NotImplementedException();
                }
            }
        }

        /// <summary> Navier slip length l </summary>
        public double SlipLength => exS.l;

        /// <summary> radius R of the fluid-solid interface </summary>
        public double InterfaceRadius => exS.R;

        /// <summary> radius Ra at which the fluid velocity is <see cref="OuterVelocity"/> </summary>
        public double OuterRadius => exS.Ra;

        /// <summary> tangential fluid velocity at <see cref="OuterRadius"/> </summary>
        public double OuterVelocity => exS.Ua;

        /// <summary> radius Ri at which the displacement of the solid is zero </summary>
        public double InnerRadius => exS.Ri;

        /// <summary> shear modulus G (<see cref="SolidPhase.Solid.Lame2"/>) of the solid </summary>
        public double ShearModulus => exS.G;

        /// <summary> exact tangential slip velocity u(R) (the solid is at rest) </summary>
        public double ExactSlipVelocity => exS.vA(exS.R);

        /// <summary> exact shear rate (u' - u/r)(R), i.e. e_theta . (grad u + grad u^T) . e_r, at the interface </summary>
        public double ExactShearRate => exS.dvA(exS.R) - exS.vA(exS.R) / exS.R;

        /// <summary> coefficients (A1, B1, A2, B2): fluid velocity u(r) = A1 r + B1/r, solid displacement w(r) = A2 r + B2/r </summary>
        public (double A1, double B1, double A2, double B2) Coefficients => (exS.A1, exS.B1, exS.A2, exS.B2);

        public double mu_A => exS.muA;

        public double mu_B => exS.muA;

        public double Sigma => 0.9;

        public bool TestImmersedBoundary => false;

        public int SpatialDimension => 2;

        public double dt => 1.0;

        public double rho_A => exS.rhoA;

        public double rho_B => exS.rhoA;

        public bool Material => true;

        public bool steady => false;

        public bool IncludeConvection => true;

        public int LevelsetPolynomialDegree => 2;


        ExactSol exS;

        /// <summary>
        /// Steady exact solution in polar coordinates, see <see cref="FSTaylorCouetteNavierSlip"/>.
        /// </summary>
        internal class ExactSol {

            /// <summary> radius of the fluid-solid interface </summary>
            public readonly double R;

            /// <summary> u(Ra) = Ua </summary>
            public readonly double Ra = 2;

            /// <summary> u(Ra) = Ua </summary>
            public readonly double Ua = 1;

            /// <summary> w(Ri) = 0 </summary>
            public readonly double Ri = 0.5;

            /// <summary> slip length </summary>
            public readonly double l;

            /// <summary> surface tension of the fluid-solid interface </summary>
            public readonly double sigmaS;

            public readonly double rhoA = 1.3;

            public readonly double muA = 0.2;

            /// <summary> shear modulus of the solid </summary>
            public readonly double G = 10;

            /// <summary> fluid velocity u(r) = A1 r + B1/r </summary>
            public readonly double A1, B1;

            /// <summary> solid displacement w(r) = A2 r + B2/r </summary>
            public readonly double A2, B2;

            /// <summary> integration constant of the fluid pressure, such that p_A(R) = 0 </summary>
            readonly double pConst;

            public ExactSol(TractionVariant variant, double _R, double _l, double _sigmaS = 0.0) {
                this.R = _R;
                this.l = _l;
                this.sigmaS = _sigmaS;
                if(sigmaS.IsNaNorInf())
                    throw new ArgumentOutOfRangeException("solid surface tension must be finite");
                if(!(Ri < R && R < Ra))
                    throw new ArgumentOutOfRangeException("interface radius out of range");
                if(!(l > 0) || double.IsNaN(l))
                    throw new ArgumentOutOfRangeException("slip length must be positive (+infinity: free slip)");

                // fluid: u(Ra) = Ua  and  u(R) = l (u' - u/r)(R) = -2 l B1 / R^2;
                // l = infinity (free slip): B1 = -0, i.e. (u' - u/r)(R) = 0, rigid rotation
                B1 = -(Ua / Ra) * R / (1 / R - R / (Ra * Ra) + 2 * l / (R * R));
                A1 = (Ua - B1 / Ra) / Ra;

                // solid: w(Ri) = 0  and  balance of the tangential traction, G (w' - w/r)(R) = -2 G B2 / R^2
                switch(variant) {
                    case TractionVariant.Symmetric:
                    // mu_A (u' - u/r) = G (w' - w/r)
                    B2 = muA * B1 / G;
                    break;

                    case TractionVariant.GradUOnly:
                    // mu_A u' = G (w' - w/r)
                    B2 = -muA * (A1 - B1 / (R * R)) * R * R / (2 * G);
                    break;

                    default: throw new NotImplementedException();
                }
                A2 = -B2 / (Ri * Ri);

                pConst = 0;
                pConst = -pA(R);

                if(A1.IsNaNorInf() || B1.IsNaNorInf() || A2.IsNaNorInf() || B2.IsNaNorInf() || pConst.IsNaNorInf())
                    throw new ArithmeticException();
            }

            /// <summary>
            /// tangential velocity, phase A, radial coordinates
            /// </summary>
            public double vA(double r) {
                return A1 * r + B1 / r;
            }

            /// <summary>
            /// radial derivative of <see cref="vA"/>
            /// </summary>
            public double dvA(double r) {
                return A1 - B1 / (r * r);
            }

            /// <summary>
            /// velocity, phase B, radial coordinates
            /// </summary>
            public double vB(double r) {
                return 0;
            }

            /// <summary>
            /// velocity of the solid: at rest
            /// </summary>
            public double vC(double r) {
                return 0;
            }

            /// <summary>
            /// pressure, phase A, radial coordinates: p' = rho u^2 / r, p(R) = 0
            /// </summary>
            public double pA(double r) {
                return rhoA * (0.5 * A1 * A1 * r * r - 0.5 * B1 * B1 / (r * r) + 2 * A1 * B1 * Math.Log(r)) + pConst;
            }

            /// <summary>
            /// pressure, phase B, radial coordinates
            /// </summary>
            public double pB(double r) {
                return 0;
            }

            /// <summary>
            /// pressure of the solid: constant, the Laplace pressure sigma_s / R of the solid surface tension (p_A(R) = 0)
            /// </summary>
            public double pC(double r) {
                return sigmaS / R;
            }

            /// <summary>
            /// tangential displacement, phase A, radial coordinates
            /// </summary>
            public double uA(double r) {
                return 0;
            }

            /// <summary>
            /// tangential displacement, phase B, radial coordinates
            /// </summary>
            public double uB(double r) {
                return 0;
            }

            /// <summary>
            /// tangential displacement of the solid, radial coordinates
            /// </summary>
            public double uC(double r) {
                return A2 * r + B2 / r;
            }

            /// <summary>
            /// radial derivative of <see cref="uC"/>
            /// </summary>
            public double duC(double r) {
                return A2 - B2 / (r * r);
            }


            public double UA1(double[] X, double t) {
                return (-X[1] / X.L2Norm()) * vA(X.L2Norm());
            }

            public double UA2(double[] X, double t) {
                return (+X[0] / X.L2Norm()) * vA(X.L2Norm());
            }

            public double UB1(double[] X, double t) {
                return (-X[1] / X.L2Norm()) * vB(X.L2Norm());
            }

            public double UB2(double[] X, double t) {
                return (+X[0] / X.L2Norm()) * vB(X.L2Norm());
            }

            public double UC1(double[] X, double t) {
                return (-X[1] / X.L2Norm()) * vC(X.L2Norm());
            }

            public double UC2(double[] X, double t) {
                return (+X[0] / X.L2Norm()) * vC(X.L2Norm());
            }

            public double PA(double[] X, double t) {
                double p = pA(X.L2Norm());
                if(p.IsNaNorInf())
                    throw new ArithmeticException();
                return p;
            }

            public double PB(double[] X, double t) {
                double p = pB(X.L2Norm());
                if(p.IsNaNorInf())
                    throw new ArithmeticException();
                return p;
            }

            public double PC(double[] X, double t) {
                double p = pC(X.L2Norm());
                if(p.IsNaNorInf())
                    throw new ArithmeticException();
                return p;
            }

            public double DisA1(double[] X, double t) {
                return (-X[1] / X.L2Norm()) * uA(X.L2Norm());
            }

            public double DisA2(double[] X, double t) {
                return (+X[0] / X.L2Norm()) * uA(X.L2Norm());
            }

            public double DisB1(double[] X, double t) {
                return (-X[1] / X.L2Norm()) * uB(X.L2Norm());
            }

            public double DisB2(double[] X, double t) {
                return (+X[0] / X.L2Norm()) * uB(X.L2Norm());
            }

            public double DisC1(double[] X, double t) {
                return (-X[1] / X.L2Norm()) * uC(X.L2Norm());
            }

            public double DisC2(double[] X, double t) {
                return (+X[0] / X.L2Norm()) * uC(X.L2Norm());
            }

        }

        /// <summary>
        /// Residuals of the conditions which define the exact solution (all should be at round-off level):
        /// u(Ra) - Ua, w(Ri), Navier-slip condition u(R) - l (u' - u/r)(R) (for l = infinity, free slip: (u' - u/r)(R)),
        /// balance of the tangential traction at r = R for <see cref="TractionVariant.Symmetric"/> and for <see cref="TractionVariant.GradUOnly"/>
        /// (only the one which corresponds to <see cref="Variant"/> vanishes), p_A(R),
        /// and the balance of the normal traction at r = R, p_C(R) - p_A(R) - sigma_s / R (the normal viscous and elastic stresses vanish).
        /// </summary>
        public (double OuterVelocity, double InnerDisplacement, double NavierSlip, double TractionSymmetric, double TractionGradUOnly, double InterfacePressure, double NormalTraction) CheckExactSolution() {
            double R = exS.R;
            double shearRate = exS.dvA(R) - exS.vA(R) / R;
            double solidTraction = exS.G * (exS.duC(R) - exS.uC(R) / R);
            return (
                exS.vA(exS.Ra) - exS.Ua,
                exS.uC(exS.Ri),
                double.IsPositiveInfinity(exS.l) ? shearRate : exS.vA(R) - exS.l * shearRate,
                exS.muA * shearRate - solidTraction,
                exS.muA * exS.dvA(R) - solidTraction,
                exS.pA(R),
                exS.pC(R) - exS.pA(R) - exS.sigmaS / R);
        }


        public double[] AcceptableL2Error => new double[] { 1, 1, 1, 1, 1 };

        public double[] AcceptableResidual => new double[] { 1, 1, 1, 1, 1 };

        string innerWallTag = IncompressibleBcType.Velocity_Inlet.ToString() + "_inner";

        string outerWallTag = IncompressibleBcType.Velocity_Inlet.ToString() + "_outer";

        public GridCommons CreateGrid(int Resolution) {


            double[] Xnodes = GenericBlas.Linspace(-2, 2, 8 * Resolution + 1);
            double[] Ynodes = GenericBlas.Linspace(-2, 2, 8 * Resolution + 1);
            var cutOut = new BoundingBox(new double[] { -0.5, -0.5 }, new double[] { +0.5, +0.5 });
            var grd = Grid2D.Cartesian2DGrid(Xnodes, Ynodes, CutOuts: cutOut);

            grd.DefineEdgeTags(delegate (double[] X) {
                //byte et = 0;
                if(Math.Abs(X[0] - (-0.5)) <= 1.0e-8 || Math.Abs(X[0] - (+0.5)) <= 1.0e-8
                    || Math.Abs(X[1] - (-0.5)) <= 1.0e-8 || Math.Abs(X[1] - (+0.5)) <= 1.0e-8)
                    return innerWallTag;
                if(Math.Abs(X[0] - (-2)) <= 1.0e-8 || Math.Abs(X[0] - (+2)) <= 1.0e-8
                    || Math.Abs(X[1] - (-2)) <= 1.0e-8 || Math.Abs(X[1] - (+2)) <= 1.0e-8)
                    return outerWallTag;

                throw new ArgumentOutOfRangeException("error in DefineEdgeTags");
            });

            return grd;
        }

        public IDictionary<string, AppControl.BoundaryValueCollection> GetBoundaryConfig() {
            var config = new Dictionary<string, AppControl.BoundaryValueCollection>();


            config.Add(innerWallTag, new AppControl.BoundaryValueCollection());
            config[innerWallTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(0) + "#A", exS.UA1);
            config[innerWallTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(1) + "#A", exS.UA2);


            config.Add(outerWallTag, new AppControl.BoundaryValueCollection());
            if(TestImmersedBoundary) {
                // IBM - outer boundary is still species A
                config[outerWallTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(0) + "#A", exS.UA1);
                config[outerWallTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(1) + "#A", exS.UA2);
            } else {
                // 2-Phase-Interface within - outer boundary is species B
                config[outerWallTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(0) + "#B", exS.UB1);
                config[outerWallTag].Evaluators.Add(BoSSS.Solution.NSECommon.VariableNames.Velocity_d(1) + "#B", exS.UB2);
            }

            return config;
        }

        public Func<double[], double> GetF(string species, int d) {
            return (double[] X) => 0.0;
        }

        /// <summary>
        /// Fluid-fluid level set: not used, the entire fluid domain is species A
        /// </summary>
        public Func<double[], double, double> GetPhi() {
            return (X, t) => -1.0;
        }

        /// <summary>
        /// Level set of the fluid-solid interface, a circle with radius <see cref="InterfaceRadius"/>:
        /// negative in the fluid (outside), positive in the solid (inside); quadratic form
        /// </summary>
        public Func<double[], double, double> GetPhi2() {
            double R = exS.R;
            return (X, t) => -(X.L2NormPow2() - R * R);
        }

        public Func<double[], double, double> GetPhi2U(int d) {
            switch(d) {
                case 0: return exS.UC1;
                case 1: return exS.UC2;
                default: throw new ArgumentOutOfRangeException();
            }
        }

        public Func<double[], double, double> GetPress(string species) {
            switch(species) {
                case "A": return exS.PA;
                case "B": return exS.PB;
                case "C": return exS.PC;
                default: throw new ArgumentOutOfRangeException();
            }
        }

        public Func<double[], double, double> GetU(string species, int d) {

            switch(d) {
                case 0:
                switch(species) {
                    case "A": return exS.UA1;
                    case "B": return exS.UB1;
                    case "C": return exS.UC1;
                    default: throw new ArgumentOutOfRangeException();
                }

                case 1:
                switch(species) {
                    case "A": return exS.UA2;
                    case "B": return exS.UB2;
                    case "C": return exS.UC2;
                    default: throw new ArgumentOutOfRangeException();
                }

                default: throw new ArgumentOutOfRangeException();
            }
        }

        public Func<double[], double, double> GetDis(string species, int d) {

            switch(d) {
                case 0:
                switch(species) {
                    case "A": return exS.DisA1;
                    case "B": return exS.DisB1;
                    case "C": return exS.DisC1;
                    default: throw new ArgumentOutOfRangeException();
                }

                case 1:
                switch(species) {
                    case "A": return exS.DisA2;
                    case "B": return exS.DisB2;
                    case "C": return exS.DisC2;
                    default: throw new ArgumentOutOfRangeException();
                }

                default: throw new ArgumentOutOfRangeException();
            }
        }
    }


}
