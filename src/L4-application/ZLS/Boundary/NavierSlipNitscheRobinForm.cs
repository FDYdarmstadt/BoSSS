using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using ilPSP;
using ilPSP.Utils;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Linq;

namespace ZwoLevelSetSolver.Boundary {

    /// <summary>
    /// Tangential coupling at the fluid-solid interface for the Navier-slip condition (0 &lt; slip length l &lt; infinity),
    /// alternative to <see cref="NavierSlipVelocityPenaltyForm"/>; activated by <see cref="NavierSlipFormulation.NitscheRobin"/>.
    ///
    /// Notation: fluid F (IN, negative species), solid C (OUT, positive species), normal n from fluid to solid, P = I - n (x) n,
    /// [[m]] = m_F - m_C, viscous resp. elastic stress S_F = mu_F (grad u_F + grad u_F^T), S_C = G (grad w + grad w^T) + mu_C (grad u_C + grad u_C^T),
    /// {S n} = (S_F n + S_C n)/2. The Navier-slip condition is P [[u]] + (l/mu_F) P S_F n = 0, the balance of the tangential traction is P S_F n = P S_C n.
    ///
    /// This form is the penalty
    ///   eta/(1 + eta l) * ( mu_F P [[u]] + l P {S n} ) . [[v]] ,       eta = (mu_max/mu_F) (p+1)^2 / (2 h_C),
    /// i.e., with respect to <see cref="NavierSlipVelocityPenaltyForm"/>, which is  mu_F eta ( P [[u]] + l P (grad u_F + grad u_F^T) n ) . [[v]] :
    /// - the penalty factor is scaled with 1/(1 + eta l), and
    /// - the residual of the Navier-slip condition is formed with the average traction {S n} instead of the traction of the fluid.
    /// Together with the consistency term - {S n} . [[v]] (<see cref="NeoHookeanBoundaryForm"/>), the tangential part of the coupling is
    ///   - 1/(1 + eta l) P {S n} . [[v]]  +  mu_F eta/(1 + eta l) P [[u]] . [[v]] ,
    /// which is the Nitsche method for Robin-type conditions (Juntunen and Stenberg, Math. Comp. 78, 2009;
    /// for the Navier-slip condition: Winter, Schott, Massing and Wall, CMAME 330, 2018), here without the adjoint-consistency terms:
    /// - it is consistent for all eta (the exact solution fulfills both, the Navier-slip condition and the traction balance);
    /// - for l -> 0, it is the tangential no-slip coupling (consistency term and penalty mu_F eta);
    /// - for l >> h, it becomes the friction law (mu_F/l) P [[u]] . [[v]], i.e. the natural (weak) imposition of the Navier-slip condition;
    ///   in particular, no velocity gradient is multiplied by a factor which grows like l/h, as it is the case for <see cref="NavierSlipVelocityPenaltyForm"/>.
    /// The normal coupling (<see cref="NoSlipVelocityPenaltyFormNormal"/>) is not affected.
    /// </summary>
    class NavierSlipNitscheRobinForm : ILevelSetForm, ILevelSetEquationComponentCoefficient, ISupportsJacobianComponent {
        int levelSetIndex;
        string solidSpecies;
        string fluidSpecies;
        string[] variableNames;
        int d;
        int D;
        double fluidViscosity;
        double solidViscosity;
        double lame2;
        double maxViscosity;
        double slipLength;

        /// <param name="fluidViscosity">mu_F</param>
        /// <param name="solidViscosity">mu_C (Kelvin-Voigt viscosity of the solid)</param>
        /// <param name="lame2">shear modulus G of the solid</param>
        /// <param name="slipLength">Navier slip length l, positive and finite</param>
        public NavierSlipNitscheRobinForm(string fluidSpecies, string solidSpecies, int d, int D, int levelSetIndex,
            double fluidViscosity, double solidViscosity, double lame2, double slipLength) {
            if(!(slipLength > 0) || double.IsInfinity(slipLength) || double.IsNaN(slipLength))
                throw new ArgumentOutOfRangeException(nameof(slipLength), "slip length must be positive and finite");
            if(!(fluidViscosity > 0))
                throw new ArgumentOutOfRangeException(nameof(fluidViscosity));
            this.levelSetIndex = levelSetIndex;
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;
            this.d = d;
            this.D = D;
            this.fluidViscosity = fluidViscosity;
            this.solidViscosity = solidViscosity;
            this.lame2 = lame2;
            this.maxViscosity = Math.Max(fluidViscosity, solidViscosity);
            this.slipLength = slipLength;
            variableNames = BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D);
            variableNames = variableNames.Cat(ZwoLevelSetSolver.VariableNames.DisplacementVector(D));
        }

        public int LevelSetIndex => levelSetIndex;

        public string PositiveSpecies => solidSpecies;

        public string NegativeSpecies => fluidSpecies;

        public TermActivationFlags LevelSetTerms {
            get { return TermActivationFlags.UxV | TermActivationFlags.GradUxV; }
        }

        public IList<string> ArgumentOrdering => variableNames;

        public IList<string> ParameterOrdering => new string[0];

        MultidimensionalArray cj;

        double penalty;

        public void CoefficientUpdate(CoefficientSet csA, CoefficientSet csB, int[] DomainDGdeg, int TestDGdeg) {
            // same length scale and degree-dependence as in the other penalty forms of the fluid-solid interface
            double _p = DomainDGdeg.Max();
            int _D = csB.GrdDat.SpatialDimension;
            double penalty_deg_tri = (_p + 1) * (_p + _D) / _D; // formula for triangles/tetras
            double penalty_deg_sqr = (_p + 1.0) * (_p + 1.0); // formula for squares/cubes
            penalty = Math.Max(penalty_deg_tri, penalty_deg_sqr); // the conservative choice

            cj = csB.CellLengthScales;
        }

        /// <summary>
        /// (p+1)^2 / h_C
        /// </summary>
        double Penalty(int jCellIn, int jCellOut) {
            double penaltySizeFactor_A = 1.0 / cj[jCellIn];
            double penaltySizeFactor_B = jCellOut >= 0 ? 1.0 / cj[jCellOut] : 0;

            double penaltySizeFactor = Math.Max(penaltySizeFactor_A, penaltySizeFactor_B);

            Debug.Assert(!double.IsNaN(penaltySizeFactor_A));
            Debug.Assert(!double.IsNaN(penaltySizeFactor_B));
            Debug.Assert(!double.IsInfinity(penaltySizeFactor_A));
            Debug.Assert(!double.IsInfinity(penaltySizeFactor_B));
            Debug.Assert(!double.IsInfinity(penalty));

            double µ = penaltySizeFactor * penalty;
            if(µ.IsNaNorInf())
                throw new ArithmeticException("Inf/NaN in penalty computation.");
            return µ;
        }

        public double InnerEdgeForm(ref CommonParams inp, double[] _uIN, double[] _uOUT, double[,] _Grad_uIN, double[,] _Grad_uOUT, double _vIN, double _vOUT, double[] _Grad_vIN, double[] _Grad_vOUT) {
            double[] n = inp.Normal;

            // eta: such that, for l -> 0, the penalty mu_F*eta is the tangential penalty of the residual-penalty form, 0.5*mu_max*(p+1)^2/h_C
            double eta = 0.5 * (maxViscosity / fluidViscosity) * Penalty(inp.jCellIn, inp.jCellOut);
            double scale = eta / (1.0 + eta * slipLength);

            // component d of P [[u]] and of P {S n}
            double jump_d = _uIN[d] - _uOUT[d];
            double jump_n = 0.0;
            double Sn_d = 0.0;
            double Sn_n = 0.0;
            for(int i = 0; i < D; i++) {
                jump_n += (_uIN[i] - _uOUT[i]) * n[i];

                double Sn_i = 0.0; // i-th component of {S n}
                for(int j = 0; j < D; j++) {
                    double S_F = fluidViscosity * (_Grad_uIN[i, j] + _Grad_uIN[j, i]);
                    double S_C = lame2 * (_Grad_uOUT[D + i, j] + _Grad_uOUT[D + j, i])
                        + solidViscosity * (_Grad_uOUT[i, j] + _Grad_uOUT[j, i]);
                    Sn_i += 0.5 * (S_F + S_C) * n[j];
                }
                Sn_n += Sn_i * n[i];
                if(i == d)
                    Sn_d = Sn_i;
            }
            double jump_t = jump_d - jump_n * n[d];
            double Sn_t = Sn_d - Sn_n * n[d];

            return scale * (fluidViscosity * jump_t + slipLength * Sn_t) * (_vIN - _vOUT);
        }

        public IEquationComponent[] GetJacobianComponents(int SpatialDimension) {
            var JacobiComp = new LevelSetFormDifferentiator(this, SpatialDimension);
            return new IEquationComponent[] { JacobiComp };
        }
    }
}
