using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using ilPSP;
using ilPSP.Utils;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Linq;
using System.Text;
using System.Threading.Tasks;

namespace ZwoLevelSetSolver.Boundary {

    /// <summary>
    /// Consistency term of the fluid-solid coupling (level set 1): - {sigma n} . [[v]], with the mean of the fluid traction
    /// (viscous, mu_F (grad u + grad u^T), and pressure) and the solid traction (elastic G (grad w + grad w^T), Kelvin-Voigt viscous and pressure);
    /// fluid F = IN (negative species), solid C = OUT, n from F to C, [[v]] = v_F - v_C;
    /// optionally plus the jump sigma_s kappa n of the traction (surface tension of the solid surface).
    /// With <c>normalTractionOnly</c> (free slip, slip length infinity), only the normal component - (n . {sigma n}) (n . [[v]]) is used.
    /// </summary>
    class NeoHookeanBoundaryForm : ILevelSetForm, ISupportsJacobianComponent {
        int levelSetIndex;
        string solidSpecies;
        string fluidSpecies;
        string[] variableNames;
        int D;//Should check here!!!
        int d;
        double fluidViscosity;
        double solidViscosity;
        double lame2;
        double sigma;
        bool normalTractionOnly;
        string curvatureParamName;

        /// <param name="sigma">
        /// surface tension of the fluid-solid interface (level set <paramref name="levelSetIndex"/>);
        /// if non-zero, the jump sigma * curvature * n of the traction is added, using the curvature of <see cref="VariableNames.SolidLevelSetCG"/>
        /// </param>
        /// <param name="normalTractionOnly">
        /// free slip (slip length infinity): only the normal component of the consistency term, - (n . {sigma n}) (n . [[v]]);
        /// the tangential conditions, P sigma_F n = 0 and P sigma_C n = 0, are then the natural conditions of the bulk forms of each side.
        /// This is the limit l -&gt; infinity of this form together with <see cref="NavierSlipNitscheRobinForm"/>
        /// (whose tangential part cancels the tangential part of this form for l -&gt; infinity),
        /// without the round-off of that cancellation; see <see cref="NavierCauchyBoundary"/>.
        /// false (default): full traction.
        /// </param>
        public NeoHookeanBoundaryForm(string fluidSpecies, string solidSpecies, int d, int D, int levelSetIndex,
            double fluidViscosity, double solidViscosity, double lame2, double sigma = 0.0, bool normalTractionOnly = false) {
            this.levelSetIndex = levelSetIndex;
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;
            this.solidViscosity = solidViscosity;
            this.lame2 = lame2;
            this.fluidViscosity = fluidViscosity;
            this.sigma = sigma;
            this.normalTractionOnly = normalTractionOnly;
            this.d = d;
            this.D = D;
            variableNames = BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D);
            variableNames = variableNames.Cat(ZwoLevelSetSolver.VariableNames.DisplacementVector(D));
            variableNames = variableNames.Cat(BoSSS.Solution.NSECommon.VariableNames.Pressure);
            curvatureParamName = BoSSS.Solution.NSECommon.VariableNames.AsLevelSetVariable(ZwoLevelSetSolver.VariableNames.SolidLevelSetCG, BoSSS.Solution.NSECommon.VariableNames.Curvature);
        }

        public int LevelSetIndex => levelSetIndex;

        public string PositiveSpecies => solidSpecies;

        public string NegativeSpecies => fluidSpecies;

        public TermActivationFlags LevelSetTerms {
            get { return TermActivationFlags.UxV | TermActivationFlags.GradUxV | TermActivationFlags.UxGradV; }
        }

        public IList<string> ArgumentOrdering => variableNames;

        public IList<string> ParameterOrdering => sigma != 0.0 ? new string[] { curvatureParamName } : new string[0];

        public double InnerEdgeForm(ref CommonParams inp, double[] _uIN, double[] _uOUT, double[,] _Grad_uIN, double[,] _Grad_uOUT, double _vIN, double _vOUT, double[] _Grad_vIN, double[] _Grad_vOUT) {
            if(normalTractionOnly)
                return NormalTractionOnlyForm(ref inp, _uIN, _uOUT, _Grad_uIN, _Grad_uOUT, _vIN, _vOUT);

            //pressure
            double pIn = (_uIN[2 * D]) * inp.Normal[d];
            double pOut = (_uOUT[2 * D]) * inp.Normal[d];

            //Tension, consistency
            double fluidStress = 0.0;
            double fluidStressT = 0.0;
            for(int i = 0; i < D; i++) {
                fluidStress -= 1 * fluidViscosity * (_Grad_uIN[d, i]) * inp.Normal[i];
                fluidStressT -= 1 * fluidViscosity * (_Grad_uIN[i, d]) * inp.Normal[i];
            }

            double solidStress = 0.0;
            double solidStressT = 0.0;
            double viscousStress = 0.0;
            double viscousStressT = 0.0;

            for(int i = 0; i < D; i++) {
                solidStress -= 1 * lame2 * (_Grad_uOUT[D + d, i]) * inp.Normal[i];
                solidStressT -= 1 * lame2 * (_Grad_uOUT[D + i, d]) * inp.Normal[i];
                
                viscousStress -= 1 * solidViscosity * (_Grad_uOUT[d, i]) * inp.Normal[i];
                viscousStressT -= 1 * solidViscosity * (_Grad_uOUT[i, d]) * inp.Normal[i];
            }

            double stress = (fluidStress + fluidStressT + pIn + solidStress + solidStressT + viscousStress + viscousStressT + pOut) * 0.5;//Lacking surface tension and curvature here? Should be SIP form?

            if(sigma == 0.0)
                return  (stress ) * _vIN -  (stress) * _vOUT;

            // surface tension of the solid surface: jump of the traction, distributed equally to both sides;
            // in 3D the curvature parameter is the mean curvature (kappa1 + kappa2)/2 (see CurvatureAlgorithms.ProjectTotalCurvature),
            // the jump needs the total curvature kappa1 + kappa2
            double curvature = (D == 3 ? 2.0 : 1.0) * inp.Parameters_IN[0];
            double jump = sigma * curvature * inp.Normal[d];
            double fluxIn = stress + 0.5 * jump;
            double fluxOut = stress - 0.5 * jump;

            return fluxIn * _vIN - fluxOut * _vOUT;
        }

        /// <summary>
        /// component <paramref name="k"/> of - {sigma n}, with the same expressions as in <see cref="InnerEdgeForm"/> (there for k = d)
        /// </summary>
        double MeanTractionComponent(int k, double[] n, double[] _uIN, double[] _uOUT, double[,] _Grad_uIN, double[,] _Grad_uOUT) {
            double pIn = (_uIN[2 * D]) * n[k];
            double pOut = (_uOUT[2 * D]) * n[k];

            double fluidStress = 0.0;
            double fluidStressT = 0.0;
            double solidStress = 0.0;
            double solidStressT = 0.0;
            double viscousStress = 0.0;
            double viscousStressT = 0.0;
            for(int i = 0; i < D; i++) {
                fluidStress -= fluidViscosity * (_Grad_uIN[k, i]) * n[i];
                fluidStressT -= fluidViscosity * (_Grad_uIN[i, k]) * n[i];

                solidStress -= lame2 * (_Grad_uOUT[D + k, i]) * n[i];
                solidStressT -= lame2 * (_Grad_uOUT[D + i, k]) * n[i];

                viscousStress -= solidViscosity * (_Grad_uOUT[k, i]) * n[i];
                viscousStressT -= solidViscosity * (_Grad_uOUT[i, k]) * n[i];
            }

            return (fluidStress + fluidStressT + pIn + solidStress + solidStressT + viscousStress + viscousStressT + pOut) * 0.5;
        }

        /// <summary>
        /// free slip: - (n . {sigma n}) n_d [[v]]_d, plus the jump of the traction due to the surface tension of the solid surface (purely normal)
        /// </summary>
        double NormalTractionOnlyForm(ref CommonParams inp, double[] _uIN, double[] _uOUT, double[,] _Grad_uIN, double[,] _Grad_uOUT, double _vIN, double _vOUT) {
            double[] n = inp.Normal;

            // normal component of - {sigma n}
            double tn = 0.0;
            for(int k = 0; k < D; k++)
                tn += MeanTractionComponent(k, n, _uIN, _uOUT, _Grad_uIN, _Grad_uOUT) * n[k];
            double stress = tn * n[d];

            if(sigma == 0.0)
                return stress * _vIN - stress * _vOUT;

            // surface tension of the solid surface, as in InnerEdgeForm
            double curvature = (D == 3 ? 2.0 : 1.0) * inp.Parameters_IN[0];
            double jump = sigma * curvature * n[d];
            double fluxIn = stress + 0.5 * jump;
            double fluxOut = stress - 0.5 * jump;

            return fluxIn * _vIN - fluxOut * _vOUT;
        }

        public IEquationComponent[] GetJacobianComponents(int SpatialDimension)
        {
            var JacobiComp = new LevelSetFormDifferentiator(this, SpatialDimension);
            return new IEquationComponent[] { JacobiComp };
        }
    }

    class NeoHookeanNeumannForm : ILevelSetForm, ISupportsJacobianComponent, ILevelSetEquationComponentCoefficient {
        int levelSetIndex;
        string solidSpecies;
        string fluidSpecies;
        string[] variableNames;
        int D = 2;
        int d;
        double fluidViscosity;
        double solidViscosity;
        double lame2;

        public NeoHookeanNeumannForm(string fluidSpecies, string solidSpecies, int d, int levelSetIndex, 
            double fluidViscosity, double solidViscosity, double lame2) {
            this.levelSetIndex = levelSetIndex;
            this.fluidSpecies = fluidSpecies;
            this.solidSpecies = solidSpecies;
            this.solidViscosity = solidViscosity;
            this.lame2 = lame2;
            this.fluidViscosity = fluidViscosity;
            this.d = d;
            variableNames = BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D);
            variableNames = variableNames.Cat(ZwoLevelSetSolver.VariableNames.DisplacementVector(D));
            variableNames = variableNames.Cat(BoSSS.Solution.NSECommon.VariableNames.Pressure);
        }

        public int LevelSetIndex => levelSetIndex;

        public string PositiveSpecies => solidSpecies;

        public string NegativeSpecies => fluidSpecies;

        public TermActivationFlags LevelSetTerms {
            get { return TermActivationFlags.UxV | TermActivationFlags.GradUxV | TermActivationFlags.UxGradV; }
        }

        MultidimensionalArray cj;

        double penalty;

        public void CoefficientUpdate(CoefficientSet csA, CoefficientSet csB, int[] DomainDGdeg, int TestDGdeg) {
            double _p = DomainDGdeg.Max();
            double penalty_deg_tri = (_p + 1) * (_p + D) / D; // formula for triangles/tetras
            double penalty_deg_sqr = (_p + 1.0) * (_p + 1.0); // formula for squares/cubes
            penalty = Math.Max(penalty_deg_tri, penalty_deg_sqr); // the conservative choice

            cj = csB.CellLengthScales;
        }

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

        public IList<string> ArgumentOrdering => variableNames;

        public IList<string> ParameterOrdering => new string[0];

        public double InnerEdgeForm(ref CommonParams inp, double[] _uIN, double[] _uOUT, double[,] _Grad_uIN, double[,] _Grad_uOUT, double _vIN, double _vOUT, double[] _Grad_vIN, double[] _Grad_vOUT) {

            //pressure
            double pIn = (_uIN[2 * D]) * inp.Normal[d];

            //Tension, consistency
            double fluidStress = 0.0;
            double fluidStressT = 0.0;

            for(int i = 0; i < D; i++) {
                fluidStress -= 1 * fluidViscosity * (_Grad_uIN[d, i]) * inp.Normal[i];
                fluidStressT -= 1 * fluidViscosity * (_Grad_uIN[i, d]) * inp.Normal[i];
            }

            return (fluidStress + pIn ) * (_vIN)
                + ( fluidStress + pIn) * (-_vOUT);
        }

        public IEquationComponent[] GetJacobianComponents(int SpatialDimension) {
            var JacobiComp = new LevelSetFormDifferentiator(this, SpatialDimension);
            return new IEquationComponent[] { JacobiComp };
        }
    }

}
