using BoSSS.Foundation.XDG.OperatorFactory;
using ilPSP.Utils;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Threading.Tasks;

namespace ZwoLevelSetSolver.ContactLine {
    class EquilibriumContactLine : SurfaceEquation {
        string codomainName;

        public override string FirstSpeciesName => "A";

        public override string SecondSpeciesName => "B";

        public override string CodomainName => codomainName;

        /// <param name="sigma_AC">surface tension of the solid surface on the liquid side, see <see cref="SolidSurfaceTensionContactLineForm"/></param>
        /// <param name="sigma_BC">surface tension of the solid surface on the gas side, see <see cref="SolidSurfaceTensionContactLineForm"/></param>
        /// <param name="solidForcesAtLine">
        /// if false, the forces on the solid (C) are left out here, because they are applied distributed over a band
        /// by <see cref="DistributedContactLineForce"/>; the compensation on the fluids (A, B) stays at the line
        /// </param>
        public EquilibriumContactLine(int d, int D, double beta, double theta, double sigma_AC = 0.0, double sigma_BC = 0.0, bool solidForcesAtLine = true) {
            codomainName = BoSSS.Solution.NSECommon.EquationNames.MomentumEquationComponent(d);
            AddContactLineComponent(new LaplaceBeltramiEquilibriumForm(d, D, -1, "A"));
            AddContactLineComponent(new LaplaceBeltramiEquilibriumForm(d, D, -1, "B"));
            if(solidForcesAtLine) {
                AddContactLineComponent(new LaplaceBeltramiEquilibriumForm(d, D, 2, "C"));
                if(sigma_AC != sigma_BC)
                    AddContactLineComponent(new SolidSurfaceTensionContactLineForm(d, D, sigma_AC, sigma_BC));
            }

            AddVariableNames(BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D));
            AddParameter(BoSSS.Solution.NSECommon.VariableNames.NormalVector(D)
                .Cat(BoSSS.Solution.NSECommon.VariableNames.AsLevelSetVariable(ZwoLevelSetSolver.VariableNames.SolidLevelSetCG, BoSSS.Solution.NSECommon.VariableNames.NormalVector(D)))
                .Cat(BoSSS.Solution.NSECommon.VariableNames.MaxSigma));
        }
    }
}
