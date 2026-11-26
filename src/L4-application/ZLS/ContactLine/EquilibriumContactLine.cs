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
        /// <param name="gnbcReactionSigma">
        /// if non-zero (and <paramref name="solidForcesAtLine"/>): sigma_AB of the GNBC, whose reaction is applied to the solid at the line
        /// (<see cref="GNBCReactionContactLineForm"/>, <see cref="ZLS_Control.GNBCReactionOnSolid"/>); 0 (default): no reaction
        /// </param>
        /// <param name="gnbcThetaE">static contact angle of the GNBC (radians), only used with <paramref name="gnbcReactionSigma"/></param>
        public EquilibriumContactLine(int d, int D, double beta, double theta, double sigma_AC = 0.0, double sigma_BC = 0.0, bool solidForcesAtLine = true,
            double gnbcReactionSigma = 0.0, double gnbcThetaE = 0.0) {
            codomainName = BoSSS.Solution.NSECommon.EquationNames.MomentumEquationComponent(d);
            AddContactLineComponent(new LaplaceBeltramiEquilibriumForm(d, D, -1, "A"));
            AddContactLineComponent(new LaplaceBeltramiEquilibriumForm(d, D, -1, "B"));
            if(solidForcesAtLine) {
                // The line force on the solid is tested with the solid test function only. Testing it with the average of the fluid and
                // solid test functions (1/2 on C, 1/4 on A and B), as DistributedContactLineForceForm does for the band, was tried
                // (2026-11-12) and increased the velocity in ThreePhaseContactLine_TensionBalance by a factor of 3: a force concentrated
                // at the line cannot be resolved, and the fluids would receive a net point force; here they receive none.
                AddContactLineComponent(new LaplaceBeltramiEquilibriumForm(d, D, 2, "C"));
                if(sigma_AC != sigma_BC)
                    AddContactLineComponent(new SolidSurfaceTensionContactLineForm(d, D, sigma_AC, sigma_BC));
                if(gnbcReactionSigma != 0.0)
                    AddContactLineComponent(new GNBCReactionContactLineForm(d, D, gnbcReactionSigma, gnbcThetaE));
            }

            AddVariableNames(BoSSS.Solution.NSECommon.VariableNames.VelocityVector(D));
            AddParameter(BoSSS.Solution.NSECommon.VariableNames.NormalVector(D)
                .Cat(BoSSS.Solution.NSECommon.VariableNames.AsLevelSetVariable(ZwoLevelSetSolver.VariableNames.SolidLevelSetCG, BoSSS.Solution.NSECommon.VariableNames.NormalVector(D)))
                .Cat(BoSSS.Solution.NSECommon.VariableNames.MaxSigma));
        }
    }
}
