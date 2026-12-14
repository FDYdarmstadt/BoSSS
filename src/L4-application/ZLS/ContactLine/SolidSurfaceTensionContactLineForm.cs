using BoSSS.Foundation;
using BoSSS.Foundation.XDG;
using ilPSP;
using System;

namespace ZwoLevelSetSolver.ContactLine {

    /// <summary>
    /// Line force of the solid surface tensions at the contact line, acting on the solid (species C):
    /// the A-C and B-C surfaces pull the contact line along the solid surface towards their own side,
    /// i.e. F = (sigma_BC - sigma_AC) * t_s, where t_s is tangential to the solid surface, normal to the contact line
    /// and points from the A side (liquid) to the B side (gas).
    /// </summary>
    /// <remarks>
    /// The normal part of these edge forces (kink of the solid surface at the ridge tip) is contained, smeared out,
    /// in the curvature term sigma * kappa * n of <see cref="Boundary.NeoHookeanBoundaryForm"/>; this form adds the tangential part,
    /// which balances the tangential component of the liquid-gas pull (<see cref="LaplaceBeltramiEquilibriumForm"/>)
    /// at Young's angle, sigma_BC = sigma_AC + sigma_AB * cos(theta).
    /// </remarks>
    class SolidSurfaceTensionContactLineForm : ContactLineForm, ISpeciesFilter {
        int d;
        double sigma_AC;
        double sigma_BC;

        public SolidSurfaceTensionContactLineForm(int d, int D, double sigma_AC, double sigma_BC) : base(D) {
            this.d = d;
            this.sigma_AC = sigma_AC;
            this.sigma_BC = sigma_BC;
        }

        public string ValidSpecies => "C";

        public override double VolumeForm(ref CommonParamsVol cpv, double[] U, double[,] GradU, double V, double[] GradV) {
            Vector SolidNormal = SolidSurfaceNormal(ref cpv); // points into the solid
            Vector FluidNormal = FluidSurfaceNormal(ref cpv); // points from A to B
            Vector t_s = SurfaceUtilities.Tangent(SolidNormal, FluidNormal); // fluid normal projected onto the solid surface: from the A side to the B side

            // same sign convention as LaplaceBeltramiEquilibriumForm: the form is -F * V
            double force = (sigma_BC - sigma_AC) * t_s[d];
            return -force * V;
        }
    }
}
