using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.XDG;
using BoSSS.Foundation.XDG.OperatorFactory;
using BoSSS.Solution.LevelSetTools.SolverWithLevelSetUpdater;
using ilPSP;
using ilPSP.Utils;
using MPI.Wrappers;
using System;
using System.Collections.Generic;
using System.Linq;

namespace ZwoLevelSetSolver.ContactLine {

    /// <summary>
    /// Coordinate across the contact line for <see cref="DistributedContactLineForce"/>:
    /// \f$ \psi = \varphi / c \f$ and its gradient, where \f$ \varphi \f$ is the DG representation of the fluid level set (level set 0) and
    /// \f$ c \f$ is the mean of \f$ |\mathbf P_C \nabla\varphi| \f$ in the cells cut by both level sets
    /// (\f$ \mathbf P_C \f$: projection onto the tangent plane of the solid surface, level set 1).
    /// Near the contact line, \f$ \psi \f$ approximates the distance from the contact line along the solid surface.
    /// Since \f$ c \f$ is a constant, the weight \f$ \delta_\varepsilon(\psi) |\mathbf P_C \nabla\psi| \f$ integrates to one
    /// across the band for any shape of \f$ \varphi \f$ (no reinitialization needed).
    /// </summary>
    class ContactLineCoordinate : ParameterS, ILevelSetParameter {

        /// <summary>
        /// name of the coordinate field
        /// </summary>
        public const string CoordinateName = "ContactLineCoordinate";

        /// <summary>
        /// names of the coordinate field and its gradient
        /// </summary>
        public static string[] Names(int D) {
            return new[] { CoordinateName }.Cat(D.ForLoop(d => CoordinateName + "Gradient" + "XYZ"[d]));
        }

        readonly int D;
        readonly int degree;
        readonly string[] names;

        /// <summary>
        /// current scaling \f$ c \f$; NaN before the first update
        /// </summary>
        public double Scale { get; private set; } = double.NaN;

        /// <param name="degree">DG degree of the coordinate field, typically the degree of the fluid level set</param>
        public ContactLineCoordinate(int D, int degree) {
            this.D = D;
            this.degree = degree;
            names = Names(D);
        }

        public override IList<string> ParameterNames => names;

        public override DelParameterFactory Factory => ParameterFactory;

        public (string, DGField)[] ParameterFactory(IReadOnlyDictionary<string, DGField> DomainVarFields) {
            IGridData gridData = DomainVarFields.First().Value.GridDat;
            Basis basis = new Basis(gridData, degree);
            return names.Select(n => (n, (DGField)new SinglePhaseField(basis, n))).ToArray();
        }

        public void LevelSetParameterUpdate(DualLevelSet levelSet, double time,
            IReadOnlyDictionary<string, DGField> DomainVarFields,
            IReadOnlyDictionary<string, DGField> ParameterVarFields) {

            if(levelSet.LevelSetIndex != 0)
                throw new ArgumentException("the contact-line coordinate must be registered on the fluid level set (index 0)");
            LevelSetTracker trk = levelSet.Tracker;
            // DG level set: the CG level set is projected only on the cut cells and set to +-1 outside (ContinuityProjection.SetFarField),
            // which would cut the band off at the cut cells of the fluid interface
            SinglePhaseField phi = levelSet.DGLevelSet;
            var phi2 = (SinglePhaseField)trk.LevelSets[1];

            double c = MeanTangentialGradient(trk, phi, phi2);
            if(c > 0.0)
                Scale = c;
            else if(double.IsNaN(Scale))
                Scale = 1.0; // no contact line: the coordinate is not used anywhere

            DGField psi = ParameterVarFields[names[0]];
            psi.Clear();
            psi.AccLaidBack(1.0 / Scale, phi);

            var gradPsi = new VectorField<DGField>(D.ForLoop(d => ParameterVarFields[names[1 + d]]));
            gradPsi.Clear();
            gradPsi.Gradient(1.0 / Scale, phi);
        }

        /// <summary>
        /// mean of \f$ |\mathbf P_C \nabla\varphi| \f$ at the centers of the cells cut by both level sets (MPI-global); NaN if there are none
        /// </summary>
        static double MeanTangentialGradient(LevelSetTracker trk, SinglePhaseField phi, SinglePhaseField phi2) {
            int D = trk.GridDat.SpatialDimension;
            CellMask doubleCut = trk.Regions.GetCutCellMask4LevSet(0).Intersect(trk.Regions.GetCutCellMask4LevSet(1));

            var gradPhi = MultidimensionalArray.Create(1, 1, D);
            var gradPhi2 = MultidimensionalArray.Create(1, 1, D);
            double sum = 0.0, cnt = 0.0;
            foreach(int j in doubleCut.ItemEnum) {
                NodeSet center = trk.GridDat.iGeomCells.GetRefElement(j).Center;
                phi.EvaluateGradient(j, 1, center, gradPhi, 0, 0.0);
                phi2.EvaluateGradient(j, 1, center, gradPhi2, 0, 0.0);

                var g = new Vector(D);
                var nC = new Vector(D);
                for(int d = 0; d < D; d++) {
                    g[d] = gradPhi[0, 0, d];
                    nC[d] = gradPhi2[0, 0, d];
                }
                if(nC.Abs() <= 0.0)
                    continue;
                nC.NormalizeInPlace();
                sum += (g - (g * nC) * nC).Abs();
                cnt += 1.0;
            }
            double[] glob = new[] { sum, cnt }.MPISum();
            return glob[1] > 0.0 ? glob[0] / glob[1] : double.NaN;
        }
    }
}
