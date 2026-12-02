/* =======================================================================
Copyright 2017 Technische Universitaet Darmstadt, Fachgebiet fuer Stroemungsdynamik (chair of fluid dynamics)

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/

using System;
using NUnit.Framework;
using ilPSP.Utils;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Foundation.XDG;
using BoSSS.Solution.Utils;

namespace BoSSS.Application.MultigridTest {

    /// <summary>
    /// Multigrid tests (see <see cref="TestProgramBaseMG"/>) on exact polar cells (<see cref="CellType.Square_Polar"/>):
    /// quarter of a ring, 1 &lt;= r &lt;= 2, 0 &lt;= φ &lt;= π/2, with 16 x 16 cells, not periodic;
    /// test fields: polynomials in r and φ, which are exactly representable on polar cells;
    /// XDG tests: spiral r = <see cref="R0"/> + c·φ (species B inside), with Saye cut-cell quadrature.
    /// </summary>
    [TestFixture]
    class TestProgramPolarMG : TestProgramBaseMG {

        /// <summary> inner radius of the ring </summary>
        const double rIn = 1.0;

        /// <summary> outer radius of the ring </summary>
        const double rOut = 2.0;

        /// <summary> angular extent of the sector, in turns (1.0 corresponds to 2π) </summary>
        const double sEnd = 0.25;

        /// <summary> number of cells in r- and in φ-direction </summary>
        const int NoOfCells = 16;

        /// <summary> angular extent of the sector, in radians </summary>
        const double DeltaPhi = 2.0 * Math.PI * sEnd;

        /// <summary> radius of the interface at φ = 0 </summary>
        const double R0 = 1.30;

        /// <summary>
        /// radius of the interface at φ = <see cref="DeltaPhi"/>;
        /// with <see cref="R0"/>, the spiral cuts 24 cells, 16 of them with a piece smaller than 0.3 of the cell volume
        /// (i.e. the agglomeration threshold 0.3 causes agglomeration); the smallest piece is 4.1 % of the cell volume,
        /// and the spiral passes the grid nodes in a distance of at least 0.2 times the cell width in r-direction
        /// </summary>
        const double R1 = 1.80;

        /// <summary> slope of the spiral, i.e. r = R0 + c·φ </summary>
        const double c = (R1 - R0) / DeltaPhi;

        /// <summary> radius </summary>
        static double R(double x, double y) => Math.Sqrt(x * x + y * y);

        /// <summary> polar angle; the sector must not contain φ = ±π, where atan2 jumps </summary>
        static double Phi(double x, double y) => Math.Atan2(y, x);

        /// <summary>
        /// Quarter of a ring with 16 x 16 polar cells; not periodic in φ-direction, since the extrapolation between cells
        /// does not apply the periodic transformation, and the test polynomials in φ are not periodic.
        /// </summary>
        protected override GridData CreateGrid() {
            return Grid2D.CurvedSquareGrid(GenericBlas.Linspace(rIn, rOut, NoOfCells + 1), GenericBlas.Linspace(0, sEnd, NoOfCells + 1), CellType.Square_Polar, PeriodicS: false).GridData;
        }

        /// <summary>
        /// polynomials in r and φ (the same polynomials as in <see cref="TestProgramLinearMG"/>, with x → r and y → φ)
        /// </summary>
        protected override void SetTestValue(ConventionalDGField f) {
            switch (f.Basis.Degree) {

                case 0:
                    f.ProjectField(((x, y) => 1.0));
                    break;
                case 1:
                    f.ProjectField(((x, y) => 1.0 + R(x, y) - Phi(x, y)));
                    break;
                case 2:
                    f.ProjectField(((x, y) => 1.0 + R(x, y) - Phi(x, y) + R(x, y) * Phi(x, y)));
                    break;
                case 3:
                    f.ProjectField(((x, y) => R(x, y) * R(x, y) * R(x, y) + 3.2 * R(x, y) * Phi(x, y) * Phi(x, y) - 2.4 * Phi(x, y) * Phi(x, y) * Phi(x, y)));
                    break;
                default:
                    throw new NotImplementedException();
            }
        }

        /// <summary>
        /// spiral r = R0 + c·φ; species B inside (r &lt; R0 + c·φ);
        /// R0 + c·φ - r is linear in r and φ, i.e. exactly representable by the level set of degree 2
        /// </summary>
        protected override ScalarFunction LevelSetFunction => ((_2D)((x, y) => R0 + c * Phi(x, y) - R(x, y))).Vectorize();

        /// <summary>
        /// area between <see cref="rIn"/> and the spiral:
        /// ∫ ((R0 + c·φ)² - rIn²)/2 dφ over [0, Δφ] = (R1³ - R0³)/(6c) - rIn²·Δφ/2, with R1 = R0 + c·Δφ
        /// </summary>
        protected override double ExactVolumeSpeciesB {
            get {
                return (R1 * R1 * R1 - R0 * R0 * R0) / (6.0 * c) - 0.5 * rIn * rIn * DeltaPhi;
            }
        }

        /// <summary>
        /// polar cells are nonlinear cells, which require Saye cut-cell quadrature
        /// </summary>
        protected override CutCellQuadratureMethod TrackerQuadratureMethod => CutCellQuadratureMethod.Saye;
    }
}
