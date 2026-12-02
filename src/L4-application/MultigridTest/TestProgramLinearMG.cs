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
using BoSSS.Solution.Utils;

namespace BoSSS.Application.MultigridTest {

    /// <summary>
    /// Multigrid tests (see <see cref="TestProgramBaseMG"/>) on a Cartesian grid with 16 x 16 cells on [-1.5, 1.5]²;
    /// test fields: polynomials in x and y; XDG tests: circle with radius 0.8 around the origin (species B inside).
    /// </summary>
    [TestFixture]
    class TestProgramLinearMG : TestProgramBaseMG {

        /// <summary>
        /// Cartesian grid with 16 x 16 cells on [-1.5, 1.5]²
        /// </summary>
        protected override GridData CreateGrid() {
            //GridCommons grd = Grid2D.Cartesian2DGrid(RandomSpacing(), RandomSpacing());
            //grid = new GridData(Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-7, 7, 8), GenericBlas.Linspace(-1, 1, 2)));
            //grid = new GridData(Grid2D.Cartesian2DGrid(new double[] { -6, -4, -2, 2, 4, 6 }, GenericBlas.Linspace(-1, 1, 2)));
            //if (curved)
            //{
            //    grid = Grid2D.CurvedSquareGrid(GenericBlas.Linspace(1, 2, 5), GenericBlas.Linspace(0, 1, 17), CellType.Square_9, true).GridData;
            //}
            //else
            //{
            //    grid = (Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1.5, 1.5, 17), GenericBlas.Linspace(-1.5, 1.5, 17))).GridData;
            //}
            return (Grid2D.Cartesian2DGrid(GenericBlas.Linspace(-1.5, 1.5, 17), GenericBlas.Linspace(-1.5, 1.5, 17))).GridData;
        }

        /// <summary>
        /// polynomials in x and y
        /// </summary>
        protected override void SetTestValue(ConventionalDGField f) {
            switch (f.Basis.Degree) {

                case 0:
                    f.ProjectField(((x, y) => 1.0));
                    break;
                case 1:
                    f.ProjectField(((x, y) => 1.0 + x - y));
                    break;
                case 2:
                    f.ProjectField(((x, y) => 1.0 + x - y + x * y));
                    break;
                case 3:
                    f.ProjectField(((x, y) => x * x * x + 3.2 * x * y * y - 2.4 * y * y * y));
                    break;
                default:
                    throw new NotImplementedException();
            }
        }

        /// <summary>
        /// circle with radius 0.8 around the origin; species B inside
        /// </summary>
        protected override ScalarFunction LevelSetFunction => ((_2D)((x, y) => 0.8 * 0.8 - x * x - y * y)).Vectorize();

        /// <summary>
        /// area of the circle with radius 0.8
        /// </summary>
        protected override double ExactVolumeSpeciesB => Math.Pow(0.8, 2) * Math.PI;
    }
}
