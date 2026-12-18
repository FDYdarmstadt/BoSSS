// What is tested: the 3D cases of TwoPhaseTaylorCouetteTests (Cube_Polar, Cube_64; Release only), with the same checks: steady
// (degree 2, resolutions 1 and 2) and transient (degree 2, resolution 1, after each of 12 time steps), with cell agglomeration.
using BoSSS.Foundation.Grid.RefElements;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// 3D tests of <see cref="TwoPhaseTaylorCouetteTests"/>: two-phase Stokes flow on the cylinder wedge (exact polar and tricubic cells),
    /// periodic in phi and z, with the interface <see cref="PerturbedInterface"/> (including the perturbation in z); grids see
    /// <see cref="CreateGrid"/>. Only in Release, as the other 3D tests.
    /// </summary>
    public static partial class TwoPhaseTaylorCouetteTests {

        /// <summary>
        /// Steady two-phase Stokes flow in 3D, with cell agglomeration, on exact polar and tricubic cells: degree 2, resolutions 1 and 2
        /// (runtime), see <see cref="SteadyConvergenceStudy"/>. Degree 1 is not tested in 3D: with two resolutions, the velocity converges
        /// with 1.43, i.e. still in the pre-asymptotic range.
        /// </summary>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
#if !DEBUG
        [Test]
#endif
        public static void SteadyTwoPhaseStokes3D([Values(CellType.Cube_Polar, CellType.Cube_64)] CellType cellType) {
            SteadyConvergenceStudy(cellType, 2, new[] { 1, 2 });
        }

        /// <summary>
        /// Transient two-phase Stokes flow in 3D, with the interface moving with the flow, with cell agglomeration, on exact polar and
        /// tricubic cells: degree 2, resolution 1, 12 time steps of 0.05, errors checked after each time step,
        /// see <see cref="TransientTwoPhase"/> and <see cref="TransientControl"/>.
        /// </summary>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
#if !DEBUG
        [Test]
#endif
        public static void TransientTwoPhaseStokes3D([Values(CellType.Cube_Polar, CellType.Cube_64)] CellType cellType) {
            TransientTwoPhase(cellType);
        }
    }
}
