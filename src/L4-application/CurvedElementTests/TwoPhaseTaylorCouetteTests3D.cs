using BoSSS.Foundation.Grid.RefElements;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// 3D tests of <see cref="TwoPhaseTaylorCouetteTests"/>: two-phase Stokes flow on the cylinder wedge (exact polar and
    /// tricubic cells) and in the channel (Cartesian cells), periodic in phi resp. y and in z, with the interface
    /// <see cref="PerturbedInterface"/> (including the perturbation in z); grids see <see cref="CreateGrid"/>.
    /// Only in Release, as the other 3D tests.
    /// </summary>
    public static partial class TwoPhaseTaylorCouetteTests {

        /// <summary>
        /// Steady two-phase Stokes flow in 3D, with and without cell agglomeration, on exact polar, tricubic and Cartesian cells:
        /// convergence study over the resolutions 1, 2 and 3, see <see cref="SteadyConvergenceStudy"/>.
        /// In the channel, the exact solution is in the discrete space, i.e. the errors are only round-off and quadrature errors, without convergence.
        /// </summary>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
        /// <param name="degree">DG degree of the velocity</param>
        /// <param name="agglomerationThreshold">0.1: default; 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
#if !DEBUG
        [Test]
#endif
        public static void SteadyTwoPhaseStokes3D([Values(CellType.Cube_Polar, CellType.Cube_64, CellType.Cube_Linear)] CellType cellType,
            [Values(1, 2)] int degree, [Values(0.1, 0.0)] double agglomerationThreshold) {
            SteadyConvergenceStudy(cellType, degree, agglomerationThreshold, convection: false);
        }

        /// <summary>
        /// Transient two-phase Stokes flow in 3D, with the interface moving with the flow, with and without cell agglomeration,
        /// on exact polar, tricubic and Cartesian cells: condition number and compute time of each time step, see <see cref="TransientTwoPhase"/>
        /// and <see cref="TransientControl"/> (degree 2, resolution 1, 12 time steps of 0.05).
        /// </summary>
        /// <param name="cellType">cell type, see <see cref="BuildControl"/></param>
        /// <param name="agglomerationThreshold">0.1: default; 0.0: (almost) no agglomeration, see <see cref="BuildControl"/></param>
#if !DEBUG
        [Test]
#endif
        public static void TransientTwoPhaseStokes3D([Values(CellType.Cube_Polar, CellType.Cube_64, CellType.Cube_Linear)] CellType cellType,
            [Values(0.1, 0.0)] double agglomerationThreshold) {
            TransientTwoPhase(cellType, agglomerationThreshold);
        }
    }
}
