using System;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Solution;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Entry point for running the tests without the test runner, e.g. for debugging.
    /// </summary>
    public static class CurvedElementTestsMain {

        static void Main(string[] args) {
            BoSSS.Solution.Application.InitMPI(args);

            // call the test(s) you want to debug here:
            foreach(CellType cellType in new[] { CellType.Square_16, CellType.Square_Polar }) {
                foreach(int resolution in new[] { 1, 2 }) {
                    for(int degree = 1; degree <= 3; degree++) {
                        TaylorCouetteTests.SteadyStokesOnPeriodicWedge(degree, resolution, cellType);
                        TaylorCouetteTests.SteadyNavierStokesOnPeriodicWedge(degree, resolution, cellType);
                    }
                }
            }
            foreach(CellType cellType in new[] { CellType.Cube_64, CellType.Cube_Polar }) {
                for(int degree = 1; degree <= 2; degree++) {
                    TaylorCouetteTests.SteadyStokesOnPeriodicCylinderWedge(degree, cellType);
                    TaylorCouetteTests.SteadyNavierStokesOnPeriodicCylinderWedge(degree, cellType);
                }
            }

            BoSSS.Solution.Application.FinalizeMPI();
        }
    }
}
