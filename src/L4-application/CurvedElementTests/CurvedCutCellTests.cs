using System;
using System.Collections.Generic;
using System.Linq;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Quadrature;
using BoSSS.Foundation.XDG;
using ilPSP;
using ilPSP.Utils;
using MPI.Wrappers;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Cut-cell (XDG) quadrature on nonlinear cells, on the grids of <see cref="CurvedWedgeHelpers.CreateGrid"/> and <see cref="CurvedWedgeHelpers.CreateGrid3D"/>:
    /// integrals over both phases, over the interface and the lengths (areas in 3D) of the edges in both phases,
    /// for circular and cylindrical interfaces where these are known exactly.
    /// </summary>
    [TestFixture]
    public static class CurvedCutCellTests {

        [OneTimeSetUp]
        public static void SetUp() {
            BoSSS.Solution.Application.InitMPI();
        }

        /// <summary>
        /// Integrals of 1, x and x^2 over both phases and the interface, and the edge lengths in both phases, against the exact values:
        /// - concentric circle on the periodic wedge (level-set degree 2 and 3), where the interface is a line of constant reference coordinate in every cut cell;
        /// - off-center circle on the full ring (level-set degree 4 and 5), where the interface is curved in reference coordinates.
        /// Each for two grid resolutions; all cases in one test, since every single case runs in well below a second.
        /// </summary>
        [Test]
        public static void CutCellQuadratureOnCurvedGrids() {
            var failures = new List<string>();
            foreach(int resolution in new[] { 1, 2 }) {
                foreach(int levelSetDegree in new[] { 2, 3 })
                    RunCase(ConcentricCircleOnWedge(resolution), levelSetDegree, failures);

                // degree >= 4 is required to represent the level set (almost) exactly in reference coordinates:
                // on the bicubic cells, x(ξ) is of degree 3 in each direction, so the term -2*c_x*x(ξ) is of total degree 4;
                // with a lower degree, the projection error of the level set would dominate the error of the quadrature
                foreach(int levelSetDegree in new[] { 4, 5 })
                    RunCase(OffCenterCircleOnRing(resolution), levelSetDegree, failures);
            }

            Assert.IsEmpty(failures, string.Join(System.Environment.NewLine, failures));
        }

        /// <summary>
        /// 3D version of <see cref="CutCellQuadratureOnCurvedGrids"/>, on the cylinder wedge of <see cref="CurvedWedgeHelpers.CreateGrid3D"/>
        /// (here, the edges are the faces of the cells, i.e. their areas are checked):
        /// concentric cylinder (level-set degree 2), where the interface is a surface of constant reference coordinate in every cut cell,
        /// for two grid resolutions; only in Release, since the 3D Saye rules are expensive.
        /// </summary>
#if !DEBUG
        [Test]
#endif
        public static void CutCellQuadratureOnCurvedGrids3D() {
            var failures = new List<string>();
            foreach(int resolution in new[] { 1, 2 })
                RunCase(ConcentricCylinderOnWedge3D(resolution), 2, failures);

            Assert.IsEmpty(failures, string.Join(System.Environment.NewLine, failures));
        }

        /// <summary>
        /// integrands, as functions of the physical coordinates (x, y, z), z = 0 in 2D;
        /// the non-constant ones also check the positions of the quadrature nodes, not only the sum of the weights
        /// </summary>
        static readonly (string Name, Func<double, double, double, double> f)[] Integrands = new (string, Func<double, double, double, double>)[] {
            ("1", (x, y, z) => 1.0),
            ("x", (x, y, z) => x),
            ("x^2", (x, y, z) => x * x)
        };

        /// <summary>
        /// a test case: grid, level set and exact values; phase A is where the level set is negative, phase B where it is positive
        /// </summary>
        class CutCellCase {
            public string Name;
            public GridCommons Grid;
            /// <summary> level set as function of (x, y, z), z = 0 in 2D </summary>
            public Func<double, double, double, double> LevelSet;

            /// <summary> exact integrals over phase A, for each of the <see cref="Integrands"/> </summary>
            public double[] VolumeA;
            /// <summary> exact integrals over phase B, for each of the <see cref="Integrands"/> </summary>
            public double[] VolumeB;
            /// <summary> exact integrals over the interface, for each of the <see cref="Integrands"/> </summary>
            public double[] Interface;

            /// <summary> exact total length (area in 3D) of the edges in phase A </summary>
            public double EdgesA;
            /// <summary> exact total length (area in 3D) of the edges in phase B </summary>
            public double EdgesB;
        }

        // annulus of the grids of CurvedWedgeHelpers.CreateGrid
        const double r_i = 1.0, r_o = 2.0;

        /// <summary>
        /// rotationally periodic wedge, 0 &lt;= φ &lt;= θ, with the concentric circle r = R as interface (phase A: r &lt; R)
        /// </summary>
        static CutCellCase ConcentricCircleOnWedge(int resolution) {
            double Theta = 2.0 * Math.PI * 0.187; // must match CurvedWedgeHelpers.CreateGrid
            const double R = 1.4; // not a grid node for resolution 1 and 2
            double cos2 = Theta / 2 + Math.Sin(2 * Theta) / 4; // integral of cos(φ)^2 over [0, θ]

            // the radial edges lie on 10*resolution lines (the periodic ones counted once), the arcs at the radial grid nodes
            double[] rNodes = GenericBlas.Linspace(r_i, r_o, 4 * resolution + 1);
            int NoOfRadialLines = 10 * resolution;

            return new CutCellCase() {
                Name = $"concentric circle on periodic wedge, resolution {resolution}",
                Grid = CurvedWedgeHelpers.CreateGrid(resolution),
                LevelSet = (x, y, z) => x * x + y * y - R * R,
                VolumeA = new[] {
                    0.5 * Theta * (R * R - r_i * r_i),
                    (Math.Pow(R, 3) - Math.Pow(r_i, 3)) / 3 * Math.Sin(Theta),
                    (Math.Pow(R, 4) - Math.Pow(r_i, 4)) / 4 * cos2 },
                VolumeB = new[] {
                    0.5 * Theta * (r_o * r_o - R * R),
                    (Math.Pow(r_o, 3) - Math.Pow(R, 3)) / 3 * Math.Sin(Theta),
                    (Math.Pow(r_o, 4) - Math.Pow(R, 4)) / 4 * cos2 },
                Interface = new[] {
                    Theta * R,
                    R * R * Math.Sin(Theta),
                    Math.Pow(R, 3) * cos2 },
                EdgesA = NoOfRadialLines * (R - r_i) + Theta * rNodes.Where(r => r < R).Sum(),
                EdgesB = NoOfRadialLines * (r_o - R) + Theta * rNodes.Where(r => r > R).Sum()
            };
        }

        /// <summary>
        /// full ring, with an off-center circle as interface which lies entirely inside the annulus (phase A: inside the circle)
        /// </summary>
        static CutCellCase OffCenterCircleOnRing(int resolution) {
            const double rho = 0.3;
            double cx = 1.5 * Math.Cos(0.3), cy = 1.5 * Math.Sin(0.3); // not aligned with the grid lines for resolution 1 and 2
            double c2 = cx * cx + cy * cy;

            // edges in phase A: the parts of the radial lines and of the arcs at the radial grid nodes inside the circle
            double[] rNodes = GenericBlas.Linspace(r_i, r_o, 4 * resolution + 1);
            int NoOfRadialLines = 54 * resolution; // must match CurvedWedgeHelpers.CreateGrid
            double edgesTotal = NoOfRadialLines * (r_o - r_i) + rNodes.Sum(r => 2 * Math.PI * r);
            double edgesA = 0;
            for(int k = 0; k < NoOfRadialLines; k++) {
                // ray r*(cos φ, sin φ) inside the circle for r in [b - sqrt(disc), b + sqrt(disc)]
                double phi = 2 * Math.PI * k / NoOfRadialLines;
                double b = cx * Math.Cos(phi) + cy * Math.Sin(phi);
                double disc = rho * rho - (c2 - b * b);
                if(b > 0 && disc > 0)
                    edgesA += Math.Max(0, Math.Min(r_o, b + Math.Sqrt(disc)) - Math.Max(r_i, b - Math.Sqrt(disc)));
            }
            foreach(double r in rNodes) {
                // circle of radius r inside the interface circle where cos(φ - φ_c) > kappa
                double kappa = (r * r + c2 - rho * rho) / (2 * r * Math.Sqrt(c2));
                if(kappa < 1)
                    edgesA += 2 * r * Math.Acos(Math.Max(kappa, -1));
            }

            double x2A = Math.PI * rho * rho * cx * cx + Math.PI * Math.Pow(rho, 4) / 4; // integral of x^2 over the disk

            return new CutCellCase() {
                Name = $"off-center circle on full ring, resolution {resolution}",
                Grid = CurvedWedgeHelpers.CreateGrid(resolution, fullRing: true),
                LevelSet = (x, y, z) => (x - cx) * (x - cx) + (y - cy) * (y - cy) - rho * rho,
                VolumeA = new[] {
                    Math.PI * rho * rho,
                    Math.PI * rho * rho * cx,
                    x2A },
                VolumeB = new[] {
                    Math.PI * (r_o * r_o - r_i * r_i) - Math.PI * rho * rho,
                    0.0 - Math.PI * rho * rho * cx,
                    Math.PI * (Math.Pow(r_o, 4) - Math.Pow(r_i, 4)) / 4 - x2A },
                Interface = new[] {
                    2 * Math.PI * rho,
                    2 * Math.PI * rho * cx,
                    2 * Math.PI * rho * cx * cx + Math.PI * Math.Pow(rho, 3) },
                EdgesA = edgesA,
                EdgesB = edgesTotal - edgesA
            };
        }

        // height of the cylinder wedge of CurvedWedgeHelpers.CreateGrid3D (periodic in z); same angle as the 2D wedge
        const double Lz = 1.0;

        /// <summary>
        /// cylinder wedge (rotationally periodic, periodic in z), with the concentric cylinder r = R as interface (phase A: r &lt; R):
        /// all values are those of <see cref="ConcentricCircleOnWedge"/> times the height; the faces additionally contain the
        /// cross sections z = const (4*resolution, the periodic ones counted once), each with the area of the 2D phase
        /// </summary>
        static CutCellCase ConcentricCylinderOnWedge3D(int resolution) {
            CutCellCase c2D = ConcentricCircleOnWedge(resolution); // only for the exact values
            int NoOfZFaces = 4 * resolution;
            const double R = 1.4; // must match ConcentricCircleOnWedge

            return new CutCellCase() {
                Name = $"concentric cylinder on periodic cylinder wedge, resolution {resolution}",
                Grid = CurvedWedgeHelpers.CreateGrid3D(resolution),
                LevelSet = (x, y, z) => x * x + y * y - R * R,
                VolumeA = c2D.VolumeA.Select(v => v * Lz).ToArray(),
                VolumeB = c2D.VolumeB.Select(v => v * Lz).ToArray(),
                Interface = c2D.Interface.Select(v => v * Lz).ToArray(),
                EdgesA = c2D.EdgesA * Lz + NoOfZFaces * c2D.VolumeA[0],
                EdgesB = c2D.EdgesB * Lz + NoOfZFaces * c2D.VolumeB[0]
            };
        }


        /// <summary>
        /// computes all integrals of one test case with the cut-cell quadrature, prints them and compares them against
        /// - the exact values (relative error) and
        /// - the integrals over the whole grid without the level set (phase A + phase B, relative to |A| + |B|);
        /// deviations are added to <paramref name="failures"/>
        /// </summary>
        static void RunCase(CutCellCase c, int levelSetDegree, List<string> failures) {
            const int quadOrder = 12;
            const double TolConsistency = 1.0e-10;
            const double TolExact = 1.0e-6;

            GridData gdat = c.Grid.GridData;
            int D = gdat.SpatialDimension;

            var Phi = new LevelSet(new Basis(gdat, levelSetDegree), "Phi");
            Phi.ProjectField(delegate (MultidimensionalArray X, MultidimensionalArray U) {
                int K = X.GetLength(0);
                for(int k = 0; k < K; k++)
                    U[k] = c.LevelSet(X[k, 0], X[k, 1], D > 2 ? X[k, 2] : 0.0);
            });

            var lsTrk = new LevelSetTracker(gdat, CutCellQuadratureMethod.Saye, 1, new[] { "A", "B" }, Phi);
            lsTrk.UpdateTracker(0.0);

            SpeciesId spA = lsTrk.GetSpeciesId("A");
            SpeciesId spB = lsTrk.GetSpeciesId("B");
            XQuadSchemeHelper schemes = lsTrk.GetXDGSpaceMetrics(new[] { spA, spB }, quadOrder).XQuadSchemeHelper;

            string caseName = $"{c.Name}, level-set degree {levelSetDegree}";
            Console.WriteLine(caseName + ":");

            void Check(string what, double val, double reference, double err, double tol) {
                Console.WriteLine($"  {what,-34} {val,22:0.##############e+00}  ref. {reference,22:0.##############e+00}  rel. err. {err:0.##e+00}");
                if(!(err < tol))
                    failures.Add($"{caseName}: {what}: relative error {err:0.##e+00} exceeds {tol:0.##e+00}");
            }
            void CheckExact(string what, double val, double exact) {
                Check(what, val, exact, Math.Abs(val - exact) / Math.Abs(exact), TolExact);
            }
            void CheckSum(string what, double valA, double valB, double total) {
                Check(what, valA + valB, total, Math.Abs(valA + valB - total) / (Math.Abs(valA) + Math.Abs(valB)), TolConsistency);
            }

            for(int i = 0; i < Integrands.Length; i++) {
                var (name, f) = Integrands[i];

                double volA = CellIntegral(gdat, schemes.GetVolumeQuadScheme(spA), quadOrder, f);
                double volB = CellIntegral(gdat, schemes.GetVolumeQuadScheme(spB), quadOrder, f);
                double volTotal = CellIntegral(gdat, new CellQuadratureScheme(true, CellMask.GetFullMask(gdat, MaskType.Geometrical)), quadOrder, f);
                double surf = CellIntegral(gdat, schemes.GetLevelSetQuadScheme(0, lsTrk.Regions.GetCutCellMask()), quadOrder, f);
                double edgA = EdgeIntegral(gdat, schemes.GetEdgeQuadScheme(spA), quadOrder, f);
                double edgB = EdgeIntegral(gdat, schemes.GetEdgeQuadScheme(spB), quadOrder, f);
                double edgTotal = EdgeIntegral(gdat, new EdgeQuadratureScheme(true, EdgeMask.GetFullMask(gdat, MaskType.Geometrical)), quadOrder, f);

                CheckExact($"phase A, integrand {name}", volA, c.VolumeA[i]);
                CheckExact($"phase B, integrand {name}", volB, c.VolumeB[i]);
                CheckExact($"interface, integrand {name}", surf, c.Interface[i]);
                if(i == 0) {
                    CheckExact($"edges A, integrand {name}", edgA, c.EdgesA);
                    CheckExact($"edges B, integrand {name}", edgB, c.EdgesB);
                }
                CheckSum($"A+B vs. grid, integrand {name}", volA, volB, volTotal);
                CheckSum($"edges A+B vs. grid, integrand {name}", edgA, edgB, edgTotal);
            }
        }

        /// <summary>
        /// integral of <paramref name="f"/> over the domain of <paramref name="scheme"/>, summed over all processes
        /// </summary>
        static double CellIntegral(GridData gdat, CellQuadratureScheme scheme, int quadOrder, Func<double, double, double, double> f) {
            int D = gdat.SpatialDimension;
            double acc = 0.0;
            CellQuadrature.GetQuadrature(new int[] { 1 }, gdat,
                scheme.Compile(gdat, quadOrder),
                delegate (int i0, int Length, QuadRule QR, MultidimensionalArray EvalResult) {
                    int K = QR.NoOfNodes;
                    var X = MultidimensionalArray.Create(Length, K, D);
                    gdat.TransformLocal2Global(QR.Nodes, i0, Length, X);
                    for(int i = 0; i < Length; i++) {
                        for(int k = 0; k < K; k++)
                            EvalResult[i, k, 0] = f(X[i, k, 0], X[i, k, 1], D > 2 ? X[i, k, 2] : 0.0);
                    }
                },
                delegate (int i0, int Length, MultidimensionalArray ResultsOfIntegration) {
                    for(int i = 0; i < Length; i++)
                        acc += ResultsOfIntegration[i, 0];
                }).Execute();
            return acc.MPISum();
        }

        /// <summary>
        /// integral of <paramref name="f"/> over the domain of <paramref name="scheme"/>, summed over all processes (inter-process edges counted once);
        /// the physical coordinates of the nodes are taken from the cell on side 0 of the edge (for periodic edges, the coordinates on this side)
        /// </summary>
        static double EdgeIntegral(GridData gdat, EdgeQuadratureScheme scheme, int quadOrder, Func<double, double, double, double> f) {
            int D = gdat.SpatialDimension;
            int[,] CellIndices = gdat.iGeomEdges.CellIndices;
            int[,] E2C = gdat.iGeomEdges.Edge2CellTrafoIndex;
            double acc = 0.0;
            EdgeQuadrature.GetQuadrature(new int[] { 1 }, gdat,
                scheme.Compile(gdat, quadOrder),
                delegate (int i0, int Length, QuadRule QR, MultidimensionalArray EvalResult) {
                    int K = QR.NoOfNodes;
                    var X = MultidimensionalArray.Create(1, K, D);
                    for(int i = 0; i < Length; i++) {
                        int iEdge = i0 + i;
                        NodeSet volNodes = QR.Nodes.GetVolumeNodeSet(gdat, E2C[iEdge, 0], false);
                        gdat.TransformLocal2Global(volNodes, CellIndices[iEdge, 0], 1, X);
                        for(int k = 0; k < K; k++)
                            EvalResult[i, k, 0] = f(X[0, k, 0], X[0, k, 1], D > 2 ? X[0, k, 2] : 0.0);
                    }
                },
                delegate (int i0, int Length, MultidimensionalArray ResultsOfIntegration) {
                    for(int i = 0; i < Length; i++) {
                        if(CountEdge(gdat, i0 + i))
                            acc += ResultsOfIntegration[i, 0];
                    }
                }).Execute();
            return acc.MPISum();
        }

        /// <summary>
        /// same convention as in <see cref="CurvedWedgeHelpers.VelocityJumps"/>: an inter-process edge is counted only on one process
        /// </summary>
        static bool CountEdge(GridData gdat, int iEdge) {
            int[,] CellIndices = gdat.iGeomEdges.CellIndices;
            int Jup = gdat.iGeomCells.NoOfLocalUpdatedCells;
            int jCell1 = CellIndices[iEdge, 1];
            if(jCell1 < Jup)
                return true;
            long Gidx0 = gdat.GetLogicalCellIndex(CellIndices[iEdge, 0]) + gdat.CellPartitioning.i0;
            long Gidx1 = gdat.iParallel.GlobalIndicesExternalCells[gdat.GetLogicalCellIndex(jCell1) - Jup];
            return Gidx0 < Gidx1;
        }
    }
}
