using System;
using System.Linq;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Foundation.Quadrature;
using BoSSS.Foundation.XDG;
using ilPSP;
using ilPSP.Utils;
using MPI.Wrappers;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Cut-cell (XDG) quadrature on nonlinear cells, on the grids of <see cref="CurvedWedgeHelpers.CreateGrid"/> and
    /// <see cref="CurvedWedgeHelpers.CreateGrid3D"/>: integrals over both phases and over the interface, and the lengths (areas in 3D)
    /// of the edges in both phases, for circular and cylindrical interfaces where these are known exactly.
    /// </summary>
    [TestFixture]
    public static class CurvedCutCellTests {

        [OneTimeSetUp]
        public static void SetUp() {
            BoSSS.Solution.Application.InitMPI();
        }

        /// <summary>
        /// 2D, on bicubic (<see cref="CellType.Square_16"/>) and on exact polar (<see cref="CellType.Square_Polar"/>) cells,
        /// for grid resolution 1 and 2:
        /// - concentric circle on the periodic wedge, level-set degree 2 and 3
        /// - off-center circle on the full ring, level-set degree 4 and 5
        /// </summary>
        [Test]
        public static void CutCellQuadratureOnCurvedGrids() {
            Assert.Multiple(delegate () {
                foreach(CellType cellType in new[] { CellType.Square_16, CellType.Square_Polar }) {
                    foreach(int resolution in new[] { 1, 2 }) {
                        CheckCutCellQuadrature(ConcentricCircleOnWedge(resolution, cellType), levelSetDegree: 2);
                        CheckCutCellQuadrature(ConcentricCircleOnWedge(resolution, cellType), levelSetDegree: 3);

                        // in reference coordinates, the level set is of degree 6 on Square_16 and no polynomial on polar cells;
                        // degree >= 4 is required to represent it almost exactly
                        CheckCutCellQuadrature(OffCenterCircleOnRing(resolution, cellType), levelSetDegree: 4);
                        CheckCutCellQuadrature(OffCenterCircleOnRing(resolution, cellType), levelSetDegree: 5);
                    }
                }
            });
        }

        /// <summary>
        /// 3D version of <see cref="CutCellQuadratureOnCurvedGrids"/>, on tricubic (<see cref="CellType.Cube_64"/>) and on exact polar
        /// (<see cref="CellType.Cube_Polar"/>) cells, for grid resolution 1 and 2
        /// </summary>
#if !DEBUG
        [Test]
#endif
        public static void CutCellQuadratureOnCurvedGrids3D() {
            Assert.Multiple(delegate () {
                foreach(CellType cellType in new[] { CellType.Cube_64, CellType.Cube_Polar }) {
                    foreach(int resolution in new[] { 1, 2 })
                        CheckCutCellQuadrature(ConcentricCylinderOnWedge3D(resolution, cellType), levelSetDegree: 2);
                }
            });
        }


        // ==================================================================================================================
        // Checks
        // ==================================================================================================================

        /// <summary>
        /// quadrature order of all integrals
        /// </summary>
        const int QuadOrder = 12;

        /// <summary>
        /// tolerance for the relative error against the exact values, on polynomial cells (whose geometry deviates by about 1e-7)
        /// and for level sets which are not represented exactly (the off-center circle)
        /// </summary>
        const double TolExact = 1.0e-6;

        /// <summary>
        /// tolerance for the relative error against the exact values on polar cells with a concentric interface:
        /// both the cells and the level set (degree 2 in the reference coordinates) are exact, i.e. only roundoff remains
        /// </summary>
        const double TolExactPolar = 1.0e-12;

        /// <summary>
        /// tolerance for phase A + phase B against the whole grid, which must agree up to roundoff
        /// </summary>
        const double TolConsistency = 1.0e-10;

        /// <summary>
        /// Integrands, as functions of the physical coordinates (x, y, z), z = 0 in 2D
        /// </summary>
        static readonly (string Name, Func<double, double, double, double> f)[] Integrands = new (string, Func<double, double, double, double>)[] {
            ("1", (x, y, z) => 1.0),
            ("x", (x, y, z) => x),
            ("x^2", (x, y, z) => x * x)
        };

        /// <summary>
        /// Computes all integrals of one test case with the cut-cell quadrature (Saye), prints them and checks them
        /// - against the exact values of <paramref name="c"/> (relative error, tolerance <see cref="CutCellCase.Tolerance"/>) and
        /// - phase A + phase B against the integral over the whole grid without the level set (<see cref="TolConsistency"/>).
        /// </summary>
        /// <param name="c">grid, level set and exact values</param>
        /// <param name="levelSetDegree">DG degree of the level set</param>
        static void CheckCutCellQuadrature(CutCellCase c, int levelSetDegree) {
            // project level set on DG field and create level set tracker and compute regions
            GridData gdat = c.Grid.GridData;
            LevelSetTracker lsTrk = CreateTracker(gdat, c.LevelSet, levelSetDegree);
            SpeciesId spA = lsTrk.GetSpeciesId("A");
            SpeciesId spB = lsTrk.GetSpeciesId("B");
            XQuadSchemeHelper schemes = lsTrk.GetXDGSpaceMetrics(new[] { spA, spB }, QuadOrder).XQuadSchemeHelper;

            string caseName = $"{c.Name}, level-set degree {levelSetDegree}";
            Console.WriteLine(caseName + ":");

            // cells of phase A and B, the interface, edges of phase A and B, and the whole grid without the level set
            CellQuadratureScheme cellsA = schemes.GetVolumeQuadScheme(spA);
            CellQuadratureScheme cellsB = schemes.GetVolumeQuadScheme(spB);
            CellQuadratureScheme cellsGrid = new CellQuadratureScheme(true, CellMask.GetFullMask(gdat, MaskType.Geometrical));
            CellQuadratureScheme surface = schemes.GetLevelSetQuadScheme(0, lsTrk.Regions.GetCutCellMask());
            EdgeQuadratureScheme edgesA = schemes.GetEdgeQuadScheme(spA);
            EdgeQuadratureScheme edgesB = schemes.GetEdgeQuadScheme(spB);
            EdgeQuadratureScheme edgesGrid = new EdgeQuadratureScheme(true, EdgeMask.GetFullMask(gdat, MaskType.Geometrical));

            for(int i = 0; i < Integrands.Length; i++) {
                var (name, f) = Integrands[i];

                double volA = CellIntegral(gdat, cellsA, f);
                double volB = CellIntegral(gdat, cellsB, f);
                double volTotal = CellIntegral(gdat, cellsGrid, f);
                double surf = CellIntegral(gdat, surface, f);
                double edgA = EdgeIntegral(gdat, edgesA, f);
                double edgB = EdgeIntegral(gdat, edgesB, f);
                double edgTotal = EdgeIntegral(gdat, edgesGrid, f);

                CheckExact(caseName, $"phase A, integrand {name}", volA, c.VolumeA[i], c.Tolerance);
                CheckExact(caseName, $"phase B, integrand {name}", volB, c.VolumeB[i], c.Tolerance);
                CheckExact(caseName, $"interface, integrand {name}", surf, c.Interface[i], c.Tolerance);
                if(i == 0) {
                    // the exact edge integrals are only known for the integrand 1, i.e. the lengths (areas in 3D) of the edges
                    CheckExact(caseName, $"edges A, integrand {name}", edgA, c.EdgesA, c.Tolerance);
                    CheckExact(caseName, $"edges B, integrand {name}", edgB, c.EdgesB, c.Tolerance);
                }
                CheckSum(caseName, $"A+B vs. grid, integrand {name}", volA, volB, volTotal);
                CheckSum(caseName, $"edges A+B vs. grid, integrand {name}", edgA, edgB, edgTotal);
            }
        }

        /// <summary>
        /// Projects the level set onto a DG field of degree <paramref name="levelSetDegree"/> and creates the level-set tracker
        /// (Saye quadrature, near-region width 1); species A where the level set is negative, B where it is positive.
        /// </summary>
        static LevelSetTracker CreateTracker(GridData gdat, Func<double, double, double, double> levelSet, int levelSetDegree) {
            int D = gdat.SpatialDimension;

            var Phi = new LevelSet(new Basis(gdat, levelSetDegree), "Phi");
            Phi.ProjectField(delegate (MultidimensionalArray X, MultidimensionalArray U) {
                int K = X.GetLength(0);
                for(int k = 0; k < K; k++)
                    U[k] = levelSet(X[k, 0], X[k, 1], D > 2 ? X[k, 2] : 0.0);
            });

            var lsTrk = new LevelSetTracker(gdat, CutCellQuadratureMethod.Saye, 1, new[] { "A", "B" }, Phi);
            lsTrk.UpdateTracker(0.0);
            return lsTrk;
        }

        /// <summary>
        /// Check against an exact value: relative error |value - exact| / |exact|, with tolerance <paramref name="tol"/>.
        /// </summary>
        static void CheckExact(string caseName, string what, double value, double exact, double tol) {
            double relErr = Math.Abs(value - exact) / Math.Abs(exact);
            CheckRelativeError(caseName, what, value, exact, relErr, tol);
        }

        /// <summary>
        /// Check of phase A + phase B against the whole grid: error relative to |A| + |B|,
        /// since the total can be zero (e.g. the integral of x over the full ring).
        /// </summary>
        static void CheckSum(string caseName, string what, double valueA, double valueB, double total) {
            double relErr = Math.Abs(valueA + valueB - total) / (Math.Abs(valueA) + Math.Abs(valueB));
            CheckRelativeError(caseName, what, valueA + valueB, total, relErr, TolConsistency);
        }

        /// <summary>
        /// Prints one value and fails if its relative error is not below <paramref name="tol"/> (in particular, if it is NaN).
        /// </summary>
        static void CheckRelativeError(string caseName, string what, double value, double reference, double relErr, double tol) {
            Console.WriteLine($"  {what,-34} {value,22:0.##############e+00}  ref. {reference,22:0.##############e+00}  rel. err. {relErr:0.##e+00}");
            Assert.IsTrue(relErr < tol, $"{caseName}: {what}: relative error {relErr:0.##e+00} exceeds {tol:0.##e+00}");
        }


        // ==================================================================================================================
        // Test cases: grids, level sets and exact values
        // ==================================================================================================================

        /// <summary>
        /// A test case: grid, level set and exact values; phase A is where the level set is negative, phase B where it is positive.
        /// The exact integrals are given for each of the <see cref="Integrands"/>, i.e. in the order 1, x, x^2.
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

            /// <summary> tolerance for the relative error against the exact values </summary>
            public double Tolerance = TolExact;
        }

        // geometry of the grids of CurvedWedgeHelpers.CreateGrid and CurvedWedgeHelpers.CreateGrid3D; must match
        const double r_i = 1.0, r_o = 2.0;                   // inner and outer radius
        static readonly double Theta = 2.0 * Math.PI * 0.187; // angle of the wedge
        const double Lz = 1.0;                               // height of the cylinder wedge (periodic in z)

        /// <summary>
        /// radius of the concentric interface; not a grid node for resolution 1 and 2
        /// </summary>
        const double R = 1.4;

        /// <summary>
        /// radial grid nodes, i.e. the radii of the arcs (cylinder faces in 3D) of the grid
        /// </summary>
        static double[] RadialNodes(int resolution) {
            return GenericBlas.Linspace(r_i, r_o, 4 * resolution + 1);
        }

        /// <summary>
        /// Rotationally periodic wedge, 0 &lt;= φ &lt;= θ, with the concentric circle r = R as interface (phase A: r &lt; R);
        /// the exact values are integrals in polar coordinates, with x = r cos(φ) and dA = r dr dφ.
        /// </summary>
        static CutCellCase ConcentricCircleOnWedge(int resolution, CellType cellType = CellType.Square_16) {
            double cos2 = Theta / 2 + Math.Sin(2 * Theta) / 4; // integral of cos(φ)^2 over [0, θ]

            // the edges: 10*resolution radial lines (the periodic ones counted once) and the arcs at the radial grid nodes
            int NoOfRadialLines = 10 * resolution;
            double[] rNodes = RadialNodes(resolution);

            return new CutCellCase() {
                Name = $"concentric circle on periodic wedge, {cellType}, resolution {resolution}",
                Grid = CurvedWedgeHelpers.CreateGrid(resolution, cellType: cellType),
                LevelSet = (x, y, z) => x * x + y * y - R * R,
                VolumeA = new[] {
                    0.5 * Theta * (R * R - r_i * r_i),                            // 1
                    (Math.Pow(R, 3) - Math.Pow(r_i, 3)) / 3 * Math.Sin(Theta),     // x
                    (Math.Pow(R, 4) - Math.Pow(r_i, 4)) / 4 * cos2 },              // x^2
                VolumeB = new[] {
                    0.5 * Theta * (r_o * r_o - R * R),                            // 1
                    (Math.Pow(r_o, 3) - Math.Pow(R, 3)) / 3 * Math.Sin(Theta),     // x
                    (Math.Pow(r_o, 4) - Math.Pow(R, 4)) / 4 * cos2 },              // x^2
                Interface = new[] {
                    Theta * R,                                                    // 1
                    R * R * Math.Sin(Theta),                                      // x
                    Math.Pow(R, 3) * cos2 },                                      // x^2
                EdgesA = NoOfRadialLines * (R - r_i) + Theta * rNodes.Where(r => r < R).Sum(),
                EdgesB = NoOfRadialLines * (r_o - R) + Theta * rNodes.Where(r => r > R).Sum(),
                Tolerance = cellType.IsPolar() ? TolExactPolar : TolExact
            };
        }

        /// <summary>
        /// Full ring, with an off-center circle (center (cx, cy), radius rho) as interface, which lies entirely inside the annulus
        /// (phase A: inside the circle).
        /// </summary>
        static CutCellCase OffCenterCircleOnRing(int resolution, CellType cellType) {
            const double rho = 0.3;
            double cx = 1.5 * Math.Cos(0.3), cy = 1.5 * Math.Sin(0.3); // not aligned with the grid lines for resolution 1 and 2

            // the edges: 54*resolution radial lines and the full circles at the radial grid nodes
            int NoOfRadialLines = 54 * resolution; // must match CurvedWedgeHelpers.CreateGrid
            double[] rNodes = RadialNodes(resolution);
            double edgesTotal = NoOfRadialLines * (r_o - r_i) + rNodes.Sum(r => 2 * Math.PI * r);
            double edgesA = EdgeLengthInsideCircle(cx, cy, rho, NoOfRadialLines, rNodes);

            double x2A = Math.PI * rho * rho * cx * cx + Math.PI * Math.Pow(rho, 4) / 4; // integral of x^2 over the disk

            return new CutCellCase() {
                Name = $"off-center circle on full ring, {cellType}, resolution {resolution}",
                Grid = CurvedWedgeHelpers.CreateGrid(resolution, fullRing: true, cellType: cellType),
                LevelSet = (x, y, z) => (x - cx) * (x - cx) + (y - cy) * (y - cy) - rho * rho,
                VolumeA = new[] {
                    Math.PI * rho * rho,                                                   // 1
                    Math.PI * rho * rho * cx,                                              // x
                    x2A },                                                                 // x^2
                VolumeB = new[] {
                    Math.PI * (r_o * r_o - r_i * r_i) - Math.PI * rho * rho,               // 1
                    0.0 - Math.PI * rho * rho * cx,                                        // x
                    Math.PI * (Math.Pow(r_o, 4) - Math.Pow(r_i, 4)) / 4 - x2A },           // x^2
                Interface = new[] {
                    2 * Math.PI * rho,                                                     // 1
                    2 * Math.PI * rho * cx,                                                // x
                    2 * Math.PI * rho * cx * cx + Math.PI * Math.Pow(rho, 3) },            // x^2
                EdgesA = edgesA,
                EdgesB = edgesTotal - edgesA
            };
        }

        /// <summary>
        /// Total length of the edges of the full ring inside the circle with center (cx, cy) and radius rho:
        /// the parts of the radial lines and of the arcs at the radial grid nodes inside the circle.
        /// </summary>
        static double EdgeLengthInsideCircle(double cx, double cy, double rho, int NoOfRadialLines, double[] rNodes) {
            double c2 = cx * cx + cy * cy;
            double length = 0;

            // radial lines: the ray r*(cos φ, sin φ) is inside the circle for r in [b - sqrt(disc), b + sqrt(disc)]
            for(int k = 0; k < NoOfRadialLines; k++) {
                double phi = 2 * Math.PI * k / NoOfRadialLines;
                double b = cx * Math.Cos(phi) + cy * Math.Sin(phi);
                double disc = rho * rho - (c2 - b * b);
                if(b > 0 && disc > 0)
                    length += Math.Max(0, Math.Min(r_o, b + Math.Sqrt(disc)) - Math.Max(r_i, b - Math.Sqrt(disc)));
            }

            // arcs: the circle of radius r is inside the interface circle where cos(φ - φ_c) > kappa, φ_c the angle of the center
            foreach(double r in rNodes) {
                double kappa = (r * r + c2 - rho * rho) / (2 * r * Math.Sqrt(c2));
                if(kappa < 1)
                    length += 2 * r * Math.Acos(Math.Max(kappa, -1));
            }

            return length;
        }

        /// <summary>
        /// Cylinder wedge (rotationally periodic, periodic in z), with the concentric cylinder r = R as interface (phase A: r &lt; R):
        /// all exact values are those of <see cref="ConcentricCircleOnWedge"/> times the height <see cref="Lz"/>; the faces additionally
        /// contain the cross sections z = const (4*resolution, the periodic ones counted once), each with the area of the 2D phase.
        /// </summary>
        static CutCellCase ConcentricCylinderOnWedge3D(int resolution, CellType cellType) {
            CutCellCase c2D = ConcentricCircleOnWedge(resolution); // only for the exact values
            int NoOfZFaces = 4 * resolution;

            return new CutCellCase() {
                Name = $"concentric cylinder on periodic cylinder wedge, {cellType}, resolution {resolution}",
                Grid = CurvedWedgeHelpers.CreateGrid3D(resolution, cellType),
                LevelSet = (x, y, z) => x * x + y * y - R * R,
                VolumeA = c2D.VolumeA.Select(v => v * Lz).ToArray(),
                VolumeB = c2D.VolumeB.Select(v => v * Lz).ToArray(),
                Interface = c2D.Interface.Select(v => v * Lz).ToArray(),
                EdgesA = c2D.EdgesA * Lz + NoOfZFaces * c2D.VolumeA[0],
                EdgesB = c2D.EdgesB * Lz + NoOfZFaces * c2D.VolumeB[0],
                Tolerance = cellType.IsPolar() ? TolExactPolar : TolExact
            };
        }


        // ==================================================================================================================
        // Integration
        // ==================================================================================================================

        /// <summary>
        /// Integral of <paramref name="f"/> over the domain of <paramref name="scheme"/>, summed over all processes.
        /// </summary>
        static double CellIntegral(GridData gdat, CellQuadratureScheme scheme, Func<double, double, double, double> f) {
            int D = gdat.SpatialDimension;
            double acc = 0.0;
            CellQuadrature.GetQuadrature(new int[] { 1 }, gdat,
                scheme.Compile(gdat, QuadOrder),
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
        /// Integral of <paramref name="f"/> over the domain of <paramref name="scheme"/>, summed over all processes
        /// (inter-process edges counted once); the physical coordinates of the nodes are taken from the cell on side 0 of the edge
        /// (for periodic edges, the coordinates on this side).
        /// </summary>
        static double EdgeIntegral(GridData gdat, EdgeQuadratureScheme scheme, Func<double, double, double, double> f) {
            int D = gdat.SpatialDimension;
            int[,] CellIndices = gdat.iGeomEdges.CellIndices;
            int[,] E2C = gdat.iGeomEdges.Edge2CellTrafoIndex;
            double acc = 0.0;
            EdgeQuadrature.GetQuadrature(new int[] { 1 }, gdat,
                scheme.Compile(gdat, QuadOrder),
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
        /// Same convention as in <see cref="CurvedWedgeHelpers.VelocityJumps"/>: an inter-process edge is counted only on one process.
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
