// What is tested: the geometry of the exact polar cells (Square_Polar, Cube_Polar), without cut cells or a solver: mapping,
// inverse mapping (also outside of the cell), Jacobian determinant, cell volumes, edge lengths (3D: face areas) and normals
// (the full outward unit vector), compared with closed-form values, and bounding boxes, compared with a sampling of the arcs;
// on a periodic wedge, a full ring and a graded sector across phi = 180° (2D), and on a periodic cylinder wedge and a graded sector (3D).
using System;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Platform.Utils.Geom;
using ilPSP;
using ilPSP.Utils;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Geometry of polar cells (<see cref="CellType.Square_Polar"/> and <see cref="CellType.Cube_Polar"/>, i.e. annular sectors and
    /// sectors of cylindrical shells with the exact mapping, see <see cref="PolarCellMapping"/>) on grids of
    /// <see cref="Grid2D.CurvedSquareGrid"/> and <see cref="Grid3D.CylinderGrid"/>: mapping, inverse mapping (inside and outside
    /// of the cells), Jacobian determinant, cell volumes, bounding boxes, edge (face) areas and outward unit normals, compared with the
    /// exact values.
    /// </summary>
    [TestFixture]
    public static class PolarCellTests {

        [OneTimeSetUp]
        public static void SetUp() {
            BoSSS.Solution.Application.InitMPI();
        }

        /// <summary>
        /// - periodic wedge 1 ≤ r ≤ 2, 0° ≤ φ ≤ 67.3°, as <see cref="CurvedWedgeHelpers.CreateGrid"/> (resolution 1)
        /// - full ring 1 ≤ r ≤ 2, as <see cref="CurvedWedgeHelpers.CreateGrid"/> (resolution 1, full ring)
        /// - radially graded sector 0.5 ≤ r ≤ 2, 135° ≤ φ ≤ 225°, i.e. across the branch cut of atan2 at φ = ±180°
        ///
        /// In the ring and in the sector, some arcs cross a coordinate axis inside of a cell, i.e. the bounding box of these cells
        /// is larger than the one of their vertices.
        /// </summary>
        [Test]
        public static void PolarCellGeometry() {
            double[] rNodes = CurvedWedgeHelpers.RadialNodes(1);
            Assert.Multiple(delegate () {
                CheckGeometry("periodic wedge", rNodes, GenericBlas.Linspace(0, CurvedWedgeHelpers.WedgeFraction, CurvedWedgeHelpers.WedgeCellsPerResolution + 1), periodic: true);
                CheckGeometry("full ring", rNodes, GenericBlas.Linspace(0, 1, CurvedWedgeHelpers.RingCellsPerResolution + 1), periodic: false);
                CheckGeometry("graded sector across 180°", new[] { 0.5, 0.6, 0.8, 1.2, 2.0 }, GenericBlas.Linspace(0.375, 0.625, 6), periodic: false);
            });
        }

        /// <summary>
        /// 3D version of <see cref="PolarCellGeometry"/> (<see cref="CellType.Cube_Polar"/>), on grids of <see cref="Grid3D.CylinderGrid"/>:
        /// - cylinder wedge 1 ≤ r ≤ 2, 0° ≤ φ ≤ 67.3°, 0 ≤ z ≤ 1, periodic in φ and z, as <see cref="CurvedWedgeHelpers.CreateGrid3D"/> (resolution 1)
        /// - radially graded sector 0.5 ≤ r ≤ 2, 135° ≤ φ ≤ 225° (across the branch cut of atan2 at φ = ±180°), -0.5 ≤ z ≤ 1, non-uniform in z
        /// </summary>
        [Test]
        public static void PolarCellGeometry3D() {
            Assert.Multiple(delegate () {
                CheckGeometry3D("periodic cylinder wedge", CurvedWedgeHelpers.RadialNodes(1),
                    GenericBlas.Linspace(0, CurvedWedgeHelpers.WedgeFraction, CurvedWedgeHelpers.WedgeCellsPerResolution + 1),
                    GenericBlas.Linspace(0, CurvedWedgeHelpers.Height, CurvedWedgeHelpers.AxialCellsPerResolution + 1), periodic: true);
                CheckGeometry3D("graded sector across 180°", new[] { 0.5, 0.6, 0.8, 1.2, 2.0 }, GenericBlas.Linspace(0.375, 0.625, 6), new[] { -0.5, 0.0, 0.3, 1.0 }, periodic: false);
            });
        }

        /// <summary>
        /// tolerance for quantities which are exact up to roundoff
        /// </summary>
        const double TolExact = 1.0e-12;

        /// <summary>
        /// tolerance for the bounding boxes, which are compared with a sampling of the arcs
        /// (which misses the extremal points by less than 1e-8)
        /// </summary>
        const double TolBoundingBox = 1.0e-8;

        /// <summary>
        /// number of sampling points per arc for the bounding boxes
        /// </summary>
        const int NoOfSamples = 2000;

        /// <summary>
        /// Compares the geometry of all cells and edges of a polar grid with the exact values;
        /// the cell with global ID iR·nS + iS spans rNodes[iR] ≤ r ≤ rNodes[iR + 1] and 2π·sNodes[iS] ≤ φ ≤ 2π·sNodes[iS + 1],
        /// where nS is the number of cells in angular direction.
        /// </summary>
        static void CheckGeometry(string gridName, double[] rNodes, double[] sNodes, bool periodic) {
            Console.WriteLine($"{gridName}:");
            GridData gdat = Grid2D.CurvedSquareGrid(rNodes, sNodes, CellType.Square_Polar, PeriodicS: periodic).GridData;
            int nS = sNodes.Length - 1;

            // extent of the cell with global ID gid in polar coordinates
            (double rA, double rB, double phiA, double phiB) Extents(long gid) {
                return (rNodes[gid / nS], rNodes[gid / nS + 1], 2 * Math.PI * sNodes[gid % nS], 2 * Math.PI * sNodes[gid % nS + 1]);
            }

            // nodes inside of the reference cell (a quadrature rule), and outside of it (scaled by 1.5),
            // as for the extrapolation into neighbor cells
            NodeSet nodesIn = gdat.Cells.GetRefElement(0).GetQuadratureRule(6).Nodes;
            int K = nodesIn.NoOfNodes;
            MultidimensionalArray nodesOut = MultidimensionalArray.Create(K, 2);
            nodesOut.Acc(1.5, nodesIn);

            double errMapping = 0, errDetJ = 0, errInverse = 0, errVolume = 0, errBoundingBox = 0;
            int J = gdat.Cells.NoOfLocalUpdatedCells;
            for(int j = 0; j < J; j++) {
                var (rA, rB, phiA, phiB) = Extents(gdat.iLogicalCells.GetGlobalID(j));

                // mapping and Jacobian determinant
                MultidimensionalArray X = gdat.GlobalNodes.GetValue_Cell(nodesIn, j, 1);
                MultidimensionalArray detJ = gdat.JacobianDeterminat.GetValue_Cell(nodesIn, j, 1);
                for(int k = 0; k < K; k++) {
                    double r = rA + (rB - rA) * 0.5 * (1 + nodesIn[k, 0]);
                    double phi = phiA + (phiB - phiA) * 0.5 * (1 + nodesIn[k, 1]);
                    double dist = Math.Sqrt((X[0, k, 0] - r * Math.Cos(phi)).Pow2() + (X[0, k, 1] - r * Math.Sin(phi)).Pow2());
                    errMapping = Math.Max(errMapping, dist / rB);

                    double detJ_exact = r * (rB - rA) * (phiB - phiA) / 4;
                    errDetJ = Math.Max(errDetJ, Math.Abs(detJ[0, k] - detJ_exact) / detJ_exact);
                }

                // inverse mapping, inside and outside of the cell
                foreach(MultidimensionalArray xi in new MultidimensionalArray[] { nodesIn, nodesOut }) {
                    var x = MultidimensionalArray.Create(1, K, 2);
                    gdat.TransformLocal2Global(xi, j, 1, x, 0);
                    var xiBack = MultidimensionalArray.Create(K, 2);
                    gdat.TransformGlobal2Local(x.ExtractSubArrayShallow(0, -1, -1), xiBack, j, null);
                    for(int k = 0; k < K; k++)
                        for(int d = 0; d < 2; d++)
                            errInverse = Math.Max(errInverse, Math.Abs(xiBack[k, d] - xi[k, d]));
                }

                // volume
                double vol_exact = 0.5 * (phiB - phiA) * (rB * rB - rA * rA);
                errVolume = Math.Max(errVolume, Math.Abs(gdat.Cells.GetCellVolume(j) - vol_exact) / vol_exact);

                // bounding box, compared with a sampling of the arcs (the radial edges are straight)
                var bb = new BoundingBox(2);
                gdat.Cells.GetCellBoundingBox(j, bb);
                var bbSampled = new BoundingBox(2);
                foreach(double r in new[] { rA, rB }) {
                    for(int n = 0; n <= NoOfSamples; n++) {
                        double phi = phiA + (phiB - phiA) * n / NoOfSamples;
                        bbSampled.AddPoint(r * Math.Cos(phi), r * Math.Sin(phi));
                    }
                }
                for(int d = 0; d < 2; d++) {
                    errBoundingBox = Math.Max(errBoundingBox, Math.Abs(bb.Min[d] - bbSampled.Min[d]) / rB);
                    errBoundingBox = Math.Max(errBoundingBox, Math.Abs(bb.Max[d] - bbSampled.Max[d]) / rB);
                }
            }

            // edges: arcs (both vertices at the same radius) and radial edges;
            // the normal must be the outward unit normal of the IN cell (cell 0 of the edge, from which the edge is evaluated, also on
            // periodic edges): -e_r on its arc r = rA, +e_r on r = rB, -e_φ on its radial edge φ = φA, +e_φ on φ = φB
            double errEdgeLength = 0, errNormal = 0;
            int E = gdat.Edges.Count;
            for(int e = 0; e < E; e++) {
                RefElement KrefEdge = gdat.Edges.GetRefElement(e);
                MultidimensionalArray V = gdat.GlobalNodes.GetValue_EdgeSV(KrefEdge.Vertices, e, 1);
                double xP = V[0, 0, 0], yP = V[0, 0, 1], xQ = V[0, 1, 0], yQ = V[0, 1, 1];
                double rP = Math.Sqrt(xP * xP + yP * yP), rQ = Math.Sqrt(xQ * xQ + yQ * yQ);
                bool isArc = Math.Abs(rP - rQ) < 1.0e-10 * Math.Max(rP, rQ);

                double length_exact = isArc
                    ? rP * Math.Abs(Math.Atan2(xP * yQ - yP * xQ, xP * xQ + yP * yQ))
                    : Math.Abs(rQ - rP);
                errEdgeLength = Math.Max(errEdgeLength, Math.Abs(gdat.Edges.GetEdgeArea(e) - length_exact) / length_exact);

                // side of the IN cell on which the edge lies, i.e. the sign of the outward normal w.r.t. e_r (arcs) resp. e_φ (radial edges)
                var (rA_in, rB_in, phiA_in, phiB_in) = Extents(gdat.iLogicalCells.GetGlobalID(gdat.Edges.CellIndices[e, 0]));
                double sign = isArc
                    ? OutwardSign(rP - rA_in, rP - rB_in, rB_in)
                    : OutwardSign(WrapAngle(Math.Atan2(yP, xP) - phiA_in), WrapAngle(Math.Atan2(yP, xP) - phiB_in), 1.0);

                NodeSet edgeNodes = KrefEdge.GetQuadratureRule(4).Nodes;
                MultidimensionalArray x = gdat.GlobalNodes.GetValue_EdgeSV(edgeNodes, e, 1);
                MultidimensionalArray normals = gdat.Edges.NormalsCache.GetNormals_Edge(edgeNodes, e, 1);
                for(int k = 0; k < edgeNodes.NoOfNodes; k++) {
                    double phi = Math.Atan2(x[0, k, 1], x[0, k, 0]);
                    double nx_exact = isArc ? sign * Math.Cos(phi) : -sign * Math.Sin(phi);
                    double ny_exact = isArc ? sign * Math.Sin(phi) : sign * Math.Cos(phi);
                    errNormal = Math.Max(errNormal, Math.Sqrt((normals[0, k, 0] - nx_exact).Pow2() + (normals[0, k, 1] - ny_exact).Pow2()));
                }
            }

            CheckError(gridName, "mapping", errMapping, TolExact);
            CheckError(gridName, "Jacobian determinant", errDetJ, TolExact);
            CheckError(gridName, "inverse mapping", errInverse, TolExact);
            CheckError(gridName, "cell volumes", errVolume, TolExact);
            CheckError(gridName, "bounding boxes", errBoundingBox, TolBoundingBox);
            CheckError(gridName, "edge lengths", errEdgeLength, TolExact);
            CheckError(gridName, "edge normals", errNormal, TolExact);
        }

        /// <summary>
        /// 3D version of <see cref="CheckGeometry"/>; the cell with global ID iR + iS·nR + iZ·nR·nS (see <see cref="Grid3D.CylinderGrid"/>)
        /// spans rNodes[iR] ≤ r ≤ rNodes[iR + 1], 2π·sNodes[iS] ≤ φ ≤ 2π·sNodes[iS + 1] and zNodes[iZ] ≤ z ≤ zNodes[iZ + 1].
        /// The faces are planes z = const, cylinders r = const or half-planes φ = const.
        /// </summary>
        static void CheckGeometry3D(string gridName, double[] rNodes, double[] sNodes, double[] zNodes, bool periodic) {
            Console.WriteLine($"{gridName} (3D):");
            GridData gdat = Grid3D.CylinderGrid(rNodes, sNodes, zNodes, CellType.Cube_Polar, PeriodicZ: periodic, PeriodicS: periodic).GridData;
            int nR = rNodes.Length - 1, nS = sNodes.Length - 1;

            // extent of the cell with global ID gid in cylindrical coordinates
            (double rA, double rB, double phiA, double phiB, double zA, double zB) Extents(long gid) {
                long iR = gid % nR, iS = (gid / nR) % nS, iZ = gid / (nR * nS);
                return (rNodes[iR], rNodes[iR + 1], 2 * Math.PI * sNodes[iS], 2 * Math.PI * sNodes[iS + 1], zNodes[iZ], zNodes[iZ + 1]);
            }

            // nodes inside of the reference cell (a quadrature rule), and outside of it (scaled by 1.5)
            NodeSet nodesIn = gdat.Cells.GetRefElement(0).GetQuadratureRule(6).Nodes;
            int K = nodesIn.NoOfNodes;
            MultidimensionalArray nodesOut = MultidimensionalArray.Create(K, 3);
            nodesOut.Acc(1.5, nodesIn);

            double errMapping = 0, errDetJ = 0, errInverse = 0, errVolume = 0, errBoundingBox = 0;
            int J = gdat.Cells.NoOfLocalUpdatedCells;
            for(int j = 0; j < J; j++) {
                var (rA, rB, phiA, phiB, zA, zB) = Extents(gdat.iLogicalCells.GetGlobalID(j));

                // mapping and Jacobian determinant
                MultidimensionalArray X = gdat.GlobalNodes.GetValue_Cell(nodesIn, j, 1);
                MultidimensionalArray detJ = gdat.JacobianDeterminat.GetValue_Cell(nodesIn, j, 1);
                for(int k = 0; k < K; k++) {
                    double r = rA + (rB - rA) * 0.5 * (1 + nodesIn[k, 0]);
                    double phi = phiA + (phiB - phiA) * 0.5 * (1 + nodesIn[k, 1]);
                    double z = zA + (zB - zA) * 0.5 * (1 + nodesIn[k, 2]);
                    double dist = Math.Sqrt((X[0, k, 0] - r * Math.Cos(phi)).Pow2() + (X[0, k, 1] - r * Math.Sin(phi)).Pow2() + (X[0, k, 2] - z).Pow2());
                    errMapping = Math.Max(errMapping, dist / rB);

                    double detJ_exact = r * (rB - rA) * (phiB - phiA) * (zB - zA) / 8;
                    errDetJ = Math.Max(errDetJ, Math.Abs(detJ[0, k] - detJ_exact) / detJ_exact);
                }

                // inverse mapping, inside and outside of the cell
                foreach(MultidimensionalArray xi in new MultidimensionalArray[] { nodesIn, nodesOut }) {
                    var x = MultidimensionalArray.Create(1, K, 3);
                    gdat.TransformLocal2Global(xi, j, 1, x, 0);
                    var xiBack = MultidimensionalArray.Create(K, 3);
                    gdat.TransformGlobal2Local(x.ExtractSubArrayShallow(0, -1, -1), xiBack, j, null);
                    for(int k = 0; k < K; k++)
                        for(int d = 0; d < 3; d++)
                            errInverse = Math.Max(errInverse, Math.Abs(xiBack[k, d] - xi[k, d]));
                }

                // volume
                double vol_exact = 0.5 * (phiB - phiA) * (rB * rB - rA * rA) * (zB - zA);
                errVolume = Math.Max(errVolume, Math.Abs(gdat.Cells.GetCellVolume(j) - vol_exact) / vol_exact);

                // bounding box, compared with a sampling of the arcs at the bottom and the top of the cell
                var bb = new BoundingBox(3);
                gdat.Cells.GetCellBoundingBox(j, bb);
                var bbSampled = new BoundingBox(3);
                foreach(double r in new[] { rA, rB }) {
                    for(int n = 0; n <= NoOfSamples; n++) {
                        double phi = phiA + (phiB - phiA) * n / NoOfSamples;
                        bbSampled.AddPoint(r * Math.Cos(phi), r * Math.Sin(phi), zA);
                        bbSampled.AddPoint(r * Math.Cos(phi), r * Math.Sin(phi), zB);
                    }
                }
                for(int d = 0; d < 3; d++) {
                    errBoundingBox = Math.Max(errBoundingBox, Math.Abs(bb.Min[d] - bbSampled.Min[d]) / rB);
                    errBoundingBox = Math.Max(errBoundingBox, Math.Abs(bb.Max[d] - bbSampled.Max[d]) / rB);
                }
            }

            // faces: classified by their vertices into planes z = const, cylinders r = const and half-planes φ = const;
            // the normal must be the outward unit normal of the IN cell (cell 0 of the face, from which the face is evaluated, also on
            // periodic faces): ∓e_z on its faces z = zA, zB, ∓e_r on r = rA, rB, ∓e_φ on φ = φA, φB
            double errFaceArea = 0, errNormal = 0;
            int E = gdat.Edges.Count;
            for(int e = 0; e < E; e++) {
                RefElement KrefFace = gdat.Edges.GetRefElement(e);
                MultidimensionalArray V = gdat.GlobalNodes.GetValue_EdgeSV(KrefFace.Vertices, e, 1);
                int NoOfVtx = V.GetLength(1);
                double rMin = double.MaxValue, rMax = 0, zMin = double.MaxValue, zMax = double.MinValue, dPhi = 0;
                double phi0 = Math.Atan2(V[0, 0, 1], V[0, 0, 0]);
                for(int iv = 0; iv < NoOfVtx; iv++) {
                    double r = Math.Sqrt(V[0, iv, 0].Pow2() + V[0, iv, 1].Pow2());
                    rMin = Math.Min(rMin, r);
                    rMax = Math.Max(rMax, r);
                    zMin = Math.Min(zMin, V[0, iv, 2]);
                    zMax = Math.Max(zMax, V[0, iv, 2]);
                    dPhi = Math.Max(dPhi, Math.Abs(WrapAngle(Math.Atan2(V[0, iv, 1], V[0, iv, 0]) - phi0)));
                }
                bool isPlaneZ = zMax - zMin < 1.0e-10 * rMax;
                bool isCylinder = !isPlaneZ && rMax - rMin < 1.0e-10 * rMax;

                double area_exact = isPlaneZ ? 0.5 * dPhi * (rMax * rMax - rMin * rMin)
                    : isCylinder ? rMax * dPhi * (zMax - zMin)
                    : (rMax - rMin) * (zMax - zMin);
                errFaceArea = Math.Max(errFaceArea, Math.Abs(gdat.Edges.GetEdgeArea(e) - area_exact) / area_exact);

                // side of the IN cell on which the face lies, i.e. the sign of the outward normal w.r.t. e_z, e_r resp. e_φ
                var (rA_in, rB_in, phiA_in, phiB_in, zA_in, zB_in) = Extents(gdat.iLogicalCells.GetGlobalID(gdat.Edges.CellIndices[e, 0]));
                double sign = isPlaneZ ? OutwardSign(zMin - zA_in, zMin - zB_in, rB_in)
                    : isCylinder ? OutwardSign(rMax - rA_in, rMax - rB_in, rB_in)
                    : OutwardSign(WrapAngle(phi0 - phiA_in), WrapAngle(phi0 - phiB_in), 1.0);

                NodeSet faceNodes = KrefFace.GetQuadratureRule(4).Nodes;
                MultidimensionalArray x = gdat.GlobalNodes.GetValue_EdgeSV(faceNodes, e, 1);
                MultidimensionalArray normals = gdat.Edges.NormalsCache.GetNormals_Edge(faceNodes, e, 1);
                for(int k = 0; k < faceNodes.NoOfNodes; k++) {
                    double phi = Math.Atan2(x[0, k, 1], x[0, k, 0]);
                    double nx_exact = isPlaneZ ? 0.0 : isCylinder ? sign * Math.Cos(phi) : -sign * Math.Sin(phi);
                    double ny_exact = isPlaneZ ? 0.0 : isCylinder ? sign * Math.Sin(phi) : sign * Math.Cos(phi);
                    double nz_exact = isPlaneZ ? sign : 0.0;
                    errNormal = Math.Max(errNormal, Math.Sqrt((normals[0, k, 0] - nx_exact).Pow2() + (normals[0, k, 1] - ny_exact).Pow2() + (normals[0, k, 2] - nz_exact).Pow2()));
                }
            }

            CheckError(gridName, "mapping", errMapping, TolExact);
            CheckError(gridName, "Jacobian determinant", errDetJ, TolExact);
            CheckError(gridName, "inverse mapping", errInverse, TolExact);
            CheckError(gridName, "cell volumes", errVolume, TolExact);
            CheckError(gridName, "bounding boxes", errBoundingBox, TolBoundingBox);
            CheckError(gridName, "face areas", errFaceArea, TolExact);
            CheckError(gridName, "face normals", errNormal, TolExact);
        }

        /// <summary>
        /// the angle <paramref name="phi"/>, shifted by a multiple of 2π into [-π, π]
        /// </summary>
        static double WrapAngle(double phi) {
            return phi - 2 * Math.PI * Math.Round(phi / (2 * Math.PI));
        }

        /// <summary>
        /// Sign of the outward normal of a cell lo ≤ q ≤ hi (in one coordinate q) on the side of an edge or face with the coordinate
        /// q_e, given by the distances <paramref name="dLo"/> = q_e - lo and <paramref name="dHi"/> = q_e - hi:
        /// -1 at q_e = lo, +1 at q_e = hi; NaN if the edge or face is on neither side (then the check of the normals fails).
        /// </summary>
        /// <param name="scale">length scale of the coordinate, for the tolerance</param>
        static double OutwardSign(double dLo, double dHi, double scale) {
            if(Math.Abs(dLo) < 1.0e-10 * scale)
                return -1.0;
            if(Math.Abs(dHi) < 1.0e-10 * scale)
                return +1.0;
            return double.NaN;
        }

        /// <summary>
        /// Prints the maximum error <paramref name="err"/> of the quantity <paramref name="what"/> and checks it against the tolerance
        /// (fails also for NaN).
        /// </summary>
        static void CheckError(string gridName, string what, double err, double tol) {
            Console.WriteLine($"  {what,-22} max. error {err:0.##e+00}");
            Assert.IsTrue(err < tol, $"{gridName}: {what}: max. error {err} exceeds {tol}");
        }
    }
}
