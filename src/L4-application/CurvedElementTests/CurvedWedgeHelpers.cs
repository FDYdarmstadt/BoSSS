using System;
using System.Collections;
using System.Collections.Generic;
using System.Linq;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Foundation.Quadrature;
using BoSSS.Platform.LinAlg;
using ilPSP;
using ilPSP.Utils;
using MPI.Wrappers;
using NUnit.Framework;

namespace BoSSS.Application.CurvedElementTests {

    /// <summary>
    /// Helpers for tests on curved elements with rotationally periodic boundaries (see <see cref="TaylorCouetteTests"/>)
    /// </summary>
    public static class CurvedWedgeHelpers {

        // geometry of the grids of CreateGrid and CreateGrid3D

        /// <summary> inner radius of the grids of <see cref="CreateGrid"/> and <see cref="CreateGrid3D"/> </summary>
        internal const double InnerRadius = 1.0;

        /// <summary> outer radius of the grids of <see cref="CreateGrid"/> and <see cref="CreateGrid3D"/> </summary>
        internal const double OuterRadius = 2.0;

        /// <summary> angle of the periodic wedge, as a fraction of the full circle </summary>
        internal const double WedgeFraction = 0.187;

        /// <summary> angle of the periodic wedge </summary>
        internal const double WedgeAngle = 2.0 * Math.PI * WedgeFraction;

        /// <summary> height of the cylinder wedge of <see cref="CreateGrid3D"/> (periodic in z) </summary>
        internal const double Height = 1.0;

        /// <summary> number of cells in radial direction, per unit of resolution </summary>
        internal const int RadialCellsPerResolution = 4;

        /// <summary> number of cells in azimuthal direction of the wedge, per unit of resolution </summary>
        internal const int WedgeCellsPerResolution = 10;

        /// <summary> number of cells in azimuthal direction of the full ring, per unit of resolution </summary>
        internal const int RingCellsPerResolution = 54;

        /// <summary> number of cells in z-direction of the cylinder wedge, per unit of resolution </summary>
        internal const int AxialCellsPerResolution = 4;

        /// <summary>
        /// radial grid nodes, i.e. the radii of the arcs (cylinder faces in 3D) of the grids of <see cref="CreateGrid"/> and <see cref="CreateGrid3D"/>
        /// </summary>
        internal static double[] RadialNodes(int resolution) {
            return GenericBlas.Linspace(InnerRadius, OuterRadius, RadialCellsPerResolution * resolution + 1);
        }

        /// <summary>
        /// Curved 2D annulus grid, 1 &lt;= r &lt;= 2: rotationally periodic wedge or full ring
        /// </summary>
        /// <param name="resolution">refinement level: (4 x 10) * <paramref name="resolution"/> cells for the wedge, same cell size for the ring</param>
        /// <param name="fullRing">false: periodic wedge, true: full ring</param>
        /// <param name="cellType">bicubic <see cref="CellType.Square_16"/> or exact polar <see cref="CellType.Square_Polar"/> cells</param>
        internal static GridCommons CreateGrid(int resolution = 1, bool fullRing = false, CellType cellType = CellType.Square_16) {
            double[] rNodes = RadialNodes(resolution);
            double[] sNodes = fullRing
                ? GenericBlas.Linspace(0, 1, RingCellsPerResolution * resolution + 1)
                : GenericBlas.Linspace(0, WedgeFraction, WedgeCellsPerResolution * resolution + 1);
            return Grid2D.CurvedSquareGrid(rNodes, sNodes, cellType, PeriodicS: !fullRing);
        }

        /// <summary>
        /// Curved 3D cylinder wedge, 1 &lt;= r &lt;= 2, 0 &lt;= z &lt;= 1: rotationally periodic in azimuthal direction and periodic in z
        /// </summary>
        /// <param name="resolution">refinement level: (4 x 10 x 4) * <paramref name="resolution"/> cells in (r, theta, z) direction</param>
        /// <param name="cellType">tricubic <see cref="CellType.Cube_64"/> or exact polar <see cref="CellType.Cube_Polar"/> cells</param>
        internal static GridCommons CreateGrid3D(int resolution = 1, CellType cellType = CellType.Cube_64) {
            double[] rNodes = RadialNodes(resolution);
            double[] sNodes = GenericBlas.Linspace(0, WedgeFraction, WedgeCellsPerResolution * resolution + 1);
            double[] zNodes = GenericBlas.Linspace(0, Height, AxialCellsPerResolution * resolution + 1);
            return Grid3D.CylinderGrid(rNodes, sNodes, zNodes, cellType, PeriodicZ: true, PeriodicS: true);
        }

        /// <summary>
        /// Whether edge <paramref name="iEdge"/> should be counted on this process when summing over edges with MPI:
        /// an inter-process edge is counted only on one process (same convention as in DGField.JumpNorm).
        /// </summary>
        internal static bool CountEdge(IGridData gdat, int iEdge) {
            int[,] CellIndices = gdat.iGeomEdges.CellIndices;
            int Jup = gdat.iGeomCells.NoOfLocalUpdatedCells;
            int jCell1 = CellIndices[iEdge, 1];
            if(jCell1 < Jup)
                return true;
            long Gidx0 = gdat.GetLogicalCellIndex(CellIndices[iEdge, 0]) + gdat.CellPartitioning.i0;
            long Gidx1 = gdat.iParallel.GlobalIndicesExternalCells[gdat.GetLogicalCellIndex(jCell1) - Jup];
            return Gidx0 < Gidx1;
        }

        /// <summary>
        /// Exact solution of laminar Taylor-Couette flow between two concentric cylinders
        /// </summary>
        /// <param name="d">Cartesian velocity component (0: x, 1: y, 2: z)</param>
        /// <param name="r_i">inner radius</param>
        /// <param name="r_o">outer radius</param>
        /// <param name="Omega_i">angular velocity of the inner cylinder</param>
        /// <param name="Omega_o">angular velocity of the outer cylinder</param>
        internal static ScalarFunction TaylorCouetteVelocity(int d, double r_i, double r_o, double Omega_i, double Omega_o) {
            var (A, B) = TaylorCouetteCoefficients(r_i, r_o, Omega_i, Omega_o);

            return delegate (MultidimensionalArray X, MultidimensionalArray U) {
                int K = X.GetLength(0);
                for(int k = 0; k < K; k++) {
                    double x = X[k, 0], y = X[k, 1];
                    double r = Math.Sqrt(x * x + y * y);
                    double uTheta = A * r + B / r;
                    // e_theta = (-y/r, x/r)
                    U[k] = d == 0 ? -uTheta * y / r : d == 1 ? uTheta * x / r : 0.0;
                }
            };
        }

        /// <summary>
        /// Coefficients A, B of the Taylor-Couette velocity: u_theta = A r + B / r, i.e. angular velocity A + B / r^2.
        /// </summary>
        internal static (double A, double B) TaylorCouetteCoefficients(double r_i, double r_o, double Omega_i, double Omega_o) {
            double A = (Omega_o * r_o * r_o - Omega_i * r_i * r_i) / (r_o * r_o - r_i * r_i);
            double B = (Omega_i - Omega_o) * r_i * r_i * r_o * r_o / (r_o * r_o - r_i * r_i);
            return (A, B);
        }

        /// <summary>
        /// Exact pressure of laminar Taylor-Couette flow (up to a constant); \f$ \rho = 0 \f$ for Stokes flow
        /// </summary>
        /// <param name="rho">density</param>
        /// <param name="r_i">inner radius</param>
        /// <param name="r_o">outer radius</param>
        /// <param name="Omega_i">angular velocity of the inner cylinder</param>
        /// <param name="Omega_o">angular velocity of the outer cylinder</param>
        internal static ScalarFunction TaylorCouettePressure(double rho, double r_i, double r_o, double Omega_i, double Omega_o) {
            var (A, B) = TaylorCouetteCoefficients(r_i, r_o, Omega_i, Omega_o);

            return delegate (MultidimensionalArray X, MultidimensionalArray P) {
                int K = X.GetLength(0);
                for(int k = 0; k < K; k++) {
                    double x = X[k, 0], y = X[k, 1];
                    double r2 = x * x + y * y;
                    P[k] = rho * (0.5 * A * A * r2 + A * B * Math.Log(r2) - 0.5 * B * B / r2); // note: 2 ln(r) = ln(r^2)
                }
            };
        }

        /// <summary>
        /// L2 norms of the velocity jump over periodic and interior edges
        /// </summary>
        internal struct JumpNorms {
            /// <summary> jump across periodic edges, OUT-velocity rotated into the IN-frame </summary>
            public double Periodic;
            /// <summary> jump across interior (non-periodic) edges </summary>
            public double Interior;
            /// <summary> total length (area in 3D) of periodic edges </summary>
            public double LengthPeriodic;
            /// <summary> total length (area in 3D) of interior edges </summary>
            public double LengthInterior;
        }

        /// <summary>
        /// L2 norms of the velocity jump across periodic edges (\f$ \vec{u}_{IN} - \mathbf{M} \vec{u}_{OUT} \f$) and interior edges
        /// </summary>
        /// <param name="u">velocity components</param>
        /// <param name="quadOrder">quadrature order</param>
        internal static JumpNorms VelocityJumps(SinglePhaseField[] u, int quadOrder) {
            var gdat = u[0].GridDat;
            int D = gdat.SpatialDimension;
            if(u.Length != D)
                throw new ArgumentException("expecting one field per spatial direction");

            int[,] CellIndices = gdat.iGeomEdges.CellIndices;
            int[,] E2C = gdat.iGeomEdges.Edge2CellTrafoIndex;
            byte[] EdgeTags = gdat.iGeomEdges.EdgeTags;

            // split the inner edges into periodic and interior (non-periodic) ones
            int E = gdat.iGeomEdges.Count;
            var periodicEdges = new BitArray(E);
            var interiorEdges = new BitArray(E);
            for(int e = 0; e < E; e++) {
                if(CellIndices[e, 1] < 0)
                    continue; // boundary edge
                if(EdgeTags[e] >= GridCommons.FIRST_PERIODIC_BC_TAG)
                    periodicEdges[e] = true;
                else
                    interiorEdges[e] = true;
            }
            var periodicMask = new EdgeMask(gdat, periodicEdges);
            var interiorMask = new EdgeMask(gdat, interiorEdges);

            EdgeQuadratureScheme Scheme(EdgeMask m) => new EdgeQuadratureScheme(false, m).AddFixedOrderRules(gdat, quadOrder);

            // jump of the velocity vector, from the jumps of the individual components
            double PlainJump(EdgeMask m) => Math.Sqrt(u.Sum(f => f.JumpNorm(Scheme(m)).Pow2()));

            double TotalLength(EdgeMask m) => m.ItemEnum.Where(e => CountEdge(gdat, e)).Sum(e => gdat.iGeomEdges.GetEdgeArea(e)).MPISum();

            // periodic transformations and their inverses: one of them maps the OUT-side of a periodic edge onto the IN-side
            var Candidates = new List<AffineTrafo>();
            foreach(var T in gdat.Grid.PeriodicTrafo) {
                Candidates.Add(T);
                Candidates.Add(T.Invert());
            }

            foreach(var f in u)
                f.MPIExchange();

            // rotated jump across periodic edges: no built-in function for that
            double accRot = 0.0;
            EdgeQuadrature.GetQuadrature(
                new int[] { 1 }, gdat,
                Scheme(periodicMask).Compile(gdat, quadOrder),
                delegate (int i0, int Length, QuadRule QR, MultidimensionalArray EvalResult) { // Evaluate
                    NodeSet NS = QR.Nodes;
                    int K = NS.NoOfNodes;

                    var uIN = new MultidimensionalArray[D];
                    var uOT = new MultidimensionalArray[D];
                    for(int d = 0; d < D; d++) {
                        uIN[d] = MultidimensionalArray.Create(Length, K);
                        uOT[d] = MultidimensionalArray.Create(Length, K);
                        u[d].EvaluateEdge(i0, Length, NS, uIN[d], uOT[d], null, null, null, null, 0, 0.0);
                    }

                    var X0 = MultidimensionalArray.Create(K, D);
                    var X1 = MultidimensionalArray.Create(K, D);
                    var X1mapped = MultidimensionalArray.Create(K, D);
                    var jump = new double[D];

                    for(int i = 0; i < Length; i++) {
                        int iEdge = i + i0;

                        // find the transformation which maps the OUT-side quadrature nodes onto the IN-side ones
                        gdat.TransformLocal2Global(NS.GetVolumeNodeSet(gdat, E2C[iEdge, 0], false), X0, CellIndices[iEdge, 0]);
                        gdat.TransformLocal2Global(NS.GetVolumeNodeSet(gdat, E2C[iEdge, 1], false), X1, CellIndices[iEdge, 1]);

                        MultidimensionalArray M = null;
                        double minDist = double.MaxValue;
                        foreach(var T in Candidates) {
                            T.Transform(X1, X1mapped);
                            X1mapped.Acc(-1.0, X0);
                            double dist = X1mapped.InfNorm();
                            if(dist < minDist) {
                                minDist = dist;
                                M = T.Matrix;
                            }
                        }
                        Assert.Less(minDist, 1.0e-8, $"no periodic transformation maps the OUT-side of edge {iEdge} onto its IN-side.");

                        // jump u_IN - M*u_OUT
                        for(int k = 0; k < K; k++) {
                            for(int d = 0; d < D; d++) {
                                jump[d] = uIN[d][i, k];
                                for(int dd = 0; dd < D; dd++)
                                    jump[d] -= M[d, dd] * uOT[dd][i, k];
                            }
                            EvalResult[i, k, 0] = jump.L2NormPow2();
                        }
                    }
                },
                delegate (int i0, int Length, MultidimensionalArray ResultsOfIntegration) { // SaveIntegrationResults
                    for(int i = 0; i < Length; i++) {
                        if(CountEdge(gdat, i + i0))
                            accRot += ResultsOfIntegration[i, 0];
                    }
                }).Execute();

            return new JumpNorms() {
                Periodic = Math.Sqrt(accRot.MPISum()),
                LengthPeriodic = TotalLength(periodicMask),
                Interior = PlainJump(interiorMask),
                LengthInterior = TotalLength(interiorMask)
            };
        }
    }
}
