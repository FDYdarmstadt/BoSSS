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
using System.Threading;
using BoSSS.Foundation.Grid.RefElements;
using BoSSS.Platform.Utils.Geom;
using ilPSP;

namespace BoSSS.Foundation.Grid.Classic {

    /// <summary>
    /// Exact mapping of polar cells:
    /// - <see cref="CellType.Square_Polar"/> (2D annular sector):
    ///   x(ξ, η) = P + r(ξ)·(cos φ(η), sin φ(η)), with r(ξ) = R0 + ΔR·(1 + ξ)/2 and φ(η) = Φ0 + ΔΦ·(1 + η)/2,
    ///   where P is the pole, i.e. the center of the arcs;
    /// - <see cref="CellType.Cube_Polar"/> (sector of a cylindrical shell, with its axis parallel to z):
    ///   the same in x and y, and z(ζ) = Z0 + ΔZ·(1 + ζ)/2.
    ///
    /// - The cell is stored by its vertices (<see cref="Element.TransformationParams"/>, in the order of the interpolation nodes,
    ///   see <see cref="RefElement.GetInterpolationNodes"/>); the parameters are computed from them:
    ///   the pole is the intersection of the two radial edges (at η = ±1, ζ = -1), the edges at ξ = ±1 are arcs.
    /// - The Jacobian determinant is r(ξ)·ΔR·ΔΦ/4 (2D), resp. r(ξ)·ΔR·ΔΦ·ΔZ/8 (3D).
    /// - The inverse mapping is closed-form, i.e. no Newton iteration is required.
    /// - Restrictions: the cell must not contain the pole (resp. the axis), and |ΔΦ| &lt; π;
    ///   in 3D, the axis must be parallel to z, i.e. the edges in ζ-direction are parallel to z, and the faces at ζ = ±1 are planes z = const.
    /// </summary>
    public static class PolarCellMapping {

        /// <summary>
        /// Parameters of the polar mapping of one cell, see <see cref="PolarCellMapping"/>.
        /// </summary>
        public struct Parameters {

            /// <summary>
            /// x-coordinate of the pole
            /// </summary>
            public double PoleX;

            /// <summary>
            /// y-coordinate of the pole
            /// </summary>
            public double PoleY;

            /// <summary>
            /// radius at ξ = -1
            /// </summary>
            public double R0;

            /// <summary>
            /// radius at ξ = 1 minus radius at ξ = -1 (may be negative)
            /// </summary>
            public double DeltaR;

            /// <summary>
            /// angle at η = -1
            /// </summary>
            public double Phi0;

            /// <summary>
            /// angle at η = 1 minus angle at η = -1 (may be negative), |ΔΦ| &lt; π
            /// </summary>
            public double DeltaPhi;

            /// <summary>
            /// 3D only: z at ζ = -1
            /// </summary>
            public double Z0;

            /// <summary>
            /// 3D only: z at ζ = 1 minus z at ζ = -1 (may be negative)
            /// </summary>
            public double DeltaZ;
        }

        /// <summary>
        /// relative tolerance for the checks that the vertices describe a polar cell
        /// </summary>
        const double GeometryTolerance = 1.0e-8;

        static int[] s_VertexRows2D;
        static int[] s_VertexRows3D;

        /// <summary>
        /// For the reference vertex with index i (in 2D: (ξ, η) = (-1,-1), (1,-1), (-1,1), (1,1);
        /// in 3D: the same order at ζ = -1, followed by the same order at ζ = 1),
        /// the corresponding row in <see cref="Element.TransformationParams"/>.
        /// </summary>
        static int[] VertexRows(int D) {
            if (D == 2)
                return LazyInitializer.EnsureInitialized(ref s_VertexRows2D, () => FindVertexRows(Square.Instance, CellType.Square_Polar));
            else
                return LazyInitializer.EnsureInitialized(ref s_VertexRows3D, () => FindVertexRows(Cube.Instance, CellType.Cube_Polar));
        }

        static int[] FindVertexRows(RefElement Kref, CellType type) {
            int D = Kref.SpatialDimension;
            NodeSet Nodes = Kref.GetInterpolationNodes(type);
            int NoOfVertices = 1 << D;
            int[] rows = new int[NoOfVertices];
            for (int iVtx = 0; iVtx < NoOfVertices; iVtx++) {
                rows[iVtx] = -1;
                for (int k = 0; k < Nodes.NoOfNodes; k++) {
                    double dist = 0;
                    for (int d = 0; d < D; d++) {
                        double vtx_d = ((iVtx >> d) & 1) != 0 ? 1.0 : -1.0; // bit d of the vertex index: coordinate d is +1
                        dist += Math.Abs(Nodes[k, d] - vtx_d);
                    }
                    if (dist < 1.0e-12)
                        rows[iVtx] = k;
                }
                if (rows[iVtx] < 0)
                    throw new ApplicationException("internal error: vertex " + iVtx + " not found among the interpolation nodes.");
            }
            return rows;
        }

        /// <summary>
        /// the angle <paramref name="phi"/>, shifted by a multiple of 2π into [-π, π]
        /// </summary>
        static double WrapAngle(double phi) {
            return phi - 2.0 * Math.PI * Math.Round(phi / (2.0 * Math.PI));
        }

        /// <summary>
        /// Computes the parameters of the polar mapping from the vertices of a cell,
        /// and checks that the vertices describe a polar cell.
        /// </summary>
        /// <param name="TransformationParams">the vertices of the cell, see <see cref="Element.TransformationParams"/></param>
        public static Parameters GetParameters(MultidimensionalArray TransformationParams) {
            var V = TransformationParams;
            int D = V.Dimension == 2 ? V.GetLength(1) : -1;
            if ((D != 2 && D != 3) || V.GetLength(0) != (1 << D))
                throw new ArgumentException("polar cell: expecting the 4 vertices of a 2D cell (4x2 array) or the 8 vertices of a 3D cell (8x3 array).");
            int[] rows = VertexRows(D);

            // the polar sector in the (x, y)-plane, from the vertices at ζ = -1 (resp. from all vertices in 2D)
            Parameters p = GetPolarParameters(
                V[rows[0], 0], V[rows[0], 1], V[rows[1], 0], V[rows[1], 1],
                V[rows[2], 0], V[rows[2], 1], V[rows[3], 0], V[rows[3], 1]);

            if (D == 3) {
                // the cell is the extrusion of this sector in z-direction
                p.Z0 = V[rows[0], 2];
                double Z1 = V[rows[4], 2];
                p.DeltaZ = Z1 - p.Z0;
                double tol = GeometryTolerance * Math.Max(Math.Max(Math.Abs(p.R0), Math.Abs(p.R0 + p.DeltaR)), Math.Abs(p.DeltaZ));
                if (Math.Abs(p.DeltaZ) <= tol)
                    throw new ArgumentException("polar cell: degenerate, zero extent in z-direction.");
                for (int iVtx = 0; iVtx < 4; iVtx++) {
                    int iBottom = rows[iVtx], iTop = rows[iVtx + 4];
                    if (Math.Abs(V[iBottom, 0] - V[iTop, 0]) > tol || Math.Abs(V[iBottom, 1] - V[iTop, 1]) > tol)
                        throw new ArgumentException("polar cell: the edges in ζ-direction must be parallel to the z-axis.");
                    if (Math.Abs(V[iBottom, 2] - p.Z0) > tol || Math.Abs(V[iTop, 2] - Z1) > tol)
                        throw new ArgumentException("polar cell: the faces at ζ = ±1 must be planes z = const.");
                }
            } else {
                p.Z0 = 0.0;
                p.DeltaZ = 0.0;
            }
            return p;
        }

        /// <summary>
        /// The parameters of a 2D annular sector, from its vertices v0 = (ξ, η) = (-1,-1), v1 = (1,-1), v2 = (-1,1), v3 = (1,1).
        /// </summary>
        static Parameters GetPolarParameters(double v0x, double v0y, double v1x, double v1y, double v2x, double v2y, double v3x, double v3y) {

            // the radial edges, v0 -> v1 (at η = -1) and v2 -> v3 (at η = 1), intersect at the pole:
            // v0 + s·d1 = v2 + t·d2
            double d1x = v1x - v0x, d1y = v1y - v0y;
            double d2x = v3x - v2x, d2y = v3y - v2y;
            double cross = d1x * d2y - d1y * d2x;
            if (Math.Abs(cross) <= 1.0e-12 * Math.Sqrt((d1x * d1x + d1y * d1y) * (d2x * d2x + d2y * d2y)))
                throw new ArgumentException("polar cell: the radial edges (at η = ±1) are parallel, i.e. there is no pole.");
            double s = ((v2x - v0x) * d2y - (v2y - v0y) * d2x) / cross;

            Parameters p = default;
            p.PoleX = v0x + s * d1x;
            p.PoleY = v0y + s * d1y;

            // vertices relative to the pole
            double a0x = v0x - p.PoleX, a0y = v0y - p.PoleY;
            double a1x = v1x - p.PoleX, a1y = v1y - p.PoleY;
            double a2x = v2x - p.PoleX, a2y = v2y - p.PoleY;
            double a3x = v3x - p.PoleX, a3y = v3y - p.PoleY;
            double r0 = Math.Sqrt(a0x * a0x + a0y * a0y);
            double r1 = Math.Sqrt(a1x * a1x + a1y * a1y);
            double r2 = Math.Sqrt(a2x * a2x + a2y * a2y);
            double r3 = Math.Sqrt(a3x * a3x + a3y * a3y);

            double tol = GeometryTolerance * Math.Max(Math.Max(r0, r1), Math.Max(r2, r3));
            if (Math.Abs(r0 - r2) > tol || Math.Abs(r1 - r3) > tol)
                throw new ArgumentException("polar cell: the vertices do not lie on two circles around the pole (expected: arcs at ξ = ±1, radial edges at η = ±1).");
            if (a0x * a1x + a0y * a1y <= 0 || a2x * a3x + a2y * a3y <= 0)
                throw new ArgumentException("polar cell: the cell contains the pole.");

            p.R0 = 0.5 * (r0 + r2);
            p.DeltaR = 0.5 * (r1 + r3) - p.R0;
            if (Math.Abs(p.DeltaR) <= tol)
                throw new ArgumentException("polar cell: degenerate, both arcs have the same radius.");

            p.Phi0 = Math.Atan2(a0y, a0x);
            p.DeltaPhi = WrapAngle(Math.Atan2(a2y, a2x) - p.Phi0);
            return p;
        }

        /// <summary>
        /// Transformation from reference to physical coordinates.
        /// </summary>
        /// <param name="TransformationParams">the vertices of the cell, see <see cref="Element.TransformationParams"/></param>
        /// <param name="LocalNodes">input: nodes in reference coordinates; 1st index: node; 2nd index: spatial direction</param>
        /// <param name="GlobalNodes">output: nodes in physical coordinates; 1st index: node; 2nd index: spatial direction</param>
        public static void TransformLocal2Global(MultidimensionalArray TransformationParams, MultidimensionalArray LocalNodes, MultidimensionalArray GlobalNodes) {
            Parameters p = GetParameters(TransformationParams);
            int K = LocalNodes.GetLength(0);
            int D = TransformationParams.GetLength(1);
            if (GlobalNodes.GetLength(0) != K)
                throw new ArgumentException("mismatch in number of nodes.");

            for (int k = 0; k < K; k++) {
                double r = p.R0 + 0.5 * p.DeltaR * (1.0 + LocalNodes[k, 0]);
                double phi = p.Phi0 + 0.5 * p.DeltaPhi * (1.0 + LocalNodes[k, 1]);
                GlobalNodes[k, 0] = p.PoleX + r * Math.Cos(phi);
                GlobalNodes[k, 1] = p.PoleY + r * Math.Sin(phi);
                if (D == 3)
                    GlobalNodes[k, 2] = p.Z0 + 0.5 * p.DeltaZ * (1.0 + LocalNodes[k, 2]);
            }
        }

        /// <summary>
        /// Jacobian of the transformation from reference to physical coordinates.
        /// </summary>
        /// <param name="TransformationParams">the vertices of the cell, see <see cref="Element.TransformationParams"/></param>
        /// <param name="LocalNodes">input: nodes in reference coordinates; 1st index: node; 2nd index: spatial direction</param>
        /// <param name="Jacobian">
        /// output: 1st index: node; 2nd index: physical direction d; 3rd index: reference direction e;
        /// entry: ∂x_d/∂ξ_e
        /// </param>
        public static void EvaluateJacobian(MultidimensionalArray TransformationParams, MultidimensionalArray LocalNodes, MultidimensionalArray Jacobian) {
            Parameters p = GetParameters(TransformationParams);
            int K = LocalNodes.GetLength(0);
            int D = TransformationParams.GetLength(1);
            if (Jacobian.GetLength(0) != K)
                throw new ArgumentException("mismatch in number of nodes.");

            for (int k = 0; k < K; k++) {
                double r = p.R0 + 0.5 * p.DeltaR * (1.0 + LocalNodes[k, 0]);
                double phi = p.Phi0 + 0.5 * p.DeltaPhi * (1.0 + LocalNodes[k, 1]);
                double cos = Math.Cos(phi);
                double sin = Math.Sin(phi);
                Jacobian[k, 0, 0] = 0.5 * p.DeltaR * cos;
                Jacobian[k, 1, 0] = 0.5 * p.DeltaR * sin;
                Jacobian[k, 0, 1] = -0.5 * p.DeltaPhi * r * sin;
                Jacobian[k, 1, 1] = 0.5 * p.DeltaPhi * r * cos;
                if (D == 3) {
                    Jacobian[k, 2, 0] = 0.0;
                    Jacobian[k, 2, 1] = 0.0;
                    Jacobian[k, 0, 2] = 0.0;
                    Jacobian[k, 1, 2] = 0.0;
                    Jacobian[k, 2, 2] = 0.5 * p.DeltaZ;
                }
            }
        }

        /// <summary>
        /// Closed-form inverse of <see cref="TransformLocal2Global"/>, also for points outside of the cell,
        /// as long as they are not at the pole (resp. on the axis) and their angle deviates by less than π from the center angle of the cell.
        /// </summary>
        /// <param name="TransformationParams">the vertices of the cell, see <see cref="Element.TransformationParams"/></param>
        /// <param name="GlobalNodes">input: nodes in physical coordinates; 1st index: node; 2nd index: spatial direction</param>
        /// <param name="LocalNodes">output: nodes in reference coordinates; 1st index: node; 2nd index: spatial direction</param>
        public static void TransformGlobal2Local(MultidimensionalArray TransformationParams, MultidimensionalArray GlobalNodes, MultidimensionalArray LocalNodes) {
            Parameters p = GetParameters(TransformationParams);
            int K = GlobalNodes.GetLength(0);
            int D = TransformationParams.GetLength(1);
            if (LocalNodes.GetLength(0) != K)
                throw new ArgumentException("mismatch in number of nodes.");
            double PhiCenter = p.Phi0 + 0.5 * p.DeltaPhi;

            for (int k = 0; k < K; k++) {
                double dx = GlobalNodes[k, 0] - p.PoleX;
                double dy = GlobalNodes[k, 1] - p.PoleY;
                double r = Math.Sqrt(dx * dx + dy * dy);
                // angle relative to the center angle of the cell, in [-π, π], i.e. the branch cut of atan2 is never inside the cell
                double dPhi = WrapAngle(Math.Atan2(dy, dx) - PhiCenter);
                LocalNodes[k, 0] = 2.0 * (r - p.R0) / p.DeltaR - 1.0;
                LocalNodes[k, 1] = 2.0 * dPhi / p.DeltaPhi;
                if (D == 3)
                    LocalNodes[k, 2] = 2.0 * (GlobalNodes[k, 2] - p.Z0) / p.DeltaZ - 1.0;
            }
        }

        /// <summary>
        /// Adds the cell to the bounding box <paramref name="bb"/>: the vertices, and the points where the arcs are extremal in x or y
        /// (i.e. where they cross the coordinate axes through the pole); this is the exact bounding box,
        /// while the vertices alone miss the bulge of the arcs.
        /// </summary>
        /// <param name="TransformationParams">the vertices of the cell, see <see cref="Element.TransformationParams"/></param>
        /// <param name="bb">bounding box to which the points are added</param>
        public static void AddToBoundingBox(MultidimensionalArray TransformationParams, BoundingBox bb) {
            Parameters p = GetParameters(TransformationParams);
            int D = TransformationParams.GetLength(1);
            double PhiMin = Math.Min(p.Phi0, p.Phi0 + p.DeltaPhi);
            double PhiMax = Math.Max(p.Phi0, p.Phi0 + p.DeltaPhi);
            double QuarterTurn = 0.5 * Math.PI;

            void AddPoint(double R, double phi) {
                double x = p.PoleX + R * Math.Cos(phi);
                double y = p.PoleY + R * Math.Sin(phi);
                if (D == 3) {
                    bb.AddPoint(x, y, p.Z0);
                    bb.AddPoint(x, y, p.Z0 + p.DeltaZ);
                } else {
                    bb.AddPoint(x, y);
                }
            }

            foreach (double R in new[] { p.R0, p.R0 + p.DeltaR }) {
                AddPoint(R, PhiMin);
                AddPoint(R, PhiMax);
                for (double k = Math.Ceiling(PhiMin / QuarterTurn); k * QuarterTurn <= PhiMax; k++)
                    AddPoint(R, k * QuarterTurn);
            }
        }
    }
}
