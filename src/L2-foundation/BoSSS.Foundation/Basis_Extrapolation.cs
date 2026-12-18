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
using System.Diagnostics;
using System.Linq;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Quadrature;
using ilPSP;
using ilPSP.Tracing;
using ilPSP.Utils;

namespace BoSSS.Foundation {

    public partial class Basis {

        /// <summary>
        /// Basis transformation between cells, required e.g. for cell agglomeration
        /// </summary>
        /// <param name="CellPairs">
        /// - 1st index: list of cells 
        /// - 2nd index: in {0, 1}
        /// </param>
        /// <param name="M">
        /// - 1st index: corresponds with 1st index of <paramref name="CellPairs"/>
        /// - 2nd index: matrix row index 
        /// - 3rd index: matrix column index
        /// </param>
        /// <param name="Minv">the inverse of <paramref name="M"/></param>
        /// <remarks>
        /// Let $K_j$ and $K_i$ be two different cells with a linear-affine 
        /// transformation to the reference element.
        /// Here, $j$=<paramref name="CellPairs"/>[a,0] and $i$=<paramref name="CellPairs"/>[a,1]. 
        /// The DG-basis in these cells can uniquely be represented as
        /// \[ 
        /// \phi_{j n} (\underline{x}) = p_n (\underline{x}) \underline{1}_{K_j} (\underline{x})
        /// \textrm{ and }
        /// \phi_{i m} (\underline{x}) = q_m (\underline{x}) \underline{1}_{K_i} (\underline{x})
        /// \]
        /// where $\underline{1}_X$ denotes the characteristic function for set $X$
        /// and $p_n$  and $p_m$  are polynomials.
        /// 
        /// Then, for the output $M$ =<paramref name="M"/>[a,-,-] fulfills
        /// \[ 
        /// \phi_{j n} + \sum_{m} M_{m n} \phi_{i m}
        /// =
        /// p_n \underline{1}_{K_j \cup K_i}
        /// \]
        ///
        /// For nonlinear cells, $p_n$ is a polynomial in the reference coordinates of $K_j$, which is no polynomial
        /// in the reference coordinates of $K_i$; then, $M$ is the L2 projection of $p_n$ onto the basis of $K_i$,
        /// i.e. the identity above is only approximately fulfilled (for affine-linear cells, the projection is exact).
        /// The projection is also exact for polar cells (<see cref="Grid.RefElements.CellType.Square_Polar"/>, <see cref="Grid.RefElements.CellType.Cube_Polar"/>)
        /// with the same pole resp. axis: there, r, φ (relative to the cell, also across φ = 0 resp. 2π, see
        /// <see cref="Grid.Classic.PolarCellMapping.TransformGlobal2Local"/>) and z are affine-linear in the reference coordinates, i.e. the reference
        /// coordinates of $K_j$ and $K_i$ are related affine-linearly, $p_n$ is a polynomial of the same degree in the reference coordinates
        /// of $K_i$, and the quadrature is exact, since the Jacobian determinant is linear.
        /// The mapping of $K_j$ is evaluated outside of its reference element, which requires that it is
        /// well-behaved (invertible) on the neighbor cell $K_i$.
        /// The periodic transformation is not applied, i.e. for cells which are only neighbours across a periodic edge,
        /// $K_j$ is evaluated on the other side of the domain.
        /// </remarks>
        public void GetExtrapolationMatrices(int[,] CellPairs, MultidimensionalArray M, MultidimensionalArray Minv = null) {
            // turn of instrumentation:
            // this method is called on a per-cell basis, so instrumentation causes to much overhead.


            bool tracerStateBkup = false;

            if (ilPSP.Environment.InParallelSection == false) {
                tracerStateBkup = Tracer.InstrumentationSwitch;
                Tracer.InstrumentationSwitch = false;
            }


            var m_Context = this.GridDat;
            int N = this.Length;
            int Esub = CellPairs.GetLength(0);
            int JE = this.GridDat.iLogicalCells.Count;
            int J = this.GridDat.iLogicalCells.NoOfLocalUpdatedCells;

            if (CellPairs.GetLength(1) != 2)
                throw new ArgumentOutOfRangeException("second dimension is expected to be 2!");
            if (M.Dimension != 3)
                throw new ArgumentException();
            if (M.GetLength(0) != Esub)
                throw new ArgumentException();
            if (M.GetLength(1) != N || M.GetLength(2) != N)
                throw new ArgumentException();
            if (Minv != null) {
                if (Minv.GetLength(0) != Esub)
                    throw new ArgumentException();
                if (Minv.GetLength(1) != N || Minv.GetLength(2) != N)
                    throw new ArgumentException();
            }

            //MultidimensionalArray NodesGlobal = new MultidimensionalArray(3);
            //MultidimensionalArray Minv_tmp = MultidimensionalArray.Create(N, N);
            //MultidimensionalArray M_tmp = MultidimensionalArray.Create(N, N);
            //QuadRule basicQr = null;

            MultidimensionalArray _NodesGlobal = new MultidimensionalArray(3);
            MultidimensionalArray _Minv_tmp = MultidimensionalArray.Create(N, N);
            MultidimensionalArray _M_tmp = MultidimensionalArray.Create(N, N);
            QuadRule _basicQr = null;
            int _basicQrOrder = -1;

            // degree of the Jacobian determinant of cell j, see GridData.BasisData.Compute_OrthonormalizationTrafo
            int JacobiDetDegree(int j) {
                return GridDat.iGeomCells.GetRefElement(j).GetJacobianDeterminantDegree(GridDat.iGeomCells.GetCellType(j));
            }

            for (int esub = 0; esub < Esub; esub++) { // loop over the cell pairs...

                int jCell0 = CellPairs[esub, 0];
                int jCell1 = CellPairs[esub, 1];
                if (jCell0 < 0 || jCell0 >= JE)
                    throw new ArgumentOutOfRangeException("Cell index out of range.");
                if (jCell1 < 0 || jCell1 >= JE)
                    throw new ArgumentOutOfRangeException("Cell index out of range.");
                if (jCell0 >= J && jCell1 >= J)
                    throw new ArgumentOutOfRangeException("At least one of the two cells must be locally updated.");

                bool swap;
                if (jCell1 >= J) {
                    //if(true) {
                    swap = true;
                    int a = jCell0;
                    jCell0 = jCell1;
                    jCell1 = a;
                } else {
                    swap = false;
                }

                // nonlinear cells: the extrapolation is only an L2 projection, see remarks
                bool AffineLinearPair = m_Context.iGeomCells.IsCellAffineLinear(jCell0) && m_Context.iGeomCells.IsCellAffineLinear(jCell1);



                //Scales very badly:
                //var cellMask = new CellMask(m_Context, new[] { new Chunk() { i0 = jCell0, Len = 1 } }, MaskType.Geometrical);
                //var QuadRule = (new CellQuadratureScheme(true, cellMask)).Compile(m_Context, this.Degree * 2);

                /*{
                    Debug.Assert(jCell0 < J);

                    // compile a quadrature rule:
                    // -----------------------------------------------
                    // Don't use the CellQuadratureScheme, because to date this costs in the order of number of cells
                    // due to cell mask operations. 
                    // For the construction of the aggregation grid basis, this causes a quadratic runtime behavior.
                    var quadRule = new CompositeQuadRule<QuadRule>();
                    var Kref0 = GridDat.iGeomCells.GetRefElement(jCell0);
                    if (basicQr == null || !object.ReferenceEquals(basicQr.Nodes.RefElement, Kref0))
                        basicQr = Kref0.GetQuadratureRule(2 * this.Degree);
                    quadRule.chunkRulePairs.Add(new ChunkRulePair<QuadRule>(
                        Chunk.GetSingleElementChunk(jCell0),
                        basicQr));

                    // we project the basis function from 'jCell1' onto 'jCell0'
                    CellQuadrature.GetQuadrature(new int[2] { N, N }, m_Context,
                        quadRule, // integrate over target cell
                        delegate (int i0, int Length, QuadRule QR, MultidimensionalArray _EvalResult) {
                            NodeSet nodes_Cell0 = QR.Nodes;
                            Debug.Assert(Length == 1);

                            NodesGlobal.Allocate(1, nodes_Cell0.GetLength(0), nodes_Cell0.GetLength(1));
                            m_Context.TransformLocal2Global(nodes_Cell0, jCell0, 1, NodesGlobal, 0);
                            var nodes_Cell1 = new NodeSet(GridDat.iGeomCells.GetRefElement(jCell1), nodes_Cell0.GetLength(0), nodes_Cell0.GetLength(1));
                            m_Context.TransformGlobal2Local(NodesGlobal.ExtractSubArrayShallow(0, -1, -1), nodes_Cell1, jCell1, null);
                            nodes_Cell1.LockForever();


                            var phi_0 = this.CellEval(nodes_Cell0, jCell0, 1).ExtractSubArrayShallow(0, -1, -1);
                            var phi_1 = this.CellEval(nodes_Cell1, jCell1, 1).ExtractSubArrayShallow(0, -1, -1);

                            var EvalResult = _EvalResult.ExtractSubArrayShallow(0, -1, -1, -1);

                            EvalResult.Multiply(1.0, phi_1, phi_0, 0.0, "kmn", "kn", "km");
                        },
                        //_SaveIntegrationResults:
                        delegate (int i0, int Length, MultidimensionalArray ResultsOfIntegration) {
                            Debug.Assert(Length == 1);

                            var res = ResultsOfIntegration.ExtractSubArrayShallow(0, -1, -1);
                            Minv_tmp.Clear();
                            Minv_tmp.Acc(1.0, res);
                        }).Execute();

                    // compute the inverse
                    Minv_tmp.InvertTo(M_tmp);
                }*/

                {
                    Debug.Assert(jCell1 < J);

                    // compile a quadrature rule:
                    // -----------------------------------------------
                    // Don't use the CellQuadratureScheme, because to date the compute costs are in the order of number of cells,
                    // due to cell mask operations. 
                    // For the construction of the aggregation grid basis, this causes a quadratic runtime behavior.
                    var _quadRule = new CompositeQuadRule<QuadRule>(null, GridDat);
                    //_quadRule.IntegrationMetric = new CellIntegrationMetric();
                    var Kref1 = GridDat.iGeomCells.GetRefElement(jCell1);
                    int quadOrder = 2 * this.Degree;
                    if (!AffineLinearPair) {
                        // as for the orthonormalization in nonlinear cells: degree of the Jacobian determinant + 2 * degree of the basis;
                        // not exact, since the basis functions of 'jCell0' are no polynomials in 'jCell1', but they are close to polynomials
                        // of degree 'this.Degree' as long as the mappings of both cells are close to affine-linear
                        quadOrder += Math.Max(JacobiDetDegree(jCell0), JacobiDetDegree(jCell1));
                    }
                    if (_basicQr == null || !object.ReferenceEquals(_basicQr.Nodes.RefElement, Kref1) || _basicQrOrder != quadOrder) {
                        _basicQr = Kref1.GetQuadratureRule(quadOrder);
                        _basicQrOrder = quadOrder;
                    }
                    _quadRule.chunkRulePairs.Add(new ChunkRulePair<QuadRule>(
                        Chunk.GetSingleElementChunk(jCell1),
                        _basicQr));

                    // we project the basis function from 'jCell0' onto 'jCell1'
                    var q = CellQuadrature.GetQuadrature(new int[2] { N, N }, m_Context,
                        _quadRule, // integrate over target cell
                        delegate (int i0, int Length, QuadRule QR, MultidimensionalArray _EvalResult) {
                            NodeSet nodes_Cell1 = QR.Nodes;
                            Debug.Assert(Length == 1);

                            _NodesGlobal.Allocate(1, nodes_Cell1.GetLength(0), nodes_Cell1.GetLength(1));
                            m_Context.TransformLocal2Global(nodes_Cell1, jCell1, 1, _NodesGlobal, 0);
                            var nodes_Cell0 = new NodeSet(GridDat.iGeomCells.GetRefElement(jCell1), nodes_Cell1.GetLength(0), nodes_Cell1.GetLength(1), false);
                            bool[] NewtonConvergence = AffineLinearPair ? null : new bool[nodes_Cell1.GetLength(0)];
                            m_Context.TransformGlobal2Local(_NodesGlobal.ExtractSubArrayShallow(0, -1, -1), nodes_Cell0, jCell0, NewtonConvergence);
                            if (NewtonConvergence != null && NewtonConvergence.Any(conv => !conv))
                                throw new ArithmeticException($"Extrapolation from nonlinear cell {jCell0} to cell {jCell1}: inverse mapping (Newton) did not converge.");
                            nodes_Cell0.LockForever();


                            var phi_0 = this.CellEval(nodes_Cell0, jCell0, 1).ExtractSubArrayShallow(0, -1, -1);
                            var phi_1 = this.CellEval(nodes_Cell1, jCell1, 1).ExtractSubArrayShallow(0, -1, -1);

                            var EvalResult = _EvalResult.ExtractSubArrayShallow(0, -1, -1, -1);

                            EvalResult.Multiply(1.0, phi_0, phi_1, 0.0, "kmn", "kn", "km");
                        },
                        /*_SaveIntegrationResults:*/
                        delegate (int i0, int Length, MultidimensionalArray ResultsOfIntegration) {
                            Debug.Assert(Length == 1);

                            var res = ResultsOfIntegration.ExtractSubArrayShallow(0, -1, -1);
                            _M_tmp.Clear();
                            _M_tmp.Acc(1.0, res);
                        });


                    q.Execute();


                    //// compute the inverse
                    //_M_tmp.InvertTo(_Minv_tmp);


                    //double _M_tmpErr = _M_tmp.Storage.L2Dist(M_tmp.Storage);
                    //double _Minv_tmpErr = _Minv_tmp.Storage.L2Dist(Minv_tmp.Storage);
                    //Console.WriteLine(_M_tmpErr + "\t" + _Minv_tmpErr);
                }




                // store
                if (!swap) {
                    M.ExtractSubArrayShallow(esub, -1, -1).AccMatrix(1.0, _M_tmp);
                    if (Minv != null) {
                        _M_tmp.InvertTo(_Minv_tmp);
                        Minv.ExtractSubArrayShallow(esub, -1, -1).AccMatrix(1.0, _Minv_tmp);
                    }
                } else {
                    _M_tmp.InvertTo(_Minv_tmp);
                    M.ExtractSubArrayShallow(esub, -1, -1).AccMatrix(1.0, _Minv_tmp);
                    if (Minv != null) {
                        Minv.ExtractSubArrayShallow(esub, -1, -1).AccMatrix(1.0, _M_tmp);
                    }
                }

            }



            if (ilPSP.Environment.InParallelSection == false) {
                Tracer.InstrumentationSwitch = tracerStateBkup; // restore previous state of tracer.
            }
        }

        /// <summary>
        /// Change-of-basis, in cell 0 
        /// </summary>
        /// <param name="jCell"></param>
        /// <param name="pl"></param>
        public MultidimensionalArray GetChangeofBasisMatrix(int jCell, PolynomialList pl) {
            var m_Context = this.GridDat;
            int N = this.Length;
            int M = pl.Count;
            int J = this.GridDat.iLogicalCells.NoOfLocalUpdatedCells;

            if (jCell < 0 || jCell >= J)
                throw new ArgumentOutOfRangeException("cell index out of range");
            MultidimensionalArray Mtx = MultidimensionalArray.Create(N, M);
            
            
            var cellMask = new CellMask(m_Context, new[] { new Chunk() { i0 = jCell, Len = 1 } }, MaskType.Geometrical);

            // we project the basis function from 'jCell1' onto 'jCell0'

            CellQuadrature.GetQuadrature(new int[2] { N, M }, m_Context,
                (new CellQuadratureScheme(true, cellMask)).Compile(m_Context, this.Degree + pl.MaxAbsoluteDegree), // integrate over target cell
                delegate (int i0, int Length, QuadRule QR, MultidimensionalArray _EvalResult) {
                    NodeSet nodes_Cell0 = QR.Nodes;
                    Debug.Assert(Length == 1);

                    //NodesGlobal.Allocate(1, nodes_Cell0.GetLength(0), nodes_Cell0.GetLength(1));
                    //m_Context.TransformLocal2Global(nodes_Cell0, jCell0, 1, NodesGlobal, 0);
                    //var nodes_Cell1 = new NodeSet(GridDat.iGeomCells.GetRefElement(jCell1), nodes_Cell0.GetLength(0), nodes_Cell0.GetLength(1));
                    //m_Context.TransformGlobal2Local(NodesGlobal.ExtractSubArrayShallow(0, -1, -1), nodes_Cell1, jCell1, null);
                    //nodes_Cell1.LockForever();

                    var phi_0 = this.CellEval(nodes_Cell0, jCell, 1).ExtractSubArrayShallow(0, -1, -1);
                    MultidimensionalArray R = MultidimensionalArray.Create(QR.NoOfNodes, pl.Count);
                    pl.Evaluate(nodes_Cell0, R);

                    var EvalResult = _EvalResult.ExtractSubArrayShallow(0, -1, -1, -1);
                    EvalResult.Multiply(1.0, R, phi_0, 0.0, "knm", "km", "kn");
                },
                delegate (int i0, int Length, MultidimensionalArray ResultsOfIntegration) {
                    Debug.Assert(Length == 1);

                    var res = ResultsOfIntegration.ExtractSubArrayShallow(0, -1, -1);
                    Mtx.Clear();
                    Mtx.Acc(1.0, res);
                }).Execute();

            return Mtx;
        }

    }
}
