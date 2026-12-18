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
using System.Collections;
using System.Globalization;
using System.Linq;
using System.Threading;
using ilPSP;
using ilPSP.Connectors.Matlab;
using MPI.Wrappers;
using NUnit.Framework;

namespace MPITest {

    /// <summary>
    /// Testing if MPI and some other base routines are working
    /// </summary>
    [TestFixture]
    public class Program {

        public static void Main(string[] args) {
            BoSSS.Solution.Application.InitMPI();
            Test();
            MPI.Wrappers.csMPI.Raw.mpiFinalize(); 
        }

   
        [Test]
        public static void Test() {
            TestAllreduce();
            TestLapack();
        }

        private static void TestAllreduce() {
            int rank;
            csMPI.Raw.Comm_Rank(csMPI.Raw._COMM.WORLD, out rank);

            int size;
            csMPI.Raw.Comm_Size(csMPI.Raw._COMM.WORLD, out size);

            ilPSP.Environment.StdoutOnlyOnRank0 = false;
            Console.WriteLine("Hello from " + rank + " of " + size + ".");



            int result = 0;
            unsafe {
                csMPI.Raw.Allreduce(
                    (IntPtr)(&rank),
                    (IntPtr)(&result),
                    1,
                    csMPI.Raw._DATATYPE.INT,
                    csMPI.Raw._OP.SUM,
                    csMPI.Raw._COMM.WORLD);
            }

            int expectedResult = Enumerable.Range(0, size).Sum();
            Assert.IsTrue(result == expectedResult);
        }

        /// <summary>
        /// MPIGatherO with a root different from 0 
        /// and on a communicator different from the world communicator
        /// (meaningful for at least 3 MPI processes).
        /// </summary>
        [Test]
        public static void MPIGatherO_RootAndComm() {
            csMPI.Raw.Comm_Rank(csMPI.Raw._COMM.WORLD, out int rank);
            csMPI.Raw.Comm_Size(csMPI.Raw._COMM.WORLD, out int size);

            // object of rank-dependent size, so that the sizes differ between ranks
            Func<int, string> MakeObj = r => new string((char)('a' + r), 3 + 2 * r);

            // (1) world communicator, root != 0
            {
                int root = size - 1;
                string[] res = MakeObj(rank).MPIGatherO(root, csMPI.Raw._COMM.WORLD);
                if(rank == root) {
                    Assert.IsNotNull(res);
                    Assert.AreEqual(size, res.Length);
                    for(int r = 0; r < size; r++)
                        Assert.AreEqual(MakeObj(r), res[r], "world comm, rank " + r);
                } else {
                    Assert.IsNull(res);
                }
            }

            // (2) sub-communicator which excludes world rank 0; root != 0 within the sub-communicator
            {
                int color = (rank == 0) ? 1 : 0;
                csMPI.Raw.CommSplit(csMPI.Raw._COMM.WORLD, color, rank, out MPI_Comm subComm);

                csMPI.Raw.Comm_Rank(subComm, out int subRank);
                csMPI.Raw.Comm_Size(subComm, out int subSize);
                Assert.AreEqual(color == 0 ? size - 1 : 1, subSize);

                int root = subSize - 1;
                string[] res = MakeObj(rank).MPIGatherO(root, subComm);
                if(color == 0 && subRank == root) {
                    Assert.IsNotNull(res);
                    Assert.AreEqual(subSize, res.Length);
                    for(int r = 0; r < subSize; r++)
                        Assert.AreEqual(MakeObj(r + 1), res[r], "sub comm, sub rank " + r); // sub rank r is world rank r+1
                } else if(color == 1) {
                    // world rank 0 is alone in its communicator
                    Assert.AreEqual(1, res.Length);
                    Assert.AreEqual(MakeObj(rank), res[0]);
                } else {
                    Assert.IsNull(res);
                }

                csMPI.Raw.Barrier(csMPI.Raw._COMM.WORLD);
            }
        }

        /// <summary>
        /// MPIAllGather (double, bool[]) and MPIOr/MPIAnd (BitArray) on a sub-communicator
        /// which excludes world rank 0; the empty BitArray must not fail.
        /// </summary>
        [Test]
        public static void MPICollectives_SubComm() {
            csMPI.Raw.Comm_Rank(csMPI.Raw._COMM.WORLD, out int rank);
            csMPI.Raw.Comm_Size(csMPI.Raw._COMM.WORLD, out int size);

            int color = (rank == 0) ? 1 : 0;
            csMPI.Raw.CommSplit(csMPI.Raw._COMM.WORLD, color, rank, out MPI_Comm subComm);
            csMPI.Raw.Comm_Rank(subComm, out int subRank);
            csMPI.Raw.Comm_Size(subComm, out int subSize);
            int n = (color == 0) ? size - 1 : 1;
            Assert.AreEqual(n, subSize);

            // sub rank r corresponds to world rank r + color-offset
            int WorldOf(int r) => (color == 0) ? r + 1 : 0;

            // (1) MPIAllGather of a double: must use subComm, not WORLD
            double[] dAll = ((double)rank).MPIAllGather(subComm);
            Assert.AreEqual(subSize, dAll.Length, "double allgather length");
            for(int r = 0; r < subSize; r++)
                Assert.AreEqual((double)WorldOf(r), dAll[r], "double allgather, sub rank " + r);

            // (2) MPIAllGather of bool[] (length 2 per rank)
            bool[] bIn = new bool[] { rank % 2 == 0, true };
            bool[] bAll = bIn.MPIAllGather(subComm);
            Assert.AreEqual(2 * subSize, bAll.Length, "bool allgather length");
            for(int r = 0; r < subSize; r++) {
                int wr = WorldOf(r);
                Assert.AreEqual(wr % 2 == 0, bAll[2 * r], "bool allgather, sub rank " + r);
                Assert.AreEqual(true, bAll[2 * r + 1], "bool allgather, sub rank " + r);
            }

            // (3) MPIOr on a BitArray: each sub rank sets its own bit
            var bOr = new BitArray(40);
            bOr[subRank] = true;
            bOr.MPIOr(subComm);
            for(int k = 0; k < 40; k++)
                Assert.AreEqual(k < subSize, bOr[k], "MPIOr bit " + k);

            // (4) MPIAnd on a BitArray: each sub rank clears its own bit
            var bAnd = new BitArray(40, true);
            bAnd[subRank] = false;
            bAnd.MPIAnd(subComm);
            for(int k = 0; k < 40; k++)
                Assert.AreEqual(!(k < subSize), bAnd[k], "MPIAnd bit " + k);

            // (5) empty BitArray: must not throw
            new BitArray(0).MPIOr(subComm);
            new BitArray(0).MPIAnd(subComm);

            csMPI.Raw.Barrier(csMPI.Raw._COMM.WORLD);
        }

        public static void TestLapack() {


            Random rnd = new Random();
            for(int n = 2; n < 50; n++) {

                var SomeMtx = MultidimensionalArray.Create(n, n);
                for(int i = 0; i < n; i++) {
                    for(int j = 0; j < n; j++) {
                        double r = rnd.NextDouble();
                        SomeMtx[i, j] += r;
                        SomeMtx[j, i] += r;
                    }
                }


                var eigs = SomeMtx.EigsSymm();

                var (EigVal, EigVec) = SomeMtx.EigenspaceSymm();
                
                var D = MultidimensionalArray.CreateDiagMtx(EigVal);

                var Test = EigVec.GEMM(D, EigVec.TransposeTo());
                Test.Acc(-1.0, SomeMtx);
                double err = Test.InfNorm();
                Assert.LessOrEqual(err, 1e-8);
            }

            

        }
    }
}
