/* =======================================================================
Copyright 2026 Technische Universitaet Darmstadt, Fachgebiet fuer Stroemungsdynamik (chair of fluid dynamics)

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
using System.Collections.Generic;
using System.Globalization;
using System.Runtime.InteropServices;
using System.Security;
using System.Text;
using MPI.Wrappers;
using MPI.Wrappers.Utils;

namespace ilPSP.LinSolvers.PETSc {

    /// <summary>
    /// PETSc functions used only to describe a failed solve, see <see cref="PETScFailureReport"/>.
    /// </summary>
    /// <remarks>
    /// Bound separately from <see cref="UnsafePETSc"/> to the library already loaded there:
    /// <see cref="DynLibLoader"/> rejects a library if one symbol is missing, and a PETSc build without
    /// one of these functions must still be usable for solving; only the failure report is then unavailable.
    /// </remarks>
    [SuppressUnmanagedCodeSecurity]
    internal sealed class UnsafePETScDiagnostics : DynLibLoader {

        [UnmanagedFunctionPointer(CallingConvention.Cdecl)]
        internal delegate int _GetHandle(IntPtr petscObject, out IntPtr result);
        [UnmanagedFunctionPointer(CallingConvention.Cdecl)]
        internal delegate int _GetInt(IntPtr petscObject, out int result);
        [UnmanagedFunctionPointer(CallingConvention.Cdecl)]
        internal delegate int _GetIntPair(IntPtr petscObject, out int first, out int second);
        [UnmanagedFunctionPointer(CallingConvention.Cdecl)]
        internal delegate int _GetSubKsps(IntPtr pc, out int localBlocks, out int firstBlock, out IntPtr subKsps);
        [UnmanagedFunctionPointer(CallingConvention.Cdecl)]
        internal delegate int _GetZeroPivot(IntPtr matrix, out double pivot, out int row);

        // field names are the PETSc symbol names
#pragma warning disable 649
        internal _GetHandle KSPGetType;
        internal _GetHandle PCGetType;
        internal _GetInt PCGetFailedReason;
        internal _GetInt PCMGGetLevels;
        internal _GetHandle PCMGGetCoarseSolve;
        internal _GetSubKsps PCBJacobiGetSubKSP;
        internal _GetHandle PCRedundantGetKSP;
        internal _GetHandle PCFactorGetMatrix;
        internal _GetHandle PCFactorGetMatSolverType;
        internal _GetInt MatFactorGetError;
        internal _GetZeroPivot MatFactorGetErrorZeroPivot;
        internal _GetIntPair MatGetSize;
#pragma warning restore 649

        internal UnsafePETScDiagnostics(UnsafePETSc owner) : base(owner, DynLibLoader.Identity) {
        }
    }

    /// <summary>
    /// MUMPS-specific PETSc functions for <see cref="PETScFailureReport"/>; only present in PETSc builds with MUMPS.
    /// </summary>
    [SuppressUnmanagedCodeSecurity]
    internal sealed class UnsafePETScMumps : DynLibLoader {

        [UnmanagedFunctionPointer(CallingConvention.Cdecl)]
        internal delegate int _GetEntry(IntPtr factorMatrix, int index, out int value);

        // field names are the PETSc symbol names
#pragma warning disable 649
        internal _GetEntry MatMumpsGetInfog;
        internal _GetEntry MatMumpsGetInfo;
        internal _GetEntry MatMumpsGetIcntl;
#pragma warning restore 649

        internal UnsafePETScMumps(UnsafePETSc owner) : base(owner, DynLibLoader.Identity) {
        }
    }

    /// <summary>
    /// Describes which part of a PETSc solver failed, e.g. which level and block of a multigrid preconditioner and
    /// which factorization error occurred, after a solve ended with a preconditioner failure or a non-finite residual.
    /// </summary>
    /// <remarks>
    /// PETSc only reports the outermost reason, e.g. <c>DIVERGED_PC_FAILED</c> with <c>SUBPC_ERROR</c>;
    /// the failed factorization (UMFPACK, MUMPS, PETSc's own LU, ...) is several levels below and often on one MPI rank only.
    /// The report walks the KSP/PC tree (<c>mg</c>, <c>asm</c>, <c>bjacobi</c>, <c>redundant</c>, factorizations) on every
    /// rank and gathers the findings on rank 0.
    /// </remarks>
    internal static class PETScFailureReport {

        /// <summary>PETSc <c>KSP_DIVERGED_PC_FAILED</c>.</summary>
        internal const int KspDivergedPcFailed = -11;

        /// <summary>PETSc <c>KSP_DIVERGED_NANORINF</c>.</summary>
        internal const int KspDivergedNanOrInf = -9;

        const int KspDivergedIts = -3;

        // Names checked against PETSc 3.26.0 (KSPConvergedReasons, PCFailedReasons); the numeric value is always printed too.
        static readonly Dictionary<int, string> s_KspReasonNames = new Dictionary<int, string> {
            { -11, "DIVERGED_PC_FAILED" }, { -10, "DIVERGED_INDEFINITE_MAT" }, { -9, "DIVERGED_NANORINF" },
            { -8, "DIVERGED_INDEFINITE_PC" }, { -7, "DIVERGED_NONSYMMETRIC" }, { -6, "DIVERGED_BREAKDOWN_BICG" },
            { -5, "DIVERGED_BREAKDOWN" }, { -4, "DIVERGED_DTOL" }, { -3, "DIVERGED_ITS" }, { -2, "DIVERGED_NULL" },
            { 0, "CONVERGED_ITERATING" }, { 1, "CONVERGED_RTOL_NORMAL_EQUATIONS" }, { 2, "CONVERGED_RTOL" },
            { 3, "CONVERGED_ATOL" }, { 4, "CONVERGED_ITS" }, { 5, "CONVERGED_NEG_CURVE" }, { 6, "CONVERGED_STEP_LENGTH" },
            { 7, "CONVERGED_HAPPY_BREAKDOWN" }, { 8, "CONVERGED_USER" }, { 9, "CONVERGED_ATOL_NORMAL_EQUATIONS" }
        };

        static readonly Dictionary<int, string> s_PcFailedReasonNames = new Dictionary<int, string> {
            { -1, "SETUP_ERROR" }, { 0, "NOERROR" }, { 1, "FACTOR_STRUCT_ZEROPIVOT" }, { 2, "FACTOR_NUMERIC_ZEROPIVOT" },
            { 3, "FACTOR_OUTMEMORY" }, { 4, "FACTOR_OTHER" }, { 5, "INCONSISTENT_RHS" }, { 6, "SUBPC_ERROR" }
        };

        static readonly Dictionary<int, string> s_MatFactorErrorNames = new Dictionary<int, string> {
            { 0, "NOERROR" }, { 1, "STRUCT_ZEROPIVOT" }, { 2, "NUMERIC_ZEROPIVOT" }, { 3, "OUTMEMORY" }, { 4, "OTHER" }
        };

        static readonly object s_Lock = new object();
        static bool s_BindingsLoaded;
        static UnsafePETScDiagnostics s_Diagnostics;
        static UnsafePETScMumps s_Mumps;
        static string s_DiagnosticsUnavailableReason;

        /// <summary>Name and value of a PETSc <c>KSPConvergedReason</c>.</summary>
        internal static string KspReasonName(int reason) {
            return Name(s_KspReasonNames, reason);
        }

        static string Name(Dictionary<int, string> names, int value) {
            return names.TryGetValue(value, out string name)
                ? $"{value} ({name})"
                : value.ToString(CultureInfo.InvariantCulture);
        }

        static void EnsureBindings(UnsafePETSc native) {
            lock(s_Lock) {
                if(s_BindingsLoaded)
                    return;
                s_Diagnostics = DynLibLoader.TryLoad(() => new UnsafePETScDiagnostics(native), out string reason);
                if(reason != null)
                    s_DiagnosticsUnavailableReason = reason.Split('\n')[0].Trim();
                s_Mumps = DynLibLoader.TryLoad(() => new UnsafePETScMumps(native), out _);
                s_BindingsLoaded = true;
            }
        }

        /// <summary>
        /// Creates the report; collective on <paramref name="comm"/>.
        /// </summary>
        /// <returns>the report on rank 0, null on all other ranks</returns>
        internal static string Create(UnsafePETSc native, IntPtr ksp, MPI_Comm comm, int outerReason, double residualNorm) {
            csMPI.Raw.Comm_Rank(comm, out int rank);
            csMPI.Raw.Comm_Size(comm, out int size);

            string[] localLines;
            int localFailures;
            try {
                EnsureBindings(native);
                if(s_Diagnostics == null) {
                    localLines = rank == 0
                        ? new[] { "[r0] report unavailable, PETSc diagnostic functions not found: " + s_DiagnosticsUnavailableReason }
                        : Array.Empty<string>();
                    localFailures = 0;
                } else {
                    var walker = new Walker(native, s_Diagnostics, s_Mumps, rank, verbose: rank == 0);
                    walker.Ksp(ksp, "outer", 0);
                    localLines = walker.Lines.ToArray();
                    localFailures = walker.NoOfFailedObjects;
                }
            } catch(Exception e) {
                localLines = new[] { $"[r{rank}] report incomplete: {e.GetType().Name}: {e.Message}" };
                localFailures = 0;
            }

            // collective part: every rank reaches this point, whatever happened above
            string[][] allLines = localLines.MPIGatherO(0, comm);
            int[] allFailures = localFailures.MPIGatherO(0, comm);
            if(rank != 0)
                return null;

            var report = new StringBuilder();
            report.AppendLine("==================== PETSc failure report ====================");
            report.AppendLine($"{GetVersion(native)}; outer KSP reason {KspReasonName(outerReason)}, residual {residualNorm.ToString("R", CultureInfo.InvariantCulture)}, {size} MPI rank(s).");
            report.AppendLine("Lines marked '**' belong to failed objects; rank 0 also lists its objects which did not fail.");
            int totalFailures = 0;
            for(int r = 0; r < allLines.Length; r++) {
                totalFailures += allFailures[r];
                foreach(string line in allLines[r])
                    report.AppendLine(line);
            }
            if(totalFailures == 0)
                report.AppendLine("No KSP, PC or factorization below the outer KSP has a failure flag set on any rank. "
                    + "PETSc does not flag every failure: e.g. a singular UMFPACK factorization only produces NaN/Inf (DIVERGED_NANORINF), checked with PETSc 3.26.0.");
            report.Append("==============================================================");
            return report.ToString();
        }

        static string GetVersion(UnsafePETSc native) {
            try {
                var buffer = new byte[256];
                if(native.GetVersion(buffer, (UIntPtr)buffer.Length) != 0)
                    return "PETSc (version unknown)";
                int length = Array.IndexOf(buffer, (byte)0);
                return Encoding.ASCII.GetString(buffer, 0, length < 0 ? buffer.Length : length).Trim();
            } catch(Exception) {
                return "PETSc (version unknown)";
            }
        }

        /// <summary>
        /// Walks the KSP/PC tree of one rank; only rank-local PETSc calls, no communication.
        /// </summary>
        sealed class Walker {
            const int MaxDepth = 8;
            readonly UnsafePETSc m_Native;
            readonly UnsafePETScDiagnostics m_Diag;
            readonly UnsafePETScMumps m_Mumps;
            readonly string m_RankTag;
            readonly bool m_Verbose;

            internal readonly List<string> Lines = new List<string>();

            /// <summary>Failed objects below the outer KSP/PC, i.e. without the outer one, which is known to have failed.</summary>
            internal int NoOfFailedObjects;

            internal Walker(UnsafePETSc native, UnsafePETScDiagnostics diag, UnsafePETScMumps mumps, int rank, bool verbose) {
                m_Native = native;
                m_Diag = diag;
                m_Mumps = mumps;
                m_RankTag = $"[r{rank}]";
                m_Verbose = verbose;
            }

            void Add(string path, string text, bool failed, bool isOuter = false) {
                if(failed && !isOuter)
                    NoOfFailedObjects++;
                if(failed || m_Verbose)
                    Lines.Add($"{(failed ? "**" : "  ")} {m_RankTag} {path}: {text}");
            }

            bool Call(int errorCode, string function, string path) {
                if(errorCode == 0)
                    return true;
                Lines.Add($"   {m_RankTag} {path}: {function} failed with PETSc error code {errorCode}");
                return false;
            }

            static string Str(IntPtr text) {
                return text == IntPtr.Zero ? "(none)" : Marshal.PtrToStringAnsi(text);
            }

            internal void Ksp(IntPtr ksp, string path, int depth) {
                if(ksp == IntPtr.Zero || depth > MaxDepth)
                    return;
                string kspType = Call(m_Diag.KSPGetType(ksp, out IntPtr kspTypeName), "KSPGetType", path) ? Str(kspTypeName) : "?";
                int kspReason = 0;
                Call(m_Native.GetKspConvergedReason(ksp, out kspReason), "KSPGetConvergedReason", path);
                if(!Call(m_Native.GetKspPreconditioner(ksp, out IntPtr pc), "KSPGetPC", path))
                    return;
                string pcType = Call(m_Diag.PCGetType(pc, out IntPtr pcTypeName), "PCGetType", path) ? Str(pcTypeName) : "?";
                int pcReason = 0;
                Call(m_Diag.PCGetFailedReason(pc, out pcReason), "PCGetFailedReason", path);

                bool failed = (kspReason < 0 && kspReason != KspDivergedIts) || pcReason != 0;
                Add(path, $"KSP {kspType}, reason {Name(s_KspReasonNames, kspReason)}; PC {pcType}, failed reason {Name(s_PcFailedReasonNames, pcReason)}", failed, isOuter: depth == 0);

                switch(pcType) {
                    case "mg":
                        Multigrid(pc, path, depth);
                        break;
                    case "asm":
                    case "bjacobi":
                        Blocks(pc, pcType, path, depth);
                        break;
                    case "redundant":
                        if(Call(m_Diag.PCRedundantGetKSP(pc, out IntPtr innerKsp), "PCRedundantGetKSP", path))
                            Ksp(innerKsp, path + " > redundant", depth + 1);
                        break;
                    case "lu":
                    case "ilu":
                    case "cholesky":
                    case "icc":
                        Factorization(pc, path, pcReason);
                        break;
                }
            }

            void Multigrid(IntPtr pc, string path, int depth) {
                if(!Call(m_Diag.PCMGGetLevels(pc, out int levels), "PCMGGetLevels", path))
                    return;
                // PETSc numbering: level 0 is the coarsest, levels - 1 the finest
                for(int level = levels - 1; level >= 0; level--) {
                    if(level == 0) {
                        if(Call(m_Diag.PCMGGetCoarseSolve(pc, out IntPtr coarseKsp), "PCMGGetCoarseSolve", path))
                            Ksp(coarseKsp, $"{path} > mg level 0 (coarse solve)", depth + 1);
                    } else {
                        if(Call(m_Native.GetPcMgSmoother(pc, level, out IntPtr smoother), "PCMGGetSmoother", path))
                            Ksp(smoother, $"{path} > mg level {level} (smoother{(level == levels - 1 ? ", finest" : "")})", depth + 1);
                    }
                }
            }

            void Blocks(IntPtr pc, string pcType, string path, int depth) {
                int localBlocks, firstBlock;
                IntPtr subKsps;
                bool ok = pcType == "asm"
                    ? Call(m_Native.GetPcAsmSubKsps(pc, out localBlocks, out firstBlock, out subKsps), "PCASMGetSubKSP", path)
                    : Call(m_Diag.PCBJacobiGetSubKSP(pc, out localBlocks, out firstBlock, out subKsps), "PCBJacobiGetSubKSP", path);
                if(!ok || subKsps == IntPtr.Zero)
                    return;
                for(int i = 0; i < localBlocks; i++)
                    Ksp(Marshal.ReadIntPtr(subKsps, i * IntPtr.Size), $"{path} > {pcType} block {firstBlock + i}", depth + 1);
            }

            void Factorization(IntPtr pc, string path, int pcReason) {
                string solverType = Call(m_Diag.PCFactorGetMatSolverType(pc, out IntPtr solverTypeName), "PCFactorGetMatSolverType", path) ? Str(solverTypeName) : "?";
                if(!Call(m_Diag.PCFactorGetMatrix(pc, out IntPtr factor), "PCFactorGetMatrix", path) || factor == IntPtr.Zero)
                    return;

                var text = new StringBuilder($"factorization {solverType}");
                if(Call(m_Diag.MatGetSize(factor, out int rows, out int columns), "MatGetSize", path))
                    text.Append($", {rows}x{columns}");
                int factorError = 0;
                if(Call(m_Diag.MatFactorGetError(factor, out factorError), "MatFactorGetError", path)) {
                    text.Append($", error {Name(s_MatFactorErrorNames, factorError)}");
                    if(factorError == 1 || factorError == 2) {
                        if(Call(m_Diag.MatFactorGetErrorZeroPivot(factor, out double pivot, out int row), "MatFactorGetErrorZeroPivot", path))
                            text.Append($" (pivot {pivot.ToString("R", CultureInfo.InvariantCulture)} in row {row})");
                    }
                }
                bool failed = pcReason != 0 || factorError != 0;

                if(solverType == "mumps") {
                    if(m_Mumps == null) {
                        text.Append("; MUMPS details unavailable (MatMumpsGet* not found)");
                    } else {
                        // INFOG: global, INFO: this rank; ICNTL: settings actually used, e.g. to check that options reached MUMPS
                        int infog1 = Mumps(m_Mumps.MatMumpsGetInfog, factor, 1, "MatMumpsGetInfog", path);
                        int infog2 = Mumps(m_Mumps.MatMumpsGetInfog, factor, 2, "MatMumpsGetInfog", path);
                        int info1 = Mumps(m_Mumps.MatMumpsGetInfo, factor, 1, "MatMumpsGetInfo", path);
                        int info2 = Mumps(m_Mumps.MatMumpsGetInfo, factor, 2, "MatMumpsGetInfo", path);
                        int nullPivots = Mumps(m_Mumps.MatMumpsGetInfog, factor, 28, "MatMumpsGetInfog", path);
                        int workspace = Mumps(m_Mumps.MatMumpsGetIcntl, factor, 14, "MatMumpsGetIcntl", path);
                        int nullPivotDetection = Mumps(m_Mumps.MatMumpsGetIcntl, factor, 24, "MatMumpsGetIcntl", path);
                        text.Append($"; MUMPS INFOG(1)={infog1} INFOG(2)={infog2} INFO(1)={info1} INFO(2)={info2}"
                            + $" INFOG(28)={nullPivots} (null pivots), ICNTL(14)={workspace} ICNTL(24)={nullPivotDetection}");
                        failed |= infog1 < 0 || info1 < 0;
                    }
                }
                Add(path, text.ToString(), failed);
            }

            int Mumps(UnsafePETScMumps._GetEntry function, IntPtr factor, int index, string name, string path) {
                return Call(function(factor, index, out int value), $"{name}({index})", path) ? value : int.MinValue;
            }
        }
    }
}
