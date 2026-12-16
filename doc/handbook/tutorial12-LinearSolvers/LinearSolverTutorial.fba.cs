#!/usr/bin/env dotnet
#:include ../../../../internal/src/private-hllmnn/FileBasedApps/examples/getbosspad.cs

using System;
using System.Collections.Generic;
using System.Data;
using System.Linq;
using System.Text.RegularExpressions;
using BoSSS.Application.SipPoisson;
using BoSSS.Solution.AdvancedSolvers;
using BoSSS.Solution.Control;
using SolverCodes = BoSSS.Solution.Control.LinearSolverCode;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# Linear solvers with SIP Poisson\n\nThis tutorial solves a small manufactured Poisson problem with the existing `SipPoisson` application. It is intended as a compact place to try the currently configured BoSSS direct solvers and the PETSc Krylov/direct adapters.\n\nThe exact solution is quadratic, so the example uses DG degree 2 and checks its L2 error after every successful solve.");

Markdown("## Prerequisites\n\nBuild BoSSSpad in Release mode before opening this worksheet:\n\n```bash\ndotnet build public/src/L4-application/BoSSSpad/BoSSSpad.csproj -c Release\n```\n\nThe first code cell uses the matching `BoSSSpad` build output. Use the `.NET (C#)` kernel. The PETSc runtime is selected automatically from the MPI ranks and OpenMP threads requested for each job; no library path or runtime variant needs to be configured in this notebook.");




Markdown("## Solver catalogue\n\nThe selector below exposes these configurations:\n\n- **BoSSS direct solvers:** PARDISO, MUMPS, and UMFPACK.\n- **PETSc Krylov solvers:** GMRES with ILU or ASM, plus FGMRES with BoSSS geometric multigrid installed as PETSc `PCMG`.\n- **PETSc direct solvers:** default LU, Cholesky, MUMPS, UMFPACK, and SuperLU_DIST.\n\nOptional PETSc direct packages depend on the installed PETSc build and on the requested MPI mode. `SuperLU_DIST` is for distributed MPI solves; PETSc default LU and UMFPACK are single-rank packages. The comparison table keeps unavailable configurations visible through their job status.");

var solverCases = new Dictionary<string, ISolverFactory> {
    ["BoSSS PARDISO"] = SolverCodes.direct_pardiso.GetConfig(),
    ["BoSSS MUMPS"] = SolverCodes.direct_mumps.GetConfig(),
    ["BoSSS UMFPACK"] = SolverCodes.direct_umfpack.GetConfig(),

    ["PETSc GMRES + ILU(2)"] = new PETScKrylovSolverConfig {
        PETScOptions = "-ksp_type gmres -ksp_gmres_restart 100 -pc_type ilu -pc_factor_levels 2 -pc_factor_mat_ordering_type rcm",
        //MatrixInput = PETScMatrixInput.CopiedCsr,
        ConvergenceCriterion = 1.0e-10,
        MaxSolverIterations = 2000
    },
    ["PETSc GMRES + ASM"] = new PETScKrylovSolverConfig {
        PETScOptions = @"-ksp_type gmres -ksp_gmres_restart 80 
                     -pc_type asm -pc_asm_overlap 1 -pc_asm_type restrict -sub_ksp_type preonly 
                     -sub_pc_type lu -sub_pc_factor_mat_solver_type umfpack -sub_pc_factor_mat_ordering_type rcm",
        ConvergenceCriterion = 1.0e-10,
        MaxSolverIterations = 200
    },
    ["PETSc FGMRES + geometric MG (OMP)"] = new PETScKrylovSolverConfig {
        UseGeometricMultigrid = true,
        // Keep at least two BoSSS levels for both tutorial problem sizes.
        CoarseKickIn = 5000,
        // Uses the managed KSP monitor; lines are captured in Job.Stdout.
        WriteDebugInfoLevel = 2,
        PETScOptions = @"-ksp_type fgmres -ksp_gmres_restart 40
                     -mg_levels_ksp_type richardson -mg_levels_ksp_max_it 2
                     -mg_levels_pc_type sor
                     -mg_coarse_ksp_type preonly -mg_coarse_pc_type lu
                     -mg_coarse_pc_factor_mat_solver_type umfpack",
        ConvergenceCriterion = 1.0e-10,
        MaxSolverIterations = 200
    },
    ["PETSc FGMRES + geometric MG (MPI)"] = new PETScKrylovSolverConfig {
        UseGeometricMultigrid = true,
        CoarseKickIn = 5000,
        WriteDebugInfoLevel = 2,
        PETScOptions = @"-ksp_type fgmres -ksp_gmres_restart 40
                     -mg_levels_ksp_type richardson -mg_levels_ksp_max_it 4
                     -mg_levels_pc_type asm -mg_levels_pc_asm_overlap 2
                     -mg_levels_sub_ksp_type preonly -mg_levels_sub_pc_type lu
                     -mg_levels_sub_pc_factor_mat_solver_type umfpack
                     -mg_coarse_ksp_type preonly -mg_coarse_pc_type lu
                     -mg_coarse_pc_factor_mat_solver_type mumps",
        ConvergenceCriterion = 1.0e-10,
        MaxSolverIterations = 1000
    },
    ["BoSSS multigrid (K-cycle Schwarz)"] = SolverCodes.exp_Kcycle_schwarz.GetConfig(),

    ["PETSc direct LU"] = SolverCodes.direct_petsc.GetConfig(),
    ["PETSc direct Cholesky"] = SolverCodes.direct_petsc_cholesky.GetConfig(),
    ["PETSc direct MUMPS"] = SolverCodes.direct_petsc_mumps.GetConfig(),
    ["PETSc direct UMFPACK"] = SolverCodes.direct_petsc_umfpack.GetConfig(),
    ["PETSc direct SuperLU_DIST"] = SolverCodes.direct_petsc_superlu_dist.GetConfig(),
};

foreach (var entry in solverCases)
    Console.WriteLine(entry.Key);

Markdown("## Submit a solver comparison as batch jobs\n\nThe cells below submit every compatible configuration as an independent BoSSSpad `Job`. This gives each solver a fresh process and preserves the normal runtime selection. They use the queue configured as the BoSSSpad default. The three degree-2 grids are small (42 by 21, 5,292 scalar unknowns), medium (168 by 84, 84,672 unknowns), and large (336 by 168, 338,688 unknowns).\n\nThe baseline runs use four cores, either one MPI rank with four OpenMP threads (`omp4`) or four MPI ranks with one thread each (`mpi4`). Selected distributed solvers also have a hybrid `mpi4-omp4` run: four MPI ranks with four OpenMP threads per rank (16 cores total). Serial-only ILU cases are submitted only as `omp4`.\n\nThe jobs save their sessions in a batch-compatible database named `SipPoissonLinearSolverTutorial`. Re-running the submission cell creates new jobs, so change `jobPrefix` when retaining an earlier comparison.");

const string workflowName = "SipPoissonLinearSolverTutorial2";
var batch = BoSSSshell.GetDefaultQueue();
BoSSSshell.SetDefaultQueue(batch.Name);

WorkflowMgmTestUtils.DeleteDatabase(workflowName);
WorkflowMgmTestUtils.DeleteDeployments(workflowName + "*");

// The benchmark submits otherwise-equal controls with different MPI/OpenMP modes.
// Match results by the unique job/session name, not by control-object equality.

BoSSSshell.WorkflowMgm.Init(workflowName);
BoSSSshell.WorkflowMgm.SetNameBasedSessionJobControlCorrelation();

if (BoSSSshell.WorkflowMgm.DefaultDatabase == null)
    throw new InvalidOperationException("The selected queue could not create a compatible database.");

Console.WriteLine($"Using default queue: {batch}");
CellBreak();

var problemSizes = new[] {
    //(Label: "small", XRes: 42, YRes: 21),
    //(Label: "medium", XRes: 168, YRes: 84),
    (Label: "large", XRes: 336, YRes: 168),
    //(Label: "xtralarge", XRes: 336*2, YRes: 168*2),
};

// The mpi4-omp4 cases exercise four MPI ranks with four OpenMP threads per rank.
var solverModes = new[] {
    (Solver: "PETSc GMRES + ILU(2)", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "PETSc GMRES + ASM", MpiProcs: 4, Threads: 1, Label: "mpi4"),
    (Solver: "PETSc GMRES + ASM", MpiProcs: 4, Threads: 4, Label: "mpi4-omp4"),
    (Solver: "PETSc FGMRES + geometric MG (OMP)", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "PETSc FGMRES + geometric MG (MPI)", MpiProcs: 4, Threads: 1, Label: "mpi4"),
    (Solver: "PETSc FGMRES + geometric MG (MPI)", MpiProcs: 4, Threads: 4, Label: "mpi4-omp4"),

    
    // BoSSS direct solvers; PARDISO is included twice to measure OpenMP scaling.
    (Solver: "BoSSS PARDISO", MpiProcs: 1, Threads: 1, Label: "serial"),
    (Solver: "BoSSS PARDISO", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "BoSSS PARDISO", MpiProcs: 4, Threads: 4, Label: "mpi4-omp4"),
    (Solver: "BoSSS MUMPS", MpiProcs: 4, Threads: 1, Label: "mpi4"),
    (Solver: "BoSSS MUMPS", MpiProcs: 4, Threads: 4, Label: "mpi4-omp4"),
    // Both UMFPACK implementations are sequential; run them in the same omp4 job environment.
    (Solver: "BoSSS UMFPACK", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "BoSSS multigrid (K-cycle Schwarz)", MpiProcs: 1, Threads: 4, Label: "omp4"),

    // PETSc direct solvers: sequential packages use the OpenMP PETSc variant, distributed packages use MPI.
    (Solver: "PETSc direct LU", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "PETSc direct Cholesky", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "PETSc direct UMFPACK", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "PETSc direct MUMPS", MpiProcs: 1, Threads: 1, Label: "serial"),
    (Solver: "PETSc direct MUMPS", MpiProcs: 1, Threads: 4, Label: "omp4"),
    (Solver: "PETSc direct MUMPS", MpiProcs: 4, Threads: 1, Label: "mpi4"),
    (Solver: "PETSc direct MUMPS", MpiProcs: 4, Threads: 4, Label: "mpi4-omp4"),
    (Solver: "PETSc direct SuperLU_DIST", MpiProcs: 4, Threads: 1, Label: "mpi4"),
    
};

var batchCases = problemSizes.SelectMany(size => solverModes.Select(mode =>
    (Solver: mode.Solver, MpiProcs: mode.MpiProcs, Threads: mode.Threads, ModeLabel: mode.Label,
     SizeLabel: size.Label, XRes: size.XRes, YRes: size.YRes))).ToArray();

string jobPrefix = $"{workflowName}_";
var submittedJobs = new List<(string Solver, int MpiProcs, int Threads, Job Job)>();

foreach (var testCase in batchCases) {
    string safeName = string.Concat(testCase.Solver.Select(character =>
        char.IsLetterOrDigit(character) ? character : '_'));
    string jobName = $"{jobPrefix}_{testCase.SizeLabel}_{safeName}_{testCase.ModeLabel}_{testCase.MpiProcs}x{testCase.Threads}";

    var control = SipHardcodedControl.TestCartesian1(xRes: testCase.XRes, yRes: testCase.YRes, pDG: 2);
    control.savetodb = true;
    control.TracingNamespaces = "*";
    control.SetDatabase(BoSSSshell.WorkflowMgm.DefaultDatabase);
    control.LinearSolver = solverCases[testCase.Solver];
    control.ProjectName = $"{workflowName}/{jobName}";
    control.SessionName = jobName;

    var job = new Job(jobName, typeof(SipPoissonMain)) {
        NumberOfMPIProcs = testCase.MpiProcs,
        NumberOfThreads = testCase.Threads,
        ExecutionTime = "00:30:00"
    };
    job.SetControlObject(control);
    job.Activate(batch);
    submittedJobs.Add(($"{testCase.Solver} ({testCase.SizeLabel}, {testCase.ModeLabel})", testCase.MpiProcs, testCase.Threads, job));
    Console.WriteLine($"Submitted {jobName}.");
}

Markdown("## Wait and compare\n\nRun this cell after the submission cell. It waits for the short jobs to finish and then displays a small comparison table. A failed or unavailable solver remains visible with its job status; successful jobs include their stored `SolL2err` query.");

BoSSSshell.WorkflowMgm.BlockUntilAllJobsTerminate(TimeOutSeconds: 21600, PollingIntervallSeconds: 5);

var comparison = new DataTable("SIP Poisson linear solver comparison");
comparison.Columns.Add("Solver");
comparison.Columns.Add("MPI ranks", typeof(int));
comparison.Columns.Add("Threads/rank", typeof(int));
comparison.Columns.Add("Status");
comparison.Columns.Add("Job runtime", typeof(TimeSpan));
comparison.Columns.Add("Linear solve", typeof(TimeSpan));
comparison.Columns.Add("L2 error");
comparison.Columns.Add("Accuracy");
comparison.Columns.Add("Session folder");

foreach (var item in submittedJobs) {
    var session = item.Job.LatestSession;
    string sessionFolder = session == null ? null : System.IO.Path.Combine(session.Database.Path, "sessions", session.ID.ToString());
    int? actualMpiRanks = session?.ComputeNodeNames?.Count;
    int? actualThreads = session?.ThreadPerMPIRank;
    object l2Error = null;
    if (session != null && session.KeysAndQueries.ContainsKey("SolL2err"))
        l2Error = session.KeysAndQueries["SolL2err"];

    var match = Regex.Match(item.Job.Stdout ?? string.Empty, @"SIP_LinearSolver:\s*([0-9.Ee+-]+) sec");
    TimeSpan? linearSolve = match.Success
        ? TimeSpan.FromSeconds(double.Parse(match.Groups[1].Value, System.Globalization.CultureInfo.InvariantCulture))
        : null;

    bool accurate = l2Error is double error && error < 1.0e-6;
    string status = item.Job.Status.ToString();
    if (item.Job.Status == JobStatus.FinishedSuccessful && !accurate)
        status = "INVALID accuracy";

    comparison.Rows.Add(
        item.Solver,
        actualMpiRanks ?? (object)DBNull.Value,
        actualThreads ?? (object)DBNull.Value,
        status,
        item.Job.LatestDeployment?.RunTime,
        linearSolve.HasValue ? linearSolve.Value : DBNull.Value,
        l2Error ?? DBNull.Value,
        accurate ? "OK" : "FAIL",
        sessionFolder ?? (object)DBNull.Value);
}

Console.WriteLine("Solver                                             MPI  Threads/rank  Status                 Job runtime  Linear solve  L2 error          Accuracy  Session folder");
Console.WriteLine(new string('-', 190));
foreach (DataRow row in comparison.Rows) {
    string jobRuntime = row["Job runtime"] == DBNull.Value ? "-" : $"{((TimeSpan)row["Job runtime"]).TotalSeconds:F2} s";
    string linearSolve = row["Linear solve"] == DBNull.Value ? "-" : $"{((TimeSpan)row["Linear solve"]).TotalSeconds:F2} s";
    string l2Error = row["L2 error"] == DBNull.Value ? "-" : row["L2 error"].ToString();
    string sessionFolder = row["Session folder"] == DBNull.Value ? "-" : row["Session folder"].ToString();
    string mpiRanks = row["MPI ranks"] == DBNull.Value ? "-" : row["MPI ranks"].ToString();
    string threadsPerRank = row["Threads/rank"] == DBNull.Value ? "-" : row["Threads/rank"].ToString();
    Console.WriteLine($"{row["Solver"],-50} {mpiRanks,3} {threadsPerRank,13}  {row["Status"],-20} {jobRuntime,-12} {linearSolve,-13} {l2Error,-17} {row["Accuracy"],-9} {sessionFolder}");
}

Markdown("## Configuring PETSc Krylov solvers\n\nUse `PETScKrylovSolverConfig` for an iterative PETSc solve. Its ordinary BoSSS fields form an overlay on the PETSc command string: `ConvergenceCriterion` sets `-ksp_rtol`; `ConvergenceCriterion` and `MachineEpsilon` determine `-ksp_atol`; `MinSolverIterations` and `MaxSolverIterations` set `-ksp_min_it` and `-ksp_max_it`. `WriteDebugInfoLevel = 1` adds `-ksp_converged_reason`, and level 2 also adds `-ksp_monitor`.\n\nUse `PETScOptions` for PETSc-specific choices such as `-ksp_type`, `-pc_type`, or preconditioner settings. The string is applied after the BoSSS overlay, so it takes precedence. If the same option is set both ways, BoSSS writes a warning and identifies the conflicting configuration field.\n\nFor live notebook output, add `-ksp_monitor`, `-ksp_monitor_short`, `-ksp_monitor_true_residual`, or `-ksp_monitor_singular_value` to `PETScOptions`. BoSSS forwards the iteration and residual to the C# console as `PETSC_KSP` lines. Add `-ksp_converged_reason` to print the final PETSc convergence reason, iteration count, and residual.\n\nFor example:\n\n```csharp\nvar config = new PETScKrylovSolverConfig {\n    ConvergenceCriterion = 1.0e-10,\n    MaxSolverIterations = 2000,\n    PETScOptions = \"-ksp_type gmres -pc_type ilu -pc_factor_levels 2 -ksp_monitor -ksp_converged_reason\"\n};\n```\n\n## Configuring PETSc direct solvers\n\nUse the typed `LinearSolverCode` configurations for PETSc direct solves; they select PETSc's LU or Cholesky factorization and its optional factorization package. Do not configure a direct solver through `PETScKrylovSolverConfig`.\n\n| BoSSS configuration | PETSc factorization package | Applicable run |\n| --- | --- | --- |\n| `direct_petsc` | PETSc default LU | one MPI rank |\n| `direct_petsc_cholesky` | PETSc Cholesky | one MPI rank; suitable only for symmetric positive-definite systems |\n| `direct_petsc_umfpack` | UMFPACK | one MPI rank |\n| `direct_petsc_mumps` | MUMPS | one or more MPI ranks |\n| `direct_petsc_superlu_dist` | SuperLU_DIST | one or more MPI ranks |\n\nFor example, select distributed MUMPS through the normal BoSSS solver configuration:\n\n```csharp\ncontrol.LinearSolver = SolverCodes.direct_petsc_mumps.GetConfig();\n```\n\nThe optional MUMPS, UMFPACK, and SuperLU_DIST packages must be present in the selected PETSc installation. A missing package is reported as unavailable; choose a compatible direct configuration or a Krylov solver instead.");

BoSSSshell.End();
