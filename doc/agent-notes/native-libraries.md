# Native libraries (`libBoSSSnative_*`)

Background knowledge for agents, referenced from `AGENTS.md`.
Read this before writing or debugging a `DynLibLoader`-based P/Invoke wrapper in ilPSP.

Several ilPSP wrappers (PARDISO, MUMPS, METIS, ILU, Tecplot, UMFPACK, ...) P/Invoke into
prebuilt native libraries — `libBoSSSnative_seq.so` / `libBoSSSnative_omp.so` / `libBoSSSnative_mpi.so`
on Linux, `BoSSSnative_*.dll` on Windows. There is **no C/C++ source for these in this repository** —
they are built and installed separately.

- On a machine with a BoSSS installation, they live under
  `$BOSSS_INSTALL/bin/native/linux/amd64-openmpi/` (Linux) — e.g. `/usr/BoSSS-Install` on this
  development system. `MPI.Wrappers.Utils.DynLibLoader` resolves them at runtime via
  `PrimaryLibrarySearchPath`/`LD_LIBRARY_PATH` (set up during `ilPSP.Environment.Bootstrap`), so no
  special search-path handling is normally required in a wrapper's own code.
- Before writing or debugging a `DynLibLoader`-based wrapper, verify the actual exported symbol
  names and calling convention against the real binary rather than assuming a convention from other
  wrappers — they are not all consistent. Use `nm -D <libfile.so> | grep -i <keyword>` on Linux
  (`dumpbin /exports <file.dll>` on Windows). For example, most Linux wrappers targeting
  `libBoSSSnative_*.so` use a `BoSSS_` prefix on their exported symbols
  (`DynLibLoader.BoSSS_Prefix`, e.g. METIS, MUMPS, ILU, Tecplot, PARDISO/MKL), but UMFPACK's entries
  (`umfpack_di_symbolic`, `umfpack_di_numeric`, `umfpack_di_solve`, `umfpack_di_free_symbolic`,
  `umfpack_di_free_numeric`) are exported **unprefixed** (`DynLibLoader.Identity`) — confirmed via
  `nm -D`, not assumed by convention. Also check which entry points actually exist: e.g. the
  installed UMFPACK build exports only those five symbols — no `umfpack_di_defaults` or
  `umfpack_di_report_*` — which rules out some API usage patterns that look natural from the upstream
  documentation alone.
