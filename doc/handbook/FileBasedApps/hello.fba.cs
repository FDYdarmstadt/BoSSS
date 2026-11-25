#!/usr/bin/env dotnet
#:include ./getbosspad.cs

using BoSSS.Application.BoSSSpad;
using static BoSSS.Application.BoSSSpad.BoSSSshell;

Init(useFileBasedApp: true);
Markdown("# BoSSSpad FBA Test");
Console.WriteLine("Hello from BoSSSpad!");
BoSSS.Solution.Application.FinalizeMPI();
