# BoSSS

BoSSS (Bounded Support Spectral Solver) is a flexible framework for the development, evaluation and 
application of numerical discretization schemes based on the Discontinuous Galerkin (DG) method.


## Repository organization

BoSSS has a full development repository and a public repository obtained from its
`public/` subtree. The paths below are relative to the full repository root; in a
public-only checkout, omit the leading `public/`. The `internal/` tree is available
only in the full repository.

### Public and internal code

| Directory | Purpose |
|---|---|
| `public/src/` | Public framework libraries, applications, tools and tests, organized into the layers described below. |
| `public/doc/` | Documentation, including the C# notebooks and file based apps in `handbook/`, and background notes for agents in `agent-notes/`. |
| `public/examples/` | Example configurations, workflows and associated material. |
| `internal/src/experimental/` | Internal experimental developments, mainly applications under `L4-application/`, including `InternalTestRunner`. |
| `internal/src/private-*/` | Developer-specific research and development areas, containing applications, experiments, notebooks and supporting code. Their internal layout varies. |

The public/internal separation concerns distribution and development organization;
it does not by itself determine whether a project is actively maintained.
`internal/src/Master.slnx` is the authoritative solution for the full repository
and includes public, experimental and private projects. For agent work, projects
outside this solution should be treated as inactive legacy code unless the task
explicitly includes them. `public/src/Public.slnx` is the solution for the public
subset.

### Code layers

The managed code is organized from general infrastructure to concrete applications:

| Layer | Location in the full repository | Responsibility and examples |
|---|---|---|
| L0: native libraries | Maintained and installed separately; the BoSSS native library sources are outside this repository. | Native numerical libraries used through managed wrappers, e.g. BLAS and sparse direct solvers. |
| ilPSP | `public/src/ilPSP/` | General numerical and parallel infrastructure: MPI wrappers, arrays, linear algebra, linear solvers and native library bindings. Its own subdirectories include `layer_1.1-MPI.NET`, `layer_1.2-ilPSP` and `layer_2-tests`. |
| L1: platform | `public/src/L1-platform/` | The small `BoSSS.Platform` layer adds shared geometry, data structures and utilities on top of ilPSP. |
| L2: foundation | `public/src/L2-foundation/` | Core DG/XDG discretization infrastructure: grids, fields, bases, quadrature, differential operators and database IO (`BoSSS.Foundation`, `.Grid`, `.XDG`, `.SpecFEM`). |
| L3: solution | `public/src/L3-solution/` | Reusable infrastructure for building solvers: application base classes and controls, time integration, advanced solvers, shared equation components, analysis and output. |
| L4: application | `public/src/L4-application/` | Concrete PDE solvers, examples, tools and test applications, e.g. `ipPoisson`, `XNSE_Solver`, `BoSSSpad` and `PublicTestRunner`. Internal applications often use the same `L4-application/` directory convention. |

Higher layers build on lower layers; they can reference lower layers directly
without passing through every intermediate layer. Reusable infrastructure belongs
in the appropriate lower layer, while problem-specific setup belongs in an
application. The distinction between ilPSP and L1 is currently shallow, and merging
them is a possible future simplification; both directories still exist today.

## Getting Started

### Wiki:
- [Public BoSSS Wiki](https://git.rwth-aachen.de/bosss-public/bosss-public/-/wikis/home) (mirror/clone, publicly accessible)
- [Internal BoSSS Wiki](https://git.rwth-aachen.de/bosss1/bosss-experimental-3/-/wikis/home) (primary, restricted access)

### Installation instructions:
- [Installation/Public Wiki](https://git.rwth-aachen.de/kummer/bosss-public/-/wikis/Getting-Started/Installation-and-Testing)
- [Installation/Internal Wiki](https://git.rwth-aachen.de/bosss1/bosss-experimental-3/-/wikis/Getting-Started/Installation-and-Testing)

### Developer Starting Guide:
(Compiling from source code, etc.)
- [Getting Started as Developer/Public Wiki](https://git.rwth-aachen.de/bosss-public/bosss-public/-/wikis/Getting-Started/Working-with-BoSSS-as-a-Developer)
- [Getting Started as Developer/Internal Wiki](https://git.rwth-aachen.de/bosss1/bosss-experimental-3/-/wikis/Getting-Started/Working-with-BoSSS-as-a-Developer)

### Latest Installers:
- Please Read [Installation/Public Wiki](https://git.rwth-aachen.de/bosss-public/bosss-public/-/wikis/Getting-Started/Installation-and-Testing) first!
- Windows: https://git.rwth-aachen.de/bosss-public/bosss-public/BoSSS-setup-latest.exe
- Linux: https://kummer.pages.rwth-aachen.de/bosss-public/BoSSS-setup-latest.run
- (If links fail, please take a look at https://bosss-public.pages.rwth-aachen.de/documentation-pages/ and search for `*.exe` or `*.run` - files)

## Note for publication

If you are using BoSSS for one of your works, 
we kindly ask you to cite one of our own publications, which corresponds most to your work. 
See at the homepage of 
[TU Darmstadt - Fluid Dynamics](https://www.fdy.tu-darmstadt.de/fdyresearch/bossscode/bosss_publications/publications.en.jsp)
for a list of publications.  

## Aim and focus of the BoSSS code

Its development has been initiated at the Chair of Fluid Dynamics in 2008 in order to establish a general foundation for the
development of higher order discretizations for challenging physical problems. Over the years, BoSSS developed
into a fully-featured library for discontinuous Galerkin methods, including facilities for workflow management and
the rapid prototyping discretization of partial differential equations.



## License

This project is licensed under the [Apache License](http://www.apache.org/licenses/LICENSE-2.0).

For more information, see [license](LICENSE.md).

BoSSS greatfully relies on multiple [Third-Party Software](doc/licenses/Overview.md) packages, with different licenses.

