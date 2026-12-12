# waveFlexIbFoam

**An Immersed-Boundary Framework for Wave Interaction with Flexible Coastal Structures**

`waveFlexIbFoam` is a partitioned two-way fluid-structure interaction (FSI) solver built on `foam-extend 4.0` and `solids4Foam`. It couples a fixed-grid sharp-interface immersed-boundary method (IBM) in two-phase volume-of-fluid (VOF) free-surface flow with finite-volume solid mechanics via a conformal Lagrangian bridge mesh and partitioned Dirichlet-Neumann outer iterations.

---

## Key Capabilities and Repository Structure

| Path | Target Binary / Library | Numerical Role and Upstream Origin |
| :--- | :--- | :--- |
| `applications/solvers/waveFlexIbFoam/` | `waveFlexIbFoam` | Top-level partitioned FSI solver driver (adapted from `solids4Foam`) |
| `src/immersedBoundary/` | `libwaveFlexIbImmersedBoundary.so` | Sharp-interface IB cut-cell classification, phase-separated bounded inverse-distance / adaptive `StableLS` reconstruction, moving-wall flux enforcement, and graded-mesh surface-owner recovery (extended from `foam-extend 4.0`) |
| `src/immersedBoundaryTurbulence/` | `libwaveFlexIbImmersedBoundaryTurbulence.so` | Base immersed-boundary wall-function infrastructure (from `foam-extend 4.0`) |
| `src/turbulenceModels/` | `libwaveFlexIbTurbulenceModels.so` | IB-aware $k$-$\omega$ SST model (`kOmegaSSTIbY`) and two-phase moving-wall IB wall functions (extended from `foam-extend 4.0`) |
| `src/immersedBoundaryForce/` | `libwaveFlexIbForces.so` | Immersed-surface pressure and viscous traction evaluation (extended from `foam-extend 4.0`) |
| `src/blockCoupledSolids4FoamTools/` | `libblockCoupledSolids4FoamTools.so` | Empty-rank-safe parallel block-coupled finite-volume solid operators and rank-local direct SparseLU linear solver (`EigenSparseLULocal`, extended from `solids4Foam`) |
| `src/coupling/` | `libwaveFlexIbModels.so` | Conservative VOF active-phase flux projection & geometric mask remap (`interDyMIbFluid`), fresh-cell face-neighbour reduced-pressure seeding, conformal (`directMap`) and non-conformal (`GGI`, `RBF`) bridge transfer (`fluidSolidIbInterface`), and partitioned strong coupling (`IbmCouplingInterface`), extended from `solids4Foam` |
| `src/immersedBoundaryDynamicMesh/` | `libwaveFlexIbDynamicMesh.so` | Dynamic IB mesh synchronization (`immersedBoundaryFsiFvMesh`, adapted from `foam-extend 4.0`) |
| `src/waves/waveGeneration/` | `libwaveFlexIbWaveGeneration.so` | Wave generation boundary conditions (`waveVelocity`, `waveAlpha`, Grimshaw solitary-wave theory; adapted from `olaFlow`) |
| `src/waves/waveAbsorption/` | `libwaveFlexIbWaveAbsorption.so` | Active wave-absorption outlet boundary conditions (`waveAbsorption2DVelocity`; adapted from `olaFlow`) |

---

## Prerequisites

1. **`foam-extend 4.0`** sourced in the shell (or installed under `~/foam/foam-extend-4.0`).
2. **`solids4Foam`** compiled against the active `foam-extend 4.0` environment (`libsolids4FoamModels.so` available in `$FOAM_USER_LIBBIN` or via `SOLIDS4FOAM_LIBBIN`, and `SOLIDS4FOAM_SRC` pointing to the `solids4foam` root directory containing `src/solids4FoamModels`).
3. **`Eigen3`** headers (`/usr/include/eigen3` or set `EIGEN3_INC_DIR`).
4. **OpenMPI** (for parallel execution).

---

## Isolated Build Instructions

All libraries and the `waveFlexIbFoam` executable are installed into the repository-local directory `platforms/$WM_OPTIONS/{bin,lib}` without modifying your global `$FOAM_USER_APPBIN` or `$FOAM_USER_LIBBIN`:

```bash
./Allwmake
```

Optional environment overrides if your dependencies live in non-standard locations:

```bash
FOAM_EXTEND_BASHRC=/path/to/foam-extend-4.0/etc/bashrc \
SOLIDS4FOAM_SRC=/path/to/solids4foam \
EIGEN3_INC_DIR=/path/to/eigen3 \
./Allwmake
```

To remove all compiled binaries, shared libraries, and intermediate object files:

```bash
./Allclean
```

---

## Acknowledgments and License

`waveFlexIbFoam` builds upon three upstream open-source packages: the base immersed-boundary infrastructure originates from `foam-extend 4.0`, the finite-volume solid mechanics and partitioned FSI framework extend `solids4Foam` (Cardiff et al.), and the wave generation and active absorption boundary conditions in `src/waves/` are adapted from `olaFlow` (Higuera et al.). Original copyright and license notices are retained in the corresponding source files and summarized in [Copyright](Copyright).

This repository represents the initial research release (`v0.1` research prototype) accompanying the article and is distributed `AS IS`, without warranty of any kind, under the GNU General Public License v3.0 or later (`GPL-3.0-or-later`); see [LICENSE](LICENSE) for full terms. Citation metadata is provided in [CITATION.cff](CITATION.cff).
