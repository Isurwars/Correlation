![](Images/Banner.png)

# `Correlation`: Atomistic Structural, Dynamic & Inverse Analysis Suite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.5514113.svg)](https://doi.org/10.5281/zenodo.5514113) [![Version](https://img.shields.io/badge/version-5.0.0-green)](https://img.shields.io/badge/version-5.0.0-green) [![C++ Standard](https://img.shields.io/badge/C%2B%2B-23-blue.svg)](https://en.cppreference.com/w/cpp/23) [![Conda-Forge](https://img.shields.io/conda/vn/conda-forge/correlation.svg)](https://anaconda.org/conda-forge/correlation) [![License](https://img.shields.io/badge/license-AGPLv3-brightgreen)](https://img.shields.io/badge/license-AGPLv3-brightgreen) [![Contributor Covenant](https://img.shields.io/badge/Contributor%20Covenant-2.1-4baaaa.svg)](docs/CODE_OF_CONDUCT.md) [![DOI](https://joss.theoj.org/papers/10.21105/joss.02976/status.svg)](https://doi.org/10.21105/joss.02976)

`Correlation` is a high-performance C++23 structural, dynamic, and inverse-modeling analysis engine for atomistic simulations of **liquids, amorphous solids, crystals, disordered networks, and soft-matter systems**.

Built for modern HPC clusters and workstations, `Correlation` combines multi-vendor GPU acceleration (**NVIDIA CUDA, AMD HIP**), 3-tier NUFFT scattering, dynamic SIMD vectorization (**AVX2, AVX-512**), oneTBB scaling, memory-mapped multi-gigabyte trajectory parsing, a **Reverse Monte Carlo (RMC) + Parallel Tempering** inverse structure solver, an OVITO-style **Modifier Pipeline**, a **Vulkan 3D viewport & TBB BVH Render Studio**, a modern Slint GUI, and direct **Python / PyTorch Geometric / MLIP** interoperability.

---

## 📑 Table of Contents
- [`Correlation`: Atomistic Structural, Dynamic \& Inverse Analysis Suite](#correlation-atomistic-structural-dynamic--inverse-analysis-suite)
  - [📑 Table of Contents](#-table-of-contents)
  - [✨ What's New in v5.0](#-whats-new-in-v50)
  - [🌟 Key Capabilities](#-key-capabilities)
    - [📊 Scientific Calculator Suite (7 Canonical Groups)](#-scientific-calculator-suite-7-canonical-groups)
    - [🔄 Inverse Modeling: Reverse Monte Carlo + Parallel Tempering](#-inverse-modeling-reverse-monte-carlo--parallel-tempering)
    - [🧩 Modifier Pipeline \& Render Studio](#-modifier-pipeline--render-studio)
    - [📂 Comprehensive Format Support](#-comprehensive-format-support)
    - [⚡ High-Performance Core \& GPU Acceleration](#-high-performance-core--gpu-acceleration)
  - [📦 Installation](#-installation)
    - [Pre-compiled Packages](#pre-compiled-packages)
    - [Conda-Forge / Pixi](#conda-forge--pixi)
    - [Building from Source](#building-from-source)
      - [Prerequisites](#prerequisites)
      - [Step-by-Step Build](#step-by-step-build)
    - [CMake Build Options](#cmake-build-options)
  - [🚀 Usage Modes](#-usage-modes)
    - [1. Graphical User Interface (GUI)](#1-graphical-user-interface-gui)
    - [2. Command Line Interface (CLI)](#2-command-line-interface-cli)
    - [3. Python Bindings, Pipeline API \& PyTorch Geometric](#3-python-bindings-pipeline-api--pytorch-geometric)
  - [👥 Authors \& Citation](#-authors--citation)
    - [Corresponding Author](#corresponding-author)
    - [Contributors \& Co-Authors](#contributors--co-authors)
    - [Citation](#citation)
  - [📜 License](#-license)
  - [🙏 Acknowledgments](#-acknowledgments)

---

## ✨ What's New in v5.0

* **Reverse Monte Carlo (RMC) & Parallel Tempering (`correlation_inverse`):** Reconstruct 3D atomic models that jointly reproduce $g(r)$, $\text{PAD}(\theta)$, $S(Q)$, and powder XRD $I(2\theta)$ with incremental $O(N_{\text{neigh}})$ updates, empirical temperature auto-calibration, adaptive stall cooling, multi-scale Gaussian + bond-preserving spherical-arc moves, and live Vulkan 3D + 2D Mini-HUD streaming.
* **Modifier Pipeline & `.corr` Sessions:** Non-destructive OVITO-style modifier pipeline with an expression VM, dynamic per-atom `PropertyTable`, `.corr` JSON session serialization, and full Python API.
* **Render Studio & Vulkan 3D Viewport:** Hardware-accelerated Vulkan 3D rendering plus a TBB-parallel BVH ray tracer for publication figures, quad-view layouts, camera keyframe timelines, video export, coordination polyhedra, slice planes, and VTK/OBJ/glTF mesh export.
* **Crystal Defects, Frozen Phonons & Multi-Backend MLIPs:** Added PTM, DXA dislocation extraction, Ackland–Jones, CSP, Atomic Strain, Wigner–Seitz, Grain Segmentation, Porous Network / Surface Mesh, Frozen Phonon harmonic dispersion & thermodynamics, and a unified MLIP factory (**MACE**, **ORB-v3**, TorchGNN).
* **Trajectory $\pm 1\sigma$ Uncertainty Bands & NUFFT $S(Q)$:** Single-pass Welford/Chan variance bands across SVG/PDF plots and CSV/HDF5/Parquet exports, 3-tier Type-1 3D NUFFT $S(Q)$, exact Torquato–Stillinger hyperuniformity, and automatic material classification on load.

---

## 🌟 Key Capabilities

### 📊 Scientific Calculator Suite (7 Canonical Groups)
`Correlation` organizes its calculators into **7 deterministic canonical groups**:

| Canonical Group                  | Calculators & Functions                                                                                                                                             | Output Properties                                                                                                                    |
| :------------------------------- | :------------------------------------------------------------------------------------------------------------------------------------------------------------------ | :----------------------------------------------------------------------------------------------------------------------------------- |
| **Distributions & Correlations** | **RDF / PDF ($J(r), g(r), G(r), H(r)$)**, **Plane-Angle (PAD)**, **Dihedral-Angle (DAD)**, **Bond Angles**, **3D Spatial Distribution (SDF)**                       | Total & partial correlations with $\pm 1\sigma$ trajectory variance bands, 3-body & 4-body angular distributions, 3D voxel density   |
| **Scattering & Diffraction**     | **Static Structure Factor ($S(Q)$ via 3-tier 3D NUFFT / Direct / GPU)**, **Powder X-ray Diffraction (XRD, FFT/DST-I & GPU Debye, opt-in Lorch)**                    | Elastic scattering intensity, Faber–Ziman partials, Cromer–Mann form-factor XRD patterns                                             |
| **Local Order & Coordination**   | **Coordination Numbers (CN)**, **Steinhardt ($Q_4, Q_6, W_6$)**, **Tetrahedral Order**, **Local Excess Entropy ($s_2$)**, **Chirality**, **Hyperuniformity**        | Orientational order, tetrahedrality, two-body excess entropy, exact Torquato–Stillinger hyperuniformity index                        |
| **Crystals & Defects**           | **CNA**, **Polyhedral Template Matching (PTM)**, **Ackland–Jones**, **CSP**, **Diamond ID**, **Atomic Strain**, **Wigner–Seitz**, **Grain Segmentation**, **DXA**   | FCC/HCP/BCC/diamond phases, vacancies/interstitials, grain boundaries, dislocation networks & Burgers vectors                        |
| **Topology & Porosity**          | **Ring Distribution (RD)**, **Voronoi / Radical (Laguerre) Polyhedra**, **Cluster Connectivity**, **Motif Detection**, **Hydrogen Bonds**, **Surface Mesh / Pores** | Shortest-path ring statistics, Voronoi indices $\langle n_3, n_4, n_5, n_6 \rangle$, accessible pore volume, constructible 3D meshes |
| **Dynamics & Vibrations**        | **Mean Squared Displacement (MSD)**, **Velocity Autocorrelation (VACF)**, **Vibrational Density of States (VDOS)**, **Frozen Phonon Harmonic Calculator**           | Self-diffusion ($D_{\text{MSD}}, D_{\text{VACF}}$), relaxation time $\tau$, phonon dispersion, partial DOS, $C_V$, ZPE, free energy  |
| **Electronic & ML**              | **Multi-Backend MLIP Factory (MACE, ORB-v3, TorchGNN)**, **Electronic LDOS / TDOS**, **Eliashberg $\alpha^2 F(\omega)$**, **Charge & Spin Correlations**            | Native GNN forces/energies, electronic DOS, electron–phonon coupling, Stillinger–Lovett screening, PyTorch Geometric graphs          |

![Correlation v5.0 Liquid Bi Distributions with ±1σ Trajectory Variance Bands](Images/preview_v5_distributions.png)
*Real output from `correlation-cli` on `examples/l-Bi/l-Bi.arc`: $g(r)$, $S(Q)$, $\text{PAD}(\theta)$, and powder XRD with shaded $\pm 1\sigma$ trajectory variance bands, peak callouts, and automatic non-overlapping Y-axis ticks.*

---

### 🔄 Inverse Modeling: Reverse Monte Carlo + Parallel Tempering
The `correlation_inverse` library reconstructs 3D atomic structures directly from experimental or simulation target curves:

* **Joint Multi-Observable Fitting:** Simultaneously optimizes $g(r)$/$G(r)$, $\text{PAD}(\theta)$, opt-in $S(Q)$ (default ON), and opt-in Cromer–Mann powder XRD $I(2\theta)$ (default OFF) with live-adjustable weights and optional smoothed target loading.
* **Fast Incremental Updates:** Drift-free double-precision `MutableCell`, triclinic $O(1)$ `CellList`, `BondedNeighborList`, hard $r_{\min}$ exclusions, and soft coordination-window penalties.
* **Parallel Tempering Engine:** TBB-parallel replica ladder with empirical median-$|\Delta E|$ temperature auto-calibration, $T=0$ greedy coldest replica, adaptive stall cooling, multi-scale Gaussian moves, bond-preserving spherical-arc moves, $R^2$ target normalization, and medium-range radial importance weighting.

![Correlation v5.0 Joint RMC Reconstruction of Amorphous Pd-Si](Images/preview_v5_rmc.png)
*Real headless 4-replica Parallel Tempering RMC run on amorphous $\text{Pd–Si}$ (`examples/a-PdSi/a-PdSi.car`): simultaneous recovery of $g(r)$ (including the split first-neighbor doublet), $S(Q)$, and $\text{PAD}(\theta)$ from a random packed box ($\chi^2$: $1.88 \rightarrow 0.034$ in $240\text{k}$ moves).*

---

### 🧩 Modifier Pipeline & Render Studio
* **Non-Destructive Modifier Pipeline:** Compose calculators, expression-based atom selections (`ExpressionSelection`), property computations, slicing, replication, and color coding in the GUI or Python, and save/reload full workflows as `.corr` JSON sessions.
* **Vulkan Viewport & Publication Ray Tracer:** Inspect large trajectories interactively with Vulkan hardware acceleration, coordination polyhedra, shell isolation, and a live 2D Mini-HUD; switch to the TBB-parallel BVH ray tracer for ambient-occluded publication renders, quad views, camera animations, and VTK/OBJ/glTF exports.

<p align="center">
  <img src="Images/preview_v5_render_studio.png" alt="Correlation v5.0 Render Studio BVH Ray-Traced Structure" width="480"/>
</p>
<p align="center"><em>Publication-quality TBB BVH ray-traced render of amorphous Pd-Si generated headlessly via <code>correlation.pipeline.Viewport</code>.</em></p>

---

### 📂 Comprehensive Format Support
Native high-speed parsing with content-based format sniffing (`ReaderFactory`) for automatic detection of extensionless or generic `.in`/`.out` files:

* **Quantum Chemistry & DFT:** **VASP** (`POSCAR`, `CONTCAR`, `XDATCAR`), **Quantum ESPRESSO** (`.pwi`, `.pwo`, `.in`, `.out`), **CP2K** (`.inp`, `.restart`, `.out`), **ORCA** (`.out`), **GPAW** (`.gpw`), **ABINIT** (`.abi`), **DFTB+** (`.gen`), **CASTEP** (`.cell`, `.md`), **ONETEP** (`.dat`), **DMol³ / Materials Studio** (`.outmol`, `.car`, `.arc`).
* **Classical Molecular Dynamics:** **LAMMPS** (`.dump`, `.lammpstrj`), **GROMACS** (`.gro`, `.xtc`, `.trr`), **CHARMM / NAMD / Amber** (`.pdb`, `.ent`).
* **Crystallography & Exchange:** **Extended XYZ** (`.xyz`, `.exyz`), **Crystallographic Information** (`.cif`).
* **Export Targets:** **CSV**, **HDF5** (`.h5`), **Apache Arrow / Parquet** (`.parquet`), **SVG**, **PNG**, native vector **PDF**, **VTK / OBJ / glTF** 3D meshes, and **`.corr`** pipeline sessions.

---

### ⚡ High-Performance Core & GPU Acceleration
* **Multi-Vendor GPU Acceleration:** Unified `GPUBackend` supporting **NVIDIA (CUDA)** and **AMD (HIP)** (with automatic CPU fallback) for $S(Q)$, pairwise distance binning, Steinhardt order parameters, and XRD Debye scattering.
* **3-Tier NUFFT & FFT Scattering:** Pruned real-input Type-1 3D NUFFT for exact full-sphere $S(Q)$ on large cells and $O(N_r \log N_r)$ zero-padded FFT/DST-I transforms for powder XRD.
* **SIMD & Thread Scaling:** Optional native **AVX2 / AVX-512** dispatch (`CORRELATION_OPTIMIZE_NATIVE`), oneTBB parallelization, and streaming `alignas(64)` thread-local workspaces.
* **Zero-Copy Memory-Mapped I/O:** `MappedFile` lazy frame seeking across multi-gigabyte trajectories without memory exhaustion.
* **Numerical Stability:** `uint64_t` count accumulators, `double` hot-loop reductions, single-pass Welford/Chan variance tracking, and Kahan compensated summation.

---

## 📦 Installation

### Pre-compiled Packages
Download pre-built executables and installers from the [GitHub Releases](https://github.com/Isurwars/Correlation/releases) page:
* **Linux:** Portable `AppImage`, Debian/Ubuntu `.deb`, Fedora/RHEL/openSUSE `.rpm`, Arch Linux AUR (`correlation-bin`)
* **macOS:** Universal `.dmg`
* **Windows:** Standalone `.exe` installer (with automatic upgrade cleanup & in-app update notifications)

### Conda-Forge / Pixi
Install the CLI and Python package via `conda-forge`:
```bash
# Using Conda / Mamba
conda install -c conda-forge correlation

# Using Pixi
pixi add correlation
```

---

### Building from Source

#### Prerequisites
* **C++ Compiler:** C++23 compiler (GCC 13+, Clang 16+, MSVC 2022+)
* **CMake:** Version 3.24 or higher
* **Ninja** or **Make**
* **Rust & Cargo:** Required for Slint GUI compilation (`BUILD_GUI=ON`)
* **Intel oneTBB:** Threading Building Blocks development headers
* **Optional:** Vulkan loader + `glslc`, HDF5 (`libhdf5-dev`), Apache Arrow (`libarrow-dev`), FFTW3 (`libfftw3-dev`), CUDA Toolkit (12.0+) or ROCm/HIP, LibTorch.

#### Step-by-Step Build
```bash
# 1. Clone the repository
git clone https://github.com/Isurwars/Correlation.git
cd Correlation

# 2. Configure build with CMake
cmake -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_GUI=ON \
  -DBUILD_PYTHON_BINDINGS=ON

# 3. Compile
cmake --build build -j$(nproc)

# 4. Execute test suite (1,400+ tests)
ctest --test-dir build -j$(nproc) --output-on-failure
```

---

### CMake Build Options

| CMake Flag                      | Default | Description                                                           |
| :------------------------------ | :------ | :-------------------------------------------------------------------- |
| `BUILD_GUI`                     | `ON`    | Compiles the Slint-based Graphical User Interface (`src/correlation`) |
| `CORRELATION_ENABLE_VULKAN`     | `ON`    | Enables hardware-accelerated Vulkan 3D rendering backend              |
| `USE_SINGLE_PRECISION`          | `ON`    | Compiles core algorithms using single-precision `float` (`real_t`)    |
| `BUILD_PYTHON_BINDINGS`         | `OFF`   | Compiles Python C-extension bindings via pybind11                     |
| `BUILD_WITH_CUDA`               | `OFF`   | Enables NVIDIA CUDA GPU acceleration kernels                          |
| `BUILD_WITH_HIP`                | `OFF`   | Enables AMD HIP GPU acceleration kernels                              |
| `CORRELATION_OPTIMIZE_NATIVE`   | `OFF`   | Enables host-specific SIMD flags (`-march=native` / AVX2 / AVX-512)   |
| `BUILD_WITH_HDF5`               | `OFF`   | Enables HDF5 consolidated binary export format                        |
| `BUILD_WITH_ARROW`              | `OFF`   | Enables Apache Arrow / Parquet columnar export format                 |
| `BUILD_WASM`                    | `OFF`   | Compiles WebAssembly client-side library bindings                     |
| `CORRELATION_ENABLE_LIBTORCH`   | `OFF`   | Links LibTorch for native GNN MLIP inference                          |

---

## 🚀 Usage Modes

### 1. Graphical User Interface (GUI)
Launch the Slint-based desktop workbench:
```bash
# Launch interactive GUI (optionally pass structure file or --autorun)
./build/src/correlation [trajectory.arc] [--autorun]
```

![Correlation v5.0 Analytical Distribution Function Plotting with ±1σ Variance Band](Images/preview_v5_plot.png)

![Correlation v5.0 Vulkan 3D Molecular Viewport & 2D Mini-HUD](Images/preview_v5_3d.png)

![Correlation v5.0 Reverse Monte Carlo Workbench (2,160-Atom Liquid Bi)](Images/preview_v5_rmc_gui.png)

#### Key GUI Highlights:
* **Single-Sidebar Workbench (Panels 0–7):** Structure overview, Quick-Run Setup with automatic material classification & 50-step Undo/Redo, 7-group Analyses & Presets, 2D Plots, 3D Scene & Render Studio, Export, Modifier Pipeline, and **Reverse Monte Carlo (Panel 7)**.
* **Vulkan 3D Viewport & Live 2D Mini-HUD:** Hardware-accelerated 3D rendering with coordination polyhedra, shell isolation, slice planes, camera bookmarks, and an interactive 2D Mini-HUD showing live trajectory or `"RMC"` curves against ensemble/target means.
* **Publication 2D Plots:** Shaded $\pm 1\sigma$ trajectory variance bands, peak callout badges, automatic 2-tick Y-axis protection for wide labels, multi-curve comparison & difference overlays, locked **Auto** axis controls, and vector SVG/PNG/PDF export.
* **Copy CLI & In-App Updates:** Export the exact headless `correlation-cli` command for any GUI configuration with one click, and receive non-blocking GitHub release notifications.

---

### 2. Command Line Interface (CLI)
Execute headlessly in automated cluster pipelines using `correlation-cli`:

```bash
# Analyze liquid trajectory with smoothed RDF, S(Q), PAD, and XRD in CSV + HDF5
correlation-cli examples/l-Bi/l-Bi.arc -o ./output/l_bi \
  --material liquid \
  --disable-groups crystals,topology,dynamics,electronic \
  --r-max 15.0 --r-bin 0.05 \
  --csv --hdf5
```

#### Core CLI Arguments:
| Flag                           | Parameter | Description                                                                                          |
| :----------------------------- | :-------- | :--------------------------------------------------------------------------------------------------- |
| `-o`, `--output`               | `<path>`  | Base output path (default: input file stem)                                                          |
| `--material`                   | `<str>`   | Material preset: `amorphous`, `liquid`, or `crystalline` (default: `amorphous`)                      |
| `-g`, `--disable-groups`       | `<list>`  | Groups to skip: `distributions,scattering,local-order,crystals,topology,dynamics,electronic`         |
| `--r-max`, `--r-bin`           | `<float>` | Maximum radius ($\text{Å}$) and bin width ($\text{Å}$) for radial calculations                       |
| `--q-max`, `--q-bin`           | `<float>` | Maximum scattering vector $Q$ ($\text{Å}^{-1}$) and bin width for $S(Q)$                             |
| `--angle-bin`                  | `<float>` | Angular bin width in degrees for PAD/DAD (default: `1.0`)                                            |
| `--max-ring-size`              | `<int>`   | Maximum topological ring size to evaluate (default: `12`)                                            |
| `--time-step`                  | `<float>` | Simulation timestep in femtoseconds (default: `1.0`)                                                 |
| `--min-frame`, `--max-frame`   | `<int>`   | 1-based frame evaluation range (`-1` for all frames)                                                 |
| `--smoothing-kernel`           | `<str>`   | Kernel: `gaussian`, `bump`, `triweight`, `epanechnikov`, `cosine`, `biweight` (default: `gaussian`)  |
| `--smoothing-sigma`            | `<float>` | Gaussian bandwidth $\sigma$ (default: `0.14` amorphous, `0.20` liquid, `0.01` crystalline)           |
| `--mlip-backend`, `--mlip-model` | `<str>` | MLIP backend (`auto`, `orbv3`, `mace`, `torchgnn`) and model weight path                             |
| `--csv`, `--hdf5`, `--parquet` |           | Toggle tabular CSV, consolidated HDF5, or Apache Parquet output                                      |

---

### 3. Python Bindings, Pipeline API & PyTorch Geometric

Integrate `Correlation` into NumPy workflows, OVITO-style headless modifier pipelines, Render Studio batch rendering, and PyTorch Geometric GNNs:

```python
import correlation
from correlation.pipeline import Pipeline, Viewport, modifiers
import numpy as np

# 1. Build a composable modifier pipeline directly from any supported structure file
pipe = Pipeline("examples/a-PdSi/a-PdSi.car")
pipe.modifiers.append(modifiers.PTM())
pipe.modifiers.append(modifiers.ExpressionSelection("Position.Z < 5.0"))
state = pipe.compute(frame=0)

# 2. Compute structural distributions & access NumPy arrays
df = correlation.DistributionFunctions(state.cell, cutoff=10.0)
df.calculate_rdf(r_max=12.0, bin_width=0.05)
df.calculate_pad(bin_width=1.0)
gr_hist = df.get_histogram("g_r")
print(f"Computed {len(gr_hist.bins)} bins; g(r) peak = {np.max(gr_hist.partials['Total']):.3f}")

# 3. Render a publication-quality ray-traced image headlessly
vp = Viewport()
rgba = vp.render_image(pipe, size=(1200, 900), publication=True)

# 4. Build a periodic neighbor graph for PyTorch Geometric
graph_data = correlation.build_periodic_graph(state.cell, cutoff=5.0)
pyg_data = correlation.to_torch_geometric(graph_data)
```

---

## 👥 Authors & Citation

### Corresponding Author
* **Isaías Rodríguez** — [Isurwars](https://github.com/Isurwars) <isurwars@gmail.com>

### Contributors & Co-Authors
* **Flor B. Quiroga** <quiroga.acbg@ciencias.unam.mx>
* **Renela M. Valladares** <renelavalladares@gmail.com>
* **Salvador Villarreal Lopez Rebuelta** <salvadorvillarreallr@gmail.com>
* **Alexander Valladares** <valladar@ciencias.unam.mx>
* **David Hinojosa-Romero** <david18_hr@ciencias.unam.mx>
* **Ulises Santiago**
* **Ariel A. Valladares** <valladar@unam.mx>

### Citation
If you use `Correlation` in scientific publications, please cite:
```bibtex
@article{Rodriguez2021Correlation,
  doi = {10.21105/joss.02976},
  url = {https://doi.org/10.21105/joss.02976},
  year = {2021},
  publisher = {The Open Journal},
  volume = {6},
  number = {59},
  pages = {2976},
  author = {Isa{\'i}as Rodr{\'i}guez and David Hinojosa-Romero and Alexander Valladares and Renela M. Valladares and Ariel A. Valladares},
  title = {Correlation: An Analysis Tool for Liquids and for Amorphous Solids},
  journal = {Journal of Open Source Software}
}
```

---

## 📜 License
`Correlation` is free and open-source software licensed under the **GNU Affero General Public License v3 (AGPL-3.0-only)**. See [LICENSE](LICENSE) for details.

---

## 🙏 Acknowledgments
* **I.R.** acknowledges SECIHTI and DGAPA-UNAM for postdoctoral fellowship support.
* **D.H.R.** acknowledges DGAPA-UNAM for postdoctoral fellowship support.
* **A.A.V., R.M.V., and A.V.** thank DGAPA-UNAM for continued financial support (Grant Nos. IN104617, IN116520, IN118223, and IN119226).
* **A.A.V., R.M.V., A.V., and I.R.** acknowledge SECIHTI for research project grant support (Grant No. CBF-2025-G-886).
* Simulations and benchmarks were partially conducted at the Supercomputing Center of DGTIC-UNAM and IIM-UNAM.
* Special gratitude to M. A. Carrillo, R. S. Vilchis, S. Calderón, A. de Leon, J. A. Albarran, David A. de Jesús, and A. Perez-Aguiar for testing, benchmarking structures, and feedback.
