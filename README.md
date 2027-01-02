<p align="center">
  <img src="Images/Banner.png" alt="Correlation — Atomistic Structural, Dynamic & Inverse Analysis Suite" width="760"/>
</p>

<h1 align="center"><code>Correlation</code> — Atomistic Structural, Dynamic &amp; Inverse Analysis Suite</h1>

<p align="center">
  <a href="https://github.com/Isurwars/Correlation/actions/workflows/ci.yml"><img src="https://github.com/Isurwars/Correlation/actions/workflows/ci.yml/badge.svg" alt="CI Build &amp; Tests"/></a>
  <a href="https://doi.org/10.21105/joss.02976"><img src="https://joss.theoj.org/papers/10.21105/joss.02976/status.svg" alt="JOSS Paper"/></a>
  <a href="https://doi.org/10.5281/zenodo.5514113"><img src="https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.5514113-blue.svg" alt="Zenodo Archive DOI"/></a>
  <a href="https://github.com/Isurwars/Correlation/releases"><img src="https://img.shields.io/badge/version-5.2.1-green" alt="Version 5.2.1"/></a>
  <a href="https://anaconda.org/conda-forge/correlation"><img src="https://img.shields.io/conda/vn/conda-forge/correlation.svg" alt="Conda-Forge"/></a>
  <a href="https://en.cppreference.com/w/cpp/23"><img src="https://img.shields.io/badge/C%2B%2B-23-blue.svg" alt="C++23"/></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-AGPLv3-brightgreen" alt="License AGPL-3.0-only"/></a>
  <a href="docs/CODE_OF_CONDUCT.md"><img src="https://img.shields.io/badge/Contributor%20Covenant-2.1-4baaaa.svg" alt="Code of Conduct"/></a>
</p>

<p align="center">
  <strong>Fast, publication-ready structural, dynamic, and inverse analysis for atomistic simulations of liquids, amorphous solids, crystals, and soft matter.</strong><br/>
  Run interactively in a modern Slint + Vulkan desktop workbench, headlessly in HPC pipelines, or directly from Python &amp; PyTorch Geometric.
</p>

<p align="center">
  <a href="#-try-in-60-seconds">Quick Start</a> &nbsp;·&nbsp;
  <a href="#-whats-new-in-v521">What's New</a> &nbsp;·&nbsp;
  <a href="#-key-capabilities">Capabilities</a> &nbsp;·&nbsp;
  <a href="#-installation">Install</a> &nbsp;·&nbsp;
  <a href="#-usage-modes">GUI / CLI / Python</a> &nbsp;·&nbsp;
  <a href="#-documentation--contributing">Docs</a> &nbsp;·&nbsp;
  <a href="#-authors--citation">Cite</a>
</p>

<table>
  <tr>
    <td width="50%">
      <img src="Images/preview_v5_distributions.png" alt="Correlation v5.2.1 Liquid Bi Distributions with 16th-84th Percentile Bands"/>
    </td>
    <td width="50%">
      <img src="Images/preview_v5_3d.png" alt="Correlation v5.2.1 Vulkan 3D Molecular Viewport and 2D Mini-HUD"/>
    </td>
  </tr>
  <tr>
    <td align="center"><sub><strong>Left:</strong> Real <code>correlation-cli</code> output on <code>examples/l-Bi/l-Bi.arc</code> (601 frames): <em>g</em>(<em>r</em>), <em>S</em>(<em>Q</em>), PAD(<em>θ</em>), and 11-element Waasmaier–Kirfel XRD with 16th–84th empirical percentile bands.</sub></td>
    <td align="center"><sub><strong>Right:</strong> Hardware-accelerated Vulkan 3D viewport (with automatic CPU fallback) and live 2D Mini-HUD.</sub></td>
  </tr>
</table>

---

## ⚡ Try in 60 Seconds

Install the CLI + Python package via `conda-forge` (or grab a pre-built desktop GUI from [GitHub Releases](https://github.com/Isurwars/Correlation/releases)) and run on the in-repo liquid Bismuth trajectory (`examples/l-Bi/l-Bi.arc` ships directly in this repository — no Git-LFS required):

```bash
# 1. Install via Conda / Mamba (or `pixi add correlation`)
conda install -c conda-forge correlation

# 2. Run smoothed RDF, S(Q), PAD, and XRD on 601 frames of liquid Bi
correlation-cli examples/l-Bi/l-Bi.arc -o ./out/l_bi \
  --material liquid \
  --disable-groups local-order,crystals,topology,dynamics,electronic

# 3. Inspect generated CSV data + vector SVG plots in ./out/l_bi/
```

---

## ✨ What's New in v5.2.1

* **Unified Analysis Profile & Compact Setup Workbench:** Replaces separate material-regime and template cards with one compact **Analysis Profile** selector (**General Amorphous**, **General Liquid**, **8 chemistry templates**, and **user-saved presets**) featuring adaptive $r_{\max} \le L_{\min}/2$ PBC clamping, unified GUI/CLI defaults (`dr=0.05`, `σ=0.25` for liquids), all active parameter cards in **Setup**, and a dedicated full-height **Calculators** picker (Panel 2).
* **11-Element Waasmaier–Kirfel (1995) Form Factors:** Upgraded X-ray scattering factors across all 98 elements for higher-accuracy powder XRD and RMC $I(2\theta)$ fitting.
* **Optical Properties, CASTEP Binaries, Phonopy & Closed-Loop Workflows:** Kramers–Kronig optical constants ($n, k, \alpha, R$, EELS), CASTEP `.pdos_bin`/`.elnes_bin` binary parsers, Phonopy exporter, IR/Raman spectra, convex hull & convergence workflows, and `correlation-cli build` / `deck` subcommands.
* **Calculation Hub (Panel 8) & Project Explorer (Panel 9):** Unified CASTEP (`.castep`, `.bands`, `.phonon`, density, `.magres`), VASP (`OUTCAR`, `OSZICAR`, `DOSCAR`, `PROCAR`, `vasprun.xml`, volumetric), and LAMMPS (`log.lammps`, `fix ave`) result dashboards, input deck wizards, vendored `spglib` symmetry/k-path analysis, and a default **Project Explorer** landing panel.
* **Composable Modifier Pipeline & Volumetric 3D Adapter:** Non-destructive `VoronoiAnalysisModifier`, `ClusterAnalysisModifier`, Python script modifiers, `.corr` JSON sessions, and `VolumetricSceneAdapter` for positive/negative isosurface meshes in `Scene3D`.
* **Asymmetric 16th–84th Empirical Percentile Error Bands:** Shaded empirical 16th–84th frame percentiles across SVG and PDF plots keep skewed non-negative distributions ($g(r)$, PAD, XRD) strictly non-negative across melting or phase-transition transients.

See [docs/CHANGELOG](docs/CHANGELOG) for full release history.

---

## 🌟 Key Capabilities

### 📊 Scientific Calculator Suite (7 Canonical Groups)

| Canonical Group | Core Calculators | Key Outputs |
| :--- | :--- | :--- |
| **Distributions** | RDF / PDF ($J(r), g(r), G(r), H(r)$), PAD($\theta$), DAD($\phi$), 3D SDF | Total & partial curves with 16th–84th percentile trajectory bands, 3D voxel density |
| **Scattering** | $S(Q)$ (3-tier 3D NUFFT / Direct / GPU), Powder XRD (FFT/DST-I & GPU Debye, opt-in Lorch window) | Faber–Ziman partials, 11-element Waasmaier–Kirfel XRD $I(2\theta)$ |
| **Local Order** | Coordination Numbers (CN), Steinhardt ($Q_4, Q_6, W_6$), Tetrahedral Order, Local Entropy ($s_2$), Chirality, Hyperuniformity | Orientational order, two-body excess entropy, Torquato–Stillinger $H$ index |
| **Crystals & Defects** | CNA, PTM, Ackland–Jones, CSP, Diamond ID, Atomic Strain, Wigner–Seitz, Grains, DXA | Phase ID, vacancies/interstitials, grain boundaries, dislocation Burgers vectors |
| **Topology & Pores** | Ring Distribution (RD), Voronoi / Radical (Laguerre) Polyhedra, Clusters, Motifs, H-Bonds, Surface Mesh | Shortest-path rings, Voronoi indices $\langle n_3, n_4, n_5, n_6 \rangle$, accessible pore volume |
| **Dynamics & Phonons** | MSD, VACF, VDOS (2PT fluidicity), Frozen Phonon Harmonic Calculator, IR/Raman | Diffusion ($D_{\text{MSD}}, D_{\text{VACF}}$), relaxation $\tau$, phonon DOS, $C_V$, ZPE |
| **Electronic & ML** | Multi-Backend MLIPs (**MACE**, **ORB-v3**, TorchGNN), Electronic LDOS / TDOS, Eliashberg $\alpha^2 F(\omega)$, Optics | Native GNN forces/energies, electronic DOS, $T_c$, optical constants, PyG graphs |

---

### 🔄 Inverse Modeling: Reverse Monte Carlo + Parallel Tempering
Reconstruct 3D atomic structures directly from experimental or simulation target curves via `correlation_inverse`:

* **Joint Multi-Observable Fitting:** Simultaneously optimizes $g(r)$/$G(r)$, $\text{PAD}(\theta)$, opt-in $S(Q)$ (default ON), and opt-in Waasmaier–Kirfel powder XRD $I(2\theta)$ (default OFF) with live-adjustable weights and smoothed target loading.
* **Fast Incremental Updates:** Double-precision `MutableCell`, triclinic $O(1)$ `CellList`, `BondedNeighborList`, hard $r_{\min}$ exclusions, and soft coordination-window penalties.
* **Parallel Tempering Engine:** TBB-parallel replica ladder with empirical median-$|\Delta E|$ temperature auto-calibration, $T=0$ greedy coldest replica, adaptive stall cooling, multi-scale Gaussian & bond-preserving spherical-arc moves.

![Correlation v5.2 Joint RMC Reconstruction of Amorphous Pd-Si](Images/preview_v5_rmc.png)
*Headless 4-replica Parallel Tempering RMC run on amorphous $\text{Pd–Si}$ (`examples/a-PdSi/a-PdSi.car`): simultaneous recovery of $g(r)$ (including the split first-neighbor doublet), $S(Q)$, and $\text{PAD}(\theta)$ from a random packed box ($\chi^2$: $1.88 \rightarrow 0.034$ in $240\text{k}$ moves).*

---

### 🧩 Modifier Pipeline & Render Studio
* **Non-Destructive Modifier Pipeline:** Compose calculators, expression-based atom selections (`ExpressionSelection`), property computations, slicing, replication, and color coding in the GUI or Python, and save/reload full workflows as `.corr` JSON sessions.
* **Vulkan Viewport & Publication Ray Tracer:** Inspect large trajectories interactively with hardware Vulkan acceleration (or automatic CPU software fallback on headless/remote machines), coordination polyhedra, shell isolation, and a live 2D Mini-HUD; switch to the TBB-parallel BVH ray tracer for ambient-occluded publication renders, quad views, camera animations, and VTK/OBJ/glTF exports.

<p align="center">
  <img src="Images/preview_v5_render_studio.png" alt="Correlation Render Studio BVH Ray-Traced Structure" width="480"/>
</p>
<p align="center"><em>Publication-quality TBB BVH ray-traced render of amorphous Pd-Si generated headlessly via <code>correlation.pipeline.Viewport</code>.</em></p>

---

### ⚡ High-Performance Core & Architecture
* **Multi-Vendor GPU Acceleration:** Unified `GPUBackend` supporting **NVIDIA CUDA** and **AMD HIP** (with automatic CPU fallback) for $S(Q)$, pairwise distance binning, Steinhardt order parameters, and XRD Debye scattering.
* **3-Tier NUFFT & FFT Scattering:** Pruned real-input Type-1 3D NUFFT for exact full-sphere $S(Q)$ on large cells and $O(N_r \log N_r)$ zero-padded FFT/DST-I transforms for powder XRD.
* **Mixed-Precision Numerical Stability:** Default single-precision (`float`) coordinate/histogram storage (`USE_SINGLE_PRECISION=ON`) paired with `uint64_t` count accumulators, `double` hot-loop reductions, `double`-precision RMC `MutableCell`, Welford/Chan variance tracking, and Kahan summation.
* **SIMD, Threading & Zero-Copy I/O:** Optional native **AVX2 / AVX-512** dispatch (`CORRELATION_OPTIMIZE_NATIVE=ON`), oneTBB scaling with `alignas(64)` thread-local workspaces, and `MappedFile` memory-mapped lazy frame seeking across multi-gigabyte trajectories.

<details>
<summary><strong>📂 Comprehensive Format Support (Readers, DFT/MD Results &amp; Export Targets)</strong></summary>

* **Structure & Trajectory Readers** (automatic content-based sniffing via `ReaderFactory`):
  * **Quantum Chemistry & DFT:** VASP (`POSCAR`, `CONTCAR`, `XDATCAR`), Quantum ESPRESSO (`.pwi`, `.pwo`, `.in`, `.out`), CP2K (`.inp`, `.restart`, `.out`), ORCA (`.out`), GPAW (`.gpw`), ABINIT (`.abi`), DFTB+ (`.gen`), CASTEP (`.cell`, `.md`), ONETEP (`.dat`), DMol³ / Materials Studio (`.outmol`, `.car`, `.arc`).
  * **Classical MD & Exchange:** LAMMPS (`.dump`, `.lammpstrj`, `.data`, `.lmp`), GROMACS (`.gro`, `.xtc`, `.trr`), CHARMM / NAMD / Amber (`.pdb`, `.ent`), Extended XYZ (`.xyz`, `.exyz`), CIF (`.cif`).
* **DFT & MD Result Parsers (Calculation Hub):**
  * **CASTEP:** `.castep`, `.bands`, `.phonon`, `.pdos_bin`, `.elnes_bin`, `.magres`, volumetric densities.
  * **VASP:** `OUTCAR`, `OSZICAR`, `DOSCAR`, `PROCAR`, `vasprun.xml`, `LOCPOT`/`CHGCAR`.
  * **LAMMPS:** `log.lammps`, `fix ave` tables.
* **Export Targets:**
  * **Built-in (always on):** CSV, SVG, PNG, native vector PDF, VTK / OBJ / glTF 3D meshes, ZIP bundles, and `.corr` pipeline sessions.
  * **Optional (CMake flags):** HDF5 (`.h5`, requires `-DBUILD_WITH_HDF5=ON`) and Apache Arrow / Parquet (`.parquet`, requires `-DBUILD_WITH_ARROW=ON`).

</details>

---

## 📦 Installation

### Pick Your Install

| Audience / Platform | Recommended Method | Command / Link |
| :--- | :--- | :--- |
| **Desktop GUI (Linux / macOS / Windows)** | Pre-compiled binaries (`AppImage`, `.deb`, `.rpm`, AUR `correlation-bin`, `.dmg`, `.exe`) | [GitHub Releases](https://github.com/Isurwars/Correlation/releases) *(Ubuntu 22.04+ AppImage requires `libfuse2`)* |
| **CLI & Python (Linux / macOS / Windows)** | Conda-Forge / Mamba / Pixi | `conda install -c conda-forge correlation` or `pixi add correlation` |
| **Custom HPC / CUDA / HIP / AVX-512** | Build from source (CMake + Ninja) | Expand **Building from Source** below |

<details>
<summary><strong>🛠️ Building from Source (Prerequisites, Steps &amp; CMake Options)</strong></summary>

#### Prerequisites
* **C++ Compiler:** C++23 compiler (GCC 13+, Clang 16+, MSVC 2022+)
* **Build System:** CMake ≥ 3.24, Ninja or Make, Intel oneTBB development headers
* **GUI (`BUILD_GUI=ON`):** Rust & Cargo (for Slint compilation)
* **Optional:** Vulkan loader + `glslc` (auto-falls back to CPU renderer if absent), FFTW3 (`libfftw3-dev`), HDF5 (`libhdf5-dev`), Apache Arrow (`libarrow-dev`), CUDA Toolkit (12.0+) or ROCm/HIP, LibTorch.

#### Step-by-Step Build
```bash
# 1. Clone the repository
git clone https://github.com/Isurwars/Correlation.git
cd Correlation

# 2. Configure with CMake
cmake -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_GUI=ON \
  -DBUILD_PYTHON_BINDINGS=ON

# 3. Compile
cmake --build build -j$(nproc)

# 4. Run test suite (1,400+ unit, functional, GUI & workflow tests)
ctest --test-dir build -j$(nproc) --output-on-failure
```

#### CMake Build Options

| CMake Flag | Default | Description |
| :--- | :--- | :--- |
| `BUILD_GUI` | `ON` | Compiles the Slint desktop GUI (`build/src/correlation`) |
| `CORRELATION_ENABLE_VULKAN` | `ON` | Hardware-accelerated Vulkan 3D backend (auto CPU fallback) |
| `USE_SINGLE_PRECISION` | `ON` | `float` coordinate/histogram storage (`double` accumulators & RMC `MutableCell`) |
| `BUILD_PYTHON_BINDINGS` | `OFF` | Compiles Python C-extension bindings via pybind11 |
| `BUILD_WITH_CUDA` | `OFF` | Enables NVIDIA CUDA GPU acceleration kernels |
| `BUILD_WITH_HIP` | `OFF` | Enables AMD HIP GPU acceleration kernels |
| `CORRELATION_OPTIMIZE_NATIVE` | `OFF` | Host-specific SIMD flags (`-march=native` / AVX2 / AVX-512) |
| `BUILD_WITH_HDF5` | `OFF` | Enables HDF5 binary export (`--hdf5`) |
| `BUILD_WITH_ARROW` | `OFF` | Enables Apache Arrow / Parquet columnar export (`--parquet`) |
| `BUILD_WASM` | `OFF` | Compiles WebAssembly client-side bindings |
| `CORRELATION_ENABLE_LIBTORCH` | `OFF` | Links LibTorch for native MACE / TorchGNN MLIP inference |

</details>

---

## 🚀 Usage Modes

### 1. Graphical User Interface (GUI)
```bash
# Launch interactive GUI (optionally pass structure file or --autorun)
./build/src/correlation [examples/l-Bi/l-Bi.arc] [--autorun]
```

![Correlation Reverse Monte Carlo Workbench (2,160-Atom Liquid Bi)](Images/preview_v5_rmc_gui.png)

* **Navigation Rail (Panels 0–9):** Launches on **Panel 9 (Project Explorer)** with grouped **Workflow** (`Structure`, `Analysis Setup`, `Calculators`, `Export`), **Inspectors** (`2D Plot`, `3D Scene`), and **Studios** (`Modifier Pipeline`, `Reverse Monte Carlo`, `Calculation Hub`), window-wide drag-and-drop, and 50-step Undo/Redo.
* **Unified Analysis Profile & Compact Setup:** Pick **General Amorphous**, **General Liquid**, any of **8 chemistry templates** (including Crystalline Solids, Liquid Metals, Aqueous, Molten Salts, Oxide/Metallic/Chalcogenide Glasses, Polymers), or **user-saved presets** — with adaptive $r_{\max} \le L_{\min}/2$ PBC clamping and all active parameter cards in one responsive panel.
* **Publication 2D Plots & Vulkan 3D:** Shaded 16th–84th percentile trajectory bands, multi-curve comparison/difference overlays, vector SVG/PNG/PDF export, Vulkan 3D with live 2D Mini-HUD, and one-click **Copy CLI** export.

---

### 2. Command Line Interface (CLI)
Run headlessly in cluster scripts via `correlation-cli` (plus `convert`, `symmetry`, `eos`, `workfunction`, `converge`, `hull`, `build`, `deck`, `bader`, `pipeline` subcommands):

```bash
# Analyze liquid trajectory with smoothed RDF, S(Q), PAD, and XRD (CSV + SVG)
correlation-cli examples/l-Bi/l-Bi.arc -o ./output/l_bi \
  --material liquid \
  --disable-groups local-order,crystals,topology,dynamics,electronic

# Detect space group, Wyckoff positions, and automatic k-path via spglib
correlation-cli symmetry examples/Si/Si.cell --kpath --wyckoffs
```

<details>
<summary><strong>📋 Core CLI Arguments</strong></summary>

| Flag | Parameter | Description |
| :--- | :--- | :--- |
| `-o`, `--output` | `<path>` | Base output path (default: input file stem) |
| `--material` | `<str>` | Material regime: `amorphous`, `liquid`, or `crystalline` (default: `amorphous`) |
| `-g`, `--disable-groups` | `<list>` | Groups to skip: `distributions,scattering,local-order,crystals,topology,dynamics,electronic` |
| `--r-max`, `--r-bin` | `<float>` | Max radius (Å) and bin width (Å); defaults: `20.0/0.02` amorphous, `16.0/0.05` liquid (auto-clamped $\le L_{\min}/2$), `20.0/0.002` crystalline |
| `--r-int-max` | `<float>` | Integration cutoff for $S(Q)$ Fourier transform (default: `12.0` amorphous, `14.0` liquid, `15.0` crystalline) |
| `--q-max`, `--q-bin` | `<float>` | Max scattering vector $Q$ ($\text{Å}^{-1}$) and bin width (`0.02` amorphous, `0.05` liquid, `0.002` crystalline) |
| `--angle-bin`, `--dihedral-bin` | `<float>` | Angular/dihedral bin width in degrees (`0.25°` amorphous, `0.50°/1.0°` liquid, `0.10°` crystalline) |
| `--max-ring-size` | `<int>` | Maximum topological ring size (default: `12`) |
| `--time-step` | `<float>` | Simulation timestep in fs (default: `1.0`) |
| `--min-frame`, `--max-frame` | `<int>` | 1-based frame range (`-1` for all frames) |
| `--smoothing-kernel`, `--smoothing-sigma` | `<str>`, `<float>` | Kernel (`gaussian`, `bump`, `triweight`, `epanechnikov`, `cosine`, `biweight`) & $\sigma$ (`0.14` amorphous, `0.25` liquid, `0.01` crystalline) |
| `--mlip-backend`, `--mlip-model` | `<str>` | MLIP backend (`auto`, `orbv3`, `mace`, `torchgnn`) and model weight path |
| `--csv`, `--hdf5`, `--parquet`, `--zip` | | Output formats (`--hdf5` / `--parquet` require corresponding CMake flags) |

</details>

---

### 3. Python Bindings, Pipeline API & PyTorch Geometric
```python
import correlation
from correlation.pipeline import Pipeline, Viewport, modifiers
import numpy as np

# 1. Build a composable modifier pipeline directly from any supported structure file
pipe = Pipeline("examples/a-PdSi/a-PdSi.car")
pipe.modifiers.append(modifiers.PTM())
pipe.modifiers.append(modifiers.ExpressionSelection("Position.Z < 5.0"))
state = pipe.compute(frame=0)

# 2. Compute structural distributions & access zero-copy NumPy arrays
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

## 📚 Documentation & Contributing

* [Changelog](docs/CHANGELOG) — Detailed version history and release notes
* [Contributing Guide](docs/CONTRIBUTING.md) — Development workflow, coding standards, and PR checklist
* [API Stability](docs/API_STABILITY.md) & [Concurrency Architecture](docs/CONCURRENCY.md) — C++23 / Python contracts and threading invariants
* [Code of Conduct](docs/CODE_OF_CONDUCT.md)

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

<details>
<summary><strong>🙏 Acknowledgments</strong></summary>

* **I.R.** acknowledges SECIHTI and DGAPA-UNAM for postdoctoral fellowship support.
* **D.H.R.** acknowledges DGAPA-UNAM for postdoctoral fellowship support.
* **A.A.V., R.M.V., and A.V.** thank DGAPA-UNAM for continued financial support (Grant Nos. IN104617, IN116520, IN118223, and IN119226).
* **A.A.V., R.M.V., A.V., and I.R.** acknowledge SECIHTI for research project grant support (Grant No. CBF-2025-G-886).
* Simulations and benchmarks were partially conducted at the Supercomputing Center of DGTIC-UNAM and IIM-UNAM.
* Special gratitude to M. A. Carrillo, R. S. Vilchis, S. Calderón, A. de Leon, J. A. Albarran, David A. de Jesús, and A. Perez-Aguiar for testing, benchmarking structures, and feedback.

</details>
