# StressStrain (`ssfit`)

Interactive stress-strain and hardening curve fitting tool in Julia for metals and elasto-plastic / rate-dependent materials. It provides a CImGui + ImPlot desktop GUI for data import, toe-in compensation, modulus estimation, parametric and spline hardening fits, multi-rate joint fitting, and direct export to FEA solver material cards or delimited text.

## Installation

### As a Julia App (`ssfit`, Julia 1.12+)

Install `ssfit` directly from the repository or a local clone using Julia's package manager:

```julia
julia> ]
pkg> app add https://github.com/barabule/StressStrain.git
```

Or from a local checkout:

```bash
julia -e 'using Pkg; Pkg.Apps.develop(path = ".")'
```

Ensure `~/.julia/bin` is on your `PATH`, then launch from any terminal:

```bash
ssfit
ssfit curve1.csv curve2.csv
```

### As a Julia Package

```julia
julia> ]
pkg> add https://github.com/barabule/StressStrain.git
```

Then start the GUI from Julia:

```julia
using StressStrain
launch_gui()
```

You can also pass initial data directly:

```julia
data = (; strain = ..., stress = ...)
launch_gui(data)
```

## Basic Usage

### 1. Loading Data

- Click **Load File...** or drag and drop `.csv` / `.txt` / `.dat` files onto the window (or pass file paths as arguments to `ssfit`).
- In the **Import Data** dialog, select the strain/stress columns, unit multipliers, strain rate (`[1/s]`), and whether the data is already true stress. Use **Clean Abnormal Points** if needed and click **Import**.
- In **Loaded Curves**, toggle visibility, pick an accent color from the 12-color palette, reorder curves with the up/down buttons, or click **Sort ^ / v** to sort by strain rate.

### 2. Fitting

- **Elastic & Cutoff Bounds**: Drag the dashed vertical lines on the plot for **Elastic range end** and **Cutoff strain** (enable **Toe-in Line** in Visibility if toe-in compensation is needed).
- **Resampling**: Decimate or smooth the base curve in **True Stress & Resampling**.
- **Modulus & Offset**: Adjust **Elastic Range** and **Plastic Offset**, or enter **E [MPa]** and toggle **Fix Modulus**. Enable **Sync** to link the $E$ modulus across all visible curves.
- **Hardening Fit**: Choose a parametric law (`Swift`, `Voce`, `HockettSherby`, `StoughtonYoon`, `SwiftVoce`, `Bilinear`) or non-parametric spline (`Linear`, `PCHIP`, `I-Spline`, `BSplineApprox`), set **Extrapolate To**, and optionally enable **Joint Multi-Rate Fit**, **Enforce Monotonicity**, and **Enforce Non-Crossing**. See [Data Preparation Pipeline & Hardening Models](docs/pipeline_and_models.md) for a detailed breakdown of each stage and model.

### 3. Exporting

In the **Export** section, set the number of **Points** and click **Export to** to open the export dialog:

- Select the **Solver**, **Material Model**, and target **Units** (Length, Time, Mass; scaled automatically from the app's internal `mm-s-tonne-MPa-N` units, with density entered in `g/cm^3`).
- Only visible, fitted curves are exported. Multi-curve exports share a common overlapping strain grid (except separate-file text exports).

## Export Options (Solvers & Material Cards)

| Solver | Model / Format | Extension | Notes |
| :--- | :--- | :--- | :--- |
| **LS-DYNA** | `MAT_024` (`*MAT_PIECEWISE_LINEAR_PLASTICITY`) | `.k` | `*DEFINE_CURVE` (1 curve) or `*DEFINE_TABLE_2D` + `*DEFINE_CURVE` (multi-rate), optional `VP` and `ln(rate)` |
| **LS-DYNA** | `MAT_089` (`*MAT_PLASTICITY_POLYMER`) | `.k` | Uses max $E$ of active curves and fitted true stress-strain curves |
| **Radioss / OpenCourant** | `LAW36` (`/MAT/LAW36`) | `.rad` | Tabulated piecewise linear elastoplasticity with `/FUNCT` curves |
| **ANSYS APDL** | `MISO` (`TB,MISO` + `TB,RATE`) | `.inp` | Isotropic multilinear hardening with `TB,RATE` scaling; optional true stress-strain mode |
| **ANSYS Engineering Data** | `XML` (`MatML_Doc` / `EngineeringData`) | `.xml` | Single-curve export (dropdown when multiple active) with Density, Isotropic Elasticity, and Multilinear Isotropic Hardening in Ansys units (`mm`, `sec`, `MPa`, `kg/m^3`) |
| **PAM-CRASH** | `MAT103` (`MATER / 103` + `FUNCT`) | `.pc` | Shell elastoplastic material card with tabulated rate curves |
| **Abaqus** | `PLASTIC` (`*ELASTIC`, `*PLASTIC`, `*RATE DEPENDENT`) | `.inp` | Isotropic plasticity with `*RATE DEPENDENT, TYPE=YIELD RATIO` for multi-rate |
| **Nastran / OptiStruct** | `MATS1` (`MAT1`, `MATS1`, `TABLES1`) | `.fem` | Isotropic elastoplasticity; exports the lowest strain-rate active curve |
| **None** | `CSV`, `Tab Delimited`, `Space Delimited`, `Semicolon Delimited` | `.csv`, `.tsv`, `.txt` | Export hardening and/or fitted true stress-strain curves in a single common-X file or separate per-curve files |
