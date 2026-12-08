# Physics Bachelor's Degree Code Repository

Collection of physics coursework, numerical simulations, data analyses, and
reports developed during the Physics degree. The repository contains
Jupyter notebooks, Python scripts, astrophysical data, figures, PDFs, and
native executables. The projects are mostly independent and are written in
Catalan or Spanish.

## Repository map

| Folder | Contents |
| --- | --- |
| [`Astrophysics/`](./Astrophysics) | Cepheid variable-star period analysis, SigSpec frequency-spectrum tools, phase diagrams, light-curve data, and the associated report |
| [`Classical_mech/`](./Classical_mech) | Numerical exercises for classical mechanics, including a harmonic oscillator and central-force problems |
| [`Diff_eqs/`](./Diff_eqs) | Differential-equation exercises on competing species and the Euler and Heun methods |
| [`Num_methods/`](./Num_methods) | Numerical-methods notebooks: Monte Carlo integration, Feigenbaum universality, random noise/correlation, distribution transformation, maximum likelihood, Kolmogorov-Smirnov tests, and Brownian motion |
| [`Statistical_mech/`](./Statistical_mech) | Statistical-mechanics simulations for a three-level system and virial-coefficient analysis |
| [`Cardiac_Ablation_Simulation/`](./Cardiac_Ablation_Simulation) | One-dimensional heat-equation models of cardiac ablation using explicit Euler, implicit Euler, and Crank-Nicolson methods |
| [`Solar_Panels_simulation/`](./Solar_Panels_simulation) | Earth-orbit, apparent-Sun position, and photovoltaic-energy simulations for Cardedeu |

## Project overview

### Astrophysics

The main notebook is [`Cepheids.ipynb`](./Astrophysics/Cepheids.ipynb). It
processes Cepheid observations and searches for periodic signals in the
light-curve data. `Cepheid Data - code.csv` and `Cepheid Data.xlsx` contain
period/magnitude data, while [`Cepheids_delivery.pdf`](./Astrophysics/Cepheids_delivery.pdf)
is the delivered report.

[`Statement and data/`](./Astrophysics/Statement%20and%20data) is kept as the
original statement and data archive: it includes the assignment PDFs,
`SigSpec.c`, 32-bit and 64-bit Windows executables, and per-star
`*.dat`/result folders. The other `*.dat` files in [`Astrophysics/`](./Astrophysics)
contain the Cepheid light curves used for phase diagrams.

### Classical mechanics

[`Exercises.ipynb`](./Classical_mech/Exercises.ipynb) contains solved
notebook exercises for harmonic motion and central-force mechanics, with
matplotlib plots and numerical calculations.

### Differential equations

- [`euler_heun.ipynb`](./Diff_eqs/euler_heun.ipynb) compares Euler and Heun
  numerical methods.
- [`competition_species.ipynb`](./Diff_eqs/competition_species.ipynb)
  analyzes competing interacting-species equations and their analytical
  and numerical solutions.

### Numerical methods

The notebooks under [`Num_methods/`](./Num_methods) cover:

- `Pr0_Universalidad_de_Feigenbaum.ipynb` - logistic-map dynamics and
  Feigenbaum universality.
- `Pr1_Montecarlo` - Monte Carlo estimation of pi and numerical
  integration; this file is a notebook despite having no `.ipynb`
  extension.
- `Pr2_Soroll i correlacions.ipynb` - random distributions, noise, and
  correlation factors.
- `Pr3_Transformacio.ipynb` - inverse distribution-transform sampling.
- `Pr4_Likelihood.ipynb` - maximum-likelihood and likelihood-ratio
  analysis.
- `Pr5_Kolmogorov.ipynb` - Kolmogorov-Smirnov distribution fitting.
- `Pr6_Brownià.ipynb` - one-dimensional Brownian-motion simulations.
- `Flix Excel_killer.ipynb` - an introductory pandas/DataFrame exercise.

### Statistical mechanics

[`Simulacio TMe 3 nivells.ipynb`](./Statistical_mech/Simulacio%20TMe%203%20nivells.ipynb)
contains a three-level thermodynamics simulation. The second analysis
uses [`entrega 4.csv`](./Statistical_mech/entrega%204.csv) and
[`Entrega 4 codi`](./Statistical_mech/Entrega%204%20codi), a notebook
without a `.ipynb` extension that fits virial-coefficient data.

### Cardiac ablation

The project in [`Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main)
solves the one-dimensional heat equation for the interventricular septum
during ablation. The scripts implement explicit Euler
([`eulerexplicito.py`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/eulerexplicito.py)),
implicit Euler
([`eulerimplicit.py`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/eulerimplicit.py)),
and Crank-Nicolson
([`crank-nicholson.py`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/crank-nicholson.py)).
Shared routines are in
[`funcions.py`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/funcions.py);
[`soluciotemps.py`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/soluciotemps.py)
focuses on temporal comparisons. Generated plots are stored in
[`figures/`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/figures),
and [`project_documentation.pdf`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/project_documentation.pdf)
is the project report.

### Solar panels

The project in [`Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/`](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main)
models Earth's orbit, the Sun's apparent position in Cardedeu, and
photovoltaic energy production. The [`codi/`](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi)
folder contains orbital, coordinate, comparison, and energy scripts.
Results are stored in [`figures/`](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures),
and [`Pràctica 2 .pdf`](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/Pr%C3%A0ctica%202%20.pdf)
is the submitted report.

## Setup

Python 3 and Jupyter are required for notebooks.

```bash
python -m pip install numpy scipy pandas matplotlib jupyter
```

The cardiac-ablation project declares only `numpy` and `matplotlib` in
its [`requirements`](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/requirements)
file:

```bash
python -m pip install -r Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/requirements
```

Google Colab support is used in several notebooks. In particular, some
notebooks mount Google Drive and refer to paths below `/content/drive/My Drive/`.
Those paths must be changed to local paths before running the notebooks
outside Colab.

On Windows, open this repository in VS Code and launch Jupyter or run:

```powershell
python -m jupyter notebook
```

## Running the standalone projects

From the repository root:

```bash
python Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/crank-nicholson.py
python Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/eulerexplicito.py
python Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/eulerimplicit.py

python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/trajectoria.py
python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/posiciosolcardedeu.py
python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/energiagenerada.py
python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/comparativa_metodes.py
```

Generated images are written to project `figures/` directories.

## Notes

- Some notebooks include assignment instructions and have personal
  identifiers, email addresses, and fixed Google Colab/Drive paths. Review
  and update these before reproducing or publishing the work.
- Several names contain Catalan or Spanish accents and spaces. Use quotes
  or tab completion in the terminal.
- Astrophysics result folders are generated from SigSpec and contain
  intermediate spectra, residuals, and result files.
- PDFs and spreadsheets are source deliverables or supporting data; they
  are not generated by all Python scripts.
