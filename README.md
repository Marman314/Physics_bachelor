# Physics Bachelor's Degree Portfolio

<div align="center">

**Numerical simulations, scientific computing, and physics coursework**

![Python](https://img.shields.io/badge/Python-3776AB?style=for-the-badge&logo=python&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-F37626?style=for-the-badge&logo=jupyter&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-013243?style=for-the-badge&logo=numpy&logoColor=white)
![Matplotlib](https://img.shields.io/badge/Matplotlib-11557C?style=for-the-badge)
![SciPy](https://img.shields.io/badge/SciPy-8CAAE6?style=for-the-badge&logo=scipy&logoColor=white)

Astrophysics · Numerical methods · Differential equations · Statistical mechanics · Computational physics

</div>

---

## Visual highlights

<table>
  <tr>
    <td align="center" width="50%">
      <a href="./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/figures/crank.png">
        <img src="./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/figures/crank.png" alt="Cardiac ablation temperature simulation" width="100%">
      </a>
      <strong>Cardiac ablation</strong><br>
      Heat propagation through cardiac tissue
    </td>
    <td align="center" width="50%">
      <a href="./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures/produccio_anual_optima.png">
        <img src="./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures/produccio_anual_optima.png" alt="Annual photovoltaic energy production" width="100%">
      </a>
      <strong>Solar energy</strong><br>
      Photovoltaic production through the year
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <a href="./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures/trajectoriaterra.png">
        <img src="./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures/trajectoriaterra.png" alt="Earth orbital trajectory" width="100%">
      </a>
      <strong>Celestial mechanics</strong><br>
      Earth's simulated orbit around the Sun
    </td>
    <td align="center" width="50%">
      <a href="./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures/comparativa_error_metodes.png">
        <img src="./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures/comparativa_error_metodes.png" alt="Numerical method error comparison" width="100%">
      </a>
      <strong>Numerical integration</strong><br>
      Accuracy comparison between integration methods
    </td>
  </tr>
</table>

---

## Featured projects

| Project | Focus | Explore |
| :--- | :--- | :---: |
| **Cardiac ablation simulation** | 1D heat equation · Explicit/implicit Euler · Crank-Nicolson | [Project](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main) · [Graphs](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/figures) · [Report](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/project_documentation.pdf) |
| **Solar panel simulation** | Orbital mechanics · Coordinate systems · Solar irradiance | [Project](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main) · [Graphs](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/figures) · [Report](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/Pr%C3%A0ctica%202%20.pdf) |
| **Cepheid variable analysis** | Period search · Light curves · Phase diagrams · SigSpec | [Notebook](./Astrophysics/Cepheids.ipynb) · [Data](./Astrophysics) · [Report](./Astrophysics/Cepheids_delivery.pdf) |

---

## Repository map

| Area | Subjects and implementations |
| :--- | :--- |
| [Astrophysics](./Astrophysics) | Cepheid period analysis, frequency spectra, phase diagrams, observational data |
| [Classical mechanics](./Classical_mech) | Harmonic motion, central-force problems, numerical exercises |
| [Differential equations](./Diff_eqs) | Euler and Heun methods, competing-species models |
| [Numerical methods](./Num_methods) | Monte Carlo · Feigenbaum universality · noise/correlation · likelihood · Kolmogorov · Brownian motion |
| [Statistical mechanics](./Statistical_mech) | Three-level thermodynamic simulation · virial-coefficient fitting |
| [Cardiac ablation](./Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main) | One-dimensional heat transport for IVS tissue during ablation |
| [Solar panels](./Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main) | Earth's orbit, solar position, and photovoltaic energy production |

---

## Numerical methods notebook

The [Num_methods](./Num_methods) folder contains:

- [Feigenbaum universality](./Num_methods/Pr0_Universalidad_de_Feigenbaum.ipynb) — logistic-map dynamics
- [Monte Carlo](./Num_methods/Pr1_Montecarlo) — integration and estimation
- [Noise and correlations](./Num_methods/Pr2_Soroll%20i%20correlacions.ipynb)
- [Distribution transformation](./Num_methods/Pr3_Transformacio.ipynb)
- [Maximum likelihood](./Num_methods/Pr4_Likelihood.ipynb)
- [Kolmogorov-Smirnov analysis](./Num_methods/Pr5_Kolmogorov.ipynb)
- [Brownian motion](./Num_methods/Pr6_Browni%C3%A0.ipynb)
- [Pandas and dataframes](./Num_methods/Flix%20Excel_killer.ipynb)

---

## Quick start

Install the scientific Python stack:

```powershell
python -m pip install numpy scipy pandas matplotlib jupyter
```

Start Jupyter:

```powershell
python -m jupyter notebook
```

Run a cardiac-ablation simulation:

```powershell
python Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/crank-nicholson.py
python Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/eulerexplicito.py
python Cardiac_Ablation_Simulation/Cardiac-Ablation-Simulation-main/eulerimplicit.py
```

Run a solar-simulation script:

```powershell
python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/trajectoria.py
python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/posiciosolcardedeu.py
python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/energiagenerada.py
python Solar_Panels_simulation/Simulacio-Panells-Solars-Cardedeu-main/codi/comparativa_metodes.py
```

Generated images are written to each project's `figures/` directory.

---

## Notes

- Most content is written in Catalan or Spanish.
- Several notebooks contain Google Colab/Drive paths or personal identifiers.
  Update those paths before reproducing the analyses outside Colab.
- The astrophysics folder includes original assignments, SigSpec executables,
  intermediate spectra, residuals, and generated result folders.
- Several course files have no `.ipynb` extension even though they are
  Jupyter notebooks.
