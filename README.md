# SDSS DR19 Spectroscopic Pipeline: Galaxy Metallicity & Element Abundance Across the Hubble Tuning Fork

An end-to-end spectroscopic extraction and chemical abundance pipeline built on **SDSS Data Release 19 (DR19)** to measure gas-phase metallicity, stellar absorption indices, and star formation rates across **12 fine-grained Hubble Tuning Fork (HTF) morphological classes**.

---

## 🔭 Scientific Motivation

While large-scale morphological classification has traditionally relied on computationally expensive image cutouts, our prior work demonstrated that tabular sky-survey features combined with a probability-thresholded **Random Forest + 1D Convolutional Neural Network ensemble ($t = 0.14$)** can classify ~350,000 galaxies across 12 HTF classes at **81.83% primary accuracy** (and **89.07%** with secondary boundary classification).

This repository extends that morphological catalog into spectroscopic astrophysics by linking classified HTF populations with **SDSS DR19** optical spectra. By measuring element abundances relative to Hydrogen ($12 + \log(\text{O/H})$, $\text{N/O}$, $\text{S/O}$, $\text{Ne/O}$, and stellar $\text{Fe}$ indices), the pipeline empirically tests chemical enrichment gradients along the Hubble sequence and helps break photometric degeneracies in bulge-dominated early-type spirals (`Sa`/`SBa`).

---

## ⚙️ Pipeline Architecture

```mermaid
flowchart LR
    A[(MySQL Catalog<br/>RA, DEC, HTF Class)] -->|Batch Query| B[SDSS DR19 SkyServer / SAS<br/>Fetch plate, mjd, fiberid]
    B -->|Download & Cache| C[Raw Optical FITS + SPZLINE]
    C --> D[Rest-Frame Shift &<br/>3rd-Order Continuum Fit]
    D --> E[Balmer Decrement<br/>Dust Extinction Correction]
    E --> F{O III λ4363<br/>SNR Check}
    F -->|High SNR| G[PyNeb 5-Level Atom Solver<br/>Direct Te & ne]
    F -->|Low SNR| H[Strong-Line Calibrations<br/>O3N2 & R23]
    G --> I[(MySQL Abundance &<br/>SFR Profile Store)]
    H --> I
```

### Execution Workflow
1. **Batch Retrieval:** Fetches target galaxies (`RA`, `DEC`, morphological labels) from a local MySQL database using configurable CLI `batch_size` and `offset` parameters.
2. **SDSS DR19 Cross-Matching:** Queries SDSS DR19 spectroscopic tables via `(RA, DEC)` to resolve `plate`, `mjd`, and `fiberid`, caching identifiers back to MySQL to prevent redundant API lookups.
3. **FITS Retrieval & Line Extraction:** Downloads target SDSS FITS spectra locally, ingests pre-measured `SPZLINE` catalog fluxes, and falls back to custom continuum subtraction and Gaussian line-profile fitting for unmeasured emission lines and stellar absorption indices.
4. **Abundance & SFR Profiling:** Applies dust extinction correction, computes Kennicutt (1998) star formation rates, and derives gas-phase chemical abundances before persisting results to MySQL.

---

## 🧪 Target Spectral Lines & Diagnostic Tracers

| Line / Index | Rest Wavelength ($\text{\AA}$) | Primary Astrophysical Diagnostic |
| :--- | :--- | :--- |
| $[\text{O II}]\,\lambda 3727$ | $3727.09$ | Low-ionization Oxygen abundance ($R_{23}$ branch) |
| $[\text{Ne III}]\,\lambda 3868$ | $3868.75$ | Hard ionization parameter & Neon abundance |
| $[\text{O III}]\,\lambda 4363$ | $4363.21$ | Auroral temperature-sensitive line ($T_e$ direct method) |
| $\text{He II}\,\lambda 4685$ | $4685.68$ | High-ionization Wolf-Rayet / AGN diagnostic |
| $\text{H}\beta$ | $4862.68$ | Balmer decrement dust reference & recombination baseline |
| $[\text{O III}]\,\lambda\lambda 4959, 5007$ | $4958.91, 5006.84$ | Gas-phase Oxygen abundance & ionization state |
| $\text{Fe}_{5270}, \text{Fe}_{5335}$ | $\sim 5200\text{–}5350$ | Stellar absorption indices (older stellar population metallicity) |
| $[\text{N II}]\,\lambda\lambda 6548, 6583$ | $6548.05, 6583.45$ | Nitrogen-to-Oxygen enrichment & BPT AGN separation |
| $\text{H}\alpha$ | $6564.61$ | Star Formation Rate (SFR) & Balmer decrement |
| $[\text{S II}]\,\lambda\lambda 6716, 6730$ | $6716.44, 6730.82$ | Electron density ($n_e$) & Sulphur abundance |
| $[\text{S III}]\,\lambda\lambda 9069, 9532$ | $9068.60, 9531.10$ | Near-IR Sulphur ionization & $T_e([\text{S III}])$ calibration |

---

## 📦 Core Library (`SpectralProfiler`)

The `SpectralProfiler` class provides modular, reusable spectroscopic analysis methods:

### Public Interface
* **`corrected_emission_flux()`**: Parses `SPZLINE` FITS extensions for target atomic transitions, backfills missing emission lines or stellar absorption indices directly from raw spectral arrays via private fitting routines, and returns a unified, extinction-corrected flux dictionary.
* **`element_abundance_profile()`**: Orchestrates chemical abundance estimation. Evaluates the signal-to-noise ratio (SNR) of the auroral $[\text{O III}]\,\lambda 4363$ line to dynamically dispatch between the exact physical `PyNeb` solver and strong-line empirical calibrations (`O3N2` and `R23`), returning relative abundances for $\text{O}, \text{N}, \text{C}, \text{S}, \text{Ne},$ and $\text{Fe}$ against $\text{H}$.
* **`star_formation_rate()`**: Computes dust-corrected $\text{H}\alpha$ luminosity from spectroscopic redshift distance and derives instantaneous SFR ($M_\odot\,\text{yr}^{-1}$) using the Kennicutt (1998) calibration.
* **`plot_line_wavelength_vs_flux()`**: Shifts observed FITS spectra to the rest frame and renders diagnostic wavelength cutouts for visual quality assurance of line profiles and continuum fits.

### Internal Computational Routines
* **`__find_rest_wavelength()`**: Transforms observed wavelengths to the galaxy rest frame via $\lambda_{\text{rest}} = \lambda_{\text{obs}} / (1 + z)$ using spectroscopic redshift $z$.
* **`__detect_emission_flux()` & `__fit_line()`**: Masks emission regions, fits a 3rd-order polynomial across adjacent continuum windows to subtract stellar continuum, and fits a least-squares Gaussian profile to integrate total line flux.
* **`__dust_bias_correction()`**: Computes internal nebular extinction from the observed Balmer decrement ($\text{H}\alpha / \text{H}\beta$) relative to the Case B theoretical ratio of $2.86$ and applies wavelength-dependent reddening corrections across all measured lines.
* **`__detect_iron_flux()`**: Measures equivalent absorption flux across the $\text{Fe}_{5270}$ and $\text{Fe}_{5335}$ Lick index passbands to trace older stellar populations.
* **`__direct_metallicity_exact()`**: Uses **`PyNeb`** to solve a 5-level quantum atom model iteratively, coupling electron density $n_e$ (from $[\text{S II}]\,\lambda 6716/\lambda 6730$) and electron temperature $T_e$ (from $[\text{O III}]\,\lambda 4363/\lambda 5007$) to derive direct ionic abundances.
* **`__metallicity_empirical()`**: Implements strong-line calibrations from **Pettini & Pagel (2004)** (`O3N2`) and **Kobulnicky & Kewley (2004)** (`R23`) when auroral $[\text{O III}]\,\lambda 4363$ falls below the SNR threshold.

---

## 🛠️ Tech Stack

| Component | Role |
| :--- | :--- |
| **Python (`astropy`, `PyNeb`, `scipy`, `numpy`)** | FITS ingestion, continuum/Gaussian line fitting, quantum nebular modeling, and abundance calculations |
| **MySQL** | Persistent relational store for galaxy coordinates, SDSS `plate-mjd-fiberid` caching, and extracted line/abundance profiles |
| **Bash & `.env` Control** | Automated batch orchestration and graceful mid-run checkpointing |

---

## 🚀 Getting Started

### 1. Environment Setup
1. Review `setup.sh` and adjust the target installation path if needed (defaults to `/var` on line 10).
2. Run the setup script to create the `astro` virtual environment and install dependencies:
   ```bash
   sh ./setup.sh
   ```

### 2. Running the Pipeline
Activate the virtual environment and launch batch processing with `<batch_size>` and `<offset>`:
```bash
cd /var/astronomy-data-pipeline
source astro/bin/activate
python galaxy_profile_build.py 20 0
```

### 3. Runtime Controls (`.env`)
* **`EXEC_LEVEL`**: Controls pipeline stages per batch:
    * `f` — Spectral line flux extraction & dust correction only
    * `m` — Metallicity & element abundance profiling only
    * `fm` *(default)* — Full end-to-end flux extraction and metallicity profiling
* **`EXEC_ENABLED`**: Set `EXEC_ENABLED=0` in `.env` at any time to cleanly halt execution after the active batch commits to MySQL.

---

## 📚 References & Prior Work

1. **S. Thillayampalam**, *"Morphological Characteristics of Galaxies in Studying Galaxy Evolution via Optimising Classification,"* 2025 IEEE International Conference on Future Machine Learning and Data Science (FMLDS), Los Angeles, CA, USA, 2025, pp. 460–466. DOI: [`10.1109/FMLDS67896.2025.00088`](https://doi.org/10.1109/FMLDS67896.2025.00088)
2. **S. Thillayampalam**, *"Application of Probability into Photometric Study in Resolving Galaxy Morphological Complexity,"* Presented in Los Angeles, CA, USA, September 2026 *(IEEE Xplore indexing pending)*.
3. **Kennicutt, R. C.** (1998), *Star Formation in Galaxies Along the Hubble Sequence*, ARA&A, 36, 189.
4. **Pettini, M. & Pagel, B. E. J.** (2004), *O3N2 and N2 abundance indicators*, MNRAS, 348, L59.
5. **Kobulnicky, H. A. & Kewley, L. J.** (2004), *Metallicities of $0.3 < z < 1.0$ Galaxies in the GOODS-North Field*, ApJ, 617, 240.

---

## 👤 Author
**Sujith Thillayampalam**  
School of Computing Science and Digital Media, Robert Gordon University  
Email: [s.thillayampalam@rgu.ac.uk](mailto:s.thillayampalam@rgu.ac.uk)
