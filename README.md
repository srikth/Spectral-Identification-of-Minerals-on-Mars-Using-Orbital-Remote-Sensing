# Spectral Identification of Minerals on Mars Using Orbital Remote Sensing

**Author:** Srikanth

## Overview
Orbital imaging spectrometers—such as the Compact Reconnaissance Imaging Spectrometer for Mars (**MRO/CRISM**) and **Mars Express/OMEGA**—detect aqueous alteration minerals across the Martian surface by measuring reflected sunlight in the visible to short-wave infrared (**VNIR/SWIR**, ~1.0–2.65 µm). Diagnostic vibrational overtones and combination bands of \(\text{H}_2\text{O}\), \(\text{OH}^-\), metal-\(\text{OH}\), and \(\text{CO}_3^{2-}\) allow planetary scientists to reconstruct past aqueous environments and habitability conditions.

This repository models synthetic orbital reflectance spectra across **1.00 µm to 2.65 µm** (with realistic continuum slopes and sensor noise) to characterize and distinguish five key Martian alteration mineral groups against unweathered basaltic/dust-covered terrain.

---

## Diagnostic Spectral Signatures (1.00 – 2.65 µm)

| Mineral / Surface Class | Diagnostic Absorption Bands (µm) | Physical / Vibrational Origin | Geochemical Significance |
| :--- | :--- | :--- | :--- |
| **Al Phyllosilicate** (e.g., kaolinite, montmorillonite) | **~1.41 µm**, **~1.92 µm**, **~2.21 µm** | \(\text{OH}\) stretch overtone (1.41 µm), \(\text{H}_2\text{O}\) combination (1.92 µm), and sharp \(\text{Al–OH}\) combination band (2.21 µm) | Intense, open-system leaching under neutral-to-acidic conditions |
| **Fe/Mg Smectite** (e.g., nontronite, saponite) | **~1.42 µm**, **~1.92 µm**, **~2.31 µm** | \(\text{OH}\) / \(\text{H}_2\text{O}\) hydration bands plus shifted \(\text{Fe/Mg–OH}\) combination band at ~2.31 µm | Neutral-to-alkaline aqueous alteration; widespread in Noachian crust |
| **Mg Carbonate** (e.g., magnesite) | **~1.92 µm** (weak), **~2.31 µm**, **~2.51 µm** | Paired \(\text{CO}_3^{2-}\) vibrational overtone/combination bands near 2.31 µm and 2.51 µm | Carbon sequestration in neutral/alkaline waters; key astrobiological target |
| **Monohydrated Sulfate** (e.g., kieserite) | **~2.13 µm**, **~2.42 µm** | Broad, shifted \(\text{H}_2\text{O}\) structural band near ~2.13 µm and \(\text{S–O}\) / \(\text{OH}\) feature at ~2.42 µm (lacks sharp 1.4/1.9 µm bands) | Arid, evaporative, or acidic low-water-activity environments |
| **Polyhydrated Sulfate** (e.g., gypsum, epsomite) | **~1.43 µm**, **~1.94 µm**, **~2.43 µm** | Broad, deep structural \(\text{H}_2\text{O}\) bands at ~1.43 µm and ~1.94 µm with a ~2.43 µm drop-off | High-hydration evaporitic basins and late-stage brines |
| **Bland Surface** | Featureless continuum | Monotonic positive spectral slope with stochastic sensor noise | Unaltered basaltic regolith or spectrally neutral Martian dust |

---

## Methodology & Workflow
1. **Spectral Continuum & Noise Modeling:** Generates baseline reflectance profiles across the \(1.00 - 2.65\ \mu\text{m}\) SWIR window incorporating linear continuum slopes and Gaussian instrument noise.
2. **Absorption Band Synthesis:** Models mineral-specific Gaussian/Lorentzian absorption features parameterized by band center (\(\lambda_0\)), full width at half maximum (FWHM), and band depth.
3. **Summary Parameter & Band-Depth Extraction:** Evaluates relative band depths (e.g., `BD1400`, `BD1900`, `BD2100`, `BD2210`, `D2300`, `BD2500`) analogous to standard CRISM spectral summary products to separate overlapping mineral phases.
4. **Vertical Offset Visualization:** Applies scaled reflectance offsets to enable clear visual comparison of diagnostic band positions across multiple mineral endmembers.

---

## Repository Structure
```text
├── src/
│   ├── spectra_generator.py # Synthetic SWIR reflectance & absorption band modeling
│   ├── band_indices.py      # CRISM-style spectral summary parameters & band depth metrics
│   └── classifier.py        # Spectral angle / feature-based mineral identification
├── results/
│   └── mineral_spectra.png  # Vertically offset reflectance spectra (1.00–2.65 µm)
├── main.py                  # End-to-end simulation and spectral plotting script
└── requirements.txt         # Python dependencies (NumPy, SciPy, Matplotlib)
```

---

## Getting Started

### Prerequisites
* Python 3.9+
* `numpy`, `scipy`, `matplotlib`

### Installation & Execution
```bash
git clone https://github.com
cd Spectral-Identification-of-Minerals-on-Mars-Using-Orbital-Remote-Sensing
pip install -r requirements.txt
python main.py
```
