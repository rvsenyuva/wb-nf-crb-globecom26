# Wideband Compressed-Domain Cramér–Rao Bounds for Near-Field Channel Estimation under Hybrid XL-MIMO

**IEEE GLOBECOM 2026** — Signal Processing for Communications Track

[![arXiv](https://img.shields.io/badge/arXiv-2604.08531-b31b1b.svg)](https://arxiv.org/abs/2604.08531)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19487208.svg)](https://doi.org/10.5281/zenodo.19487208)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

R. V. Şenyuva, Maltepe University, Istanbul, Turkey

---

## Abstract

Wideband OFDM extremely large-scale MIMO (XL-MIMO) in the near-field Fresnel regime produces per-subcarrier compressed covariances that diverge significantly from the narrowband centre-frequency model at practical 5G NR bandwidths, rendering single-frequency estimators biased. This paper derives the wideband compressed-domain Cramér–Rao bound (CRB) under hybrid analog–digital compression and decomposes the Fisher information gain into a dominant data-diversity component and a secondary geometric-diversity component. Results at 28 GHz with 256 antennas and bandwidths up to 800 MHz reveal that wideband processing provides 27+ dB CRB improvement over the narrowband bound.

## Repository Contents

```
matlab/
  wb_crb_globecom2026.m              — CRB computation (Figs. 2–4)
  wb_mismatch_heatmap_globecom2026.m — Covariance mismatch heatmap (Fig. 1)
csv/
  fig1_mismatch_summary.csv          — peak mismatch per bandwidth
  fig1_mismatch_B100MHz.csv          — mismatch heatmap data, B = 100 MHz
  fig1_mismatch_B400MHz.csv          — mismatch heatmap data, B = 400 MHz
  fig1_mismatch_B800MHz.csv          — mismatch heatmap data, B = 800 MHz
  fig1_alpha_B100MHz.csv             — subcarrier frequency ratios, B = 100 MHz
  fig1_alpha_B400MHz.csv             — subcarrier frequency ratios, B = 400 MHz
  fig1_alpha_B800MHz.csv             — subcarrier frequency ratios, B = 800 MHz
  fig2_crb_vs_bw.csv                 — CRB vs bandwidth data
  fig3_crb_vs_range.csv              — CRB vs range data
  fig4_crb_vs_nrf.csv                — CRB vs N_RF data
  simulation_parameters.csv          — full parameter table (Table I)
figures/
  fig1_mismatch_heatmap.pdf
  fig2_crb_vs_bw.pdf
  fig3_crb_vs_range.pdf
  fig4_crb_vs_nrf.pdf
```

## Reproducing the Figures

### Requirements

- MATLAB R2021a or later (tested on R2025b)
- No additional toolboxes required

### Instructions

1. Clone this repository:
   ```
   git clone https://github.com/rvsenyuva/wb-nf-crb-globecom26.git
   cd wb-nf-crb-globecom26/matlab
   ```

2. Generate Fig. 1 (covariance mismatch heatmap):
   ```matlab
   run('wb_mismatch_heatmap_globecom2026.m')
   ```

3. Generate Figs. 2–4 (CRB analysis):
   ```matlab
   run('wb_crb_globecom2026.m')
   ```

4. Organise outputs into repo folders:
   ```bash
   mv *.csv ../csv/
   mv *.pdf ../figures/
   ```

Both scripts produce PDF figures and CSV data files in the current directory. Random seed is fixed (`rng(42, 'twister')`) for exact reproducibility.

## Simulation Parameters

| Parameter | Symbol | Value |
|-----------|--------|-------|
| Carrier frequency | f_c | 28 GHz |
| Element spacing | d | λ_c / 2 |
| Array elements | M | 256 |
| RF chains | N_RF | 16 (default) |
| Subcarrier spacing | Δf | 120 kHz (5G NR numerology 3) |
| Bandwidth sweep | B | 50–800 MHz |
| Subcarriers (CRB) | K_s | 512 |
| Paths | L | 1 |
| Default angle | θ | 40° |
| Default range | r | 5 m |
| SNR | — | 10 dB |
| Snapshots | N | 64 |

## Key Results

- **Covariance mismatch:** Exceeds 5% at all tested bandwidths; reaches 64% at B = 100 MHz, 177% at B = 400 MHz, and 194% at B = 800 MHz.
- **Data diversity:** Dominant CRB gain mechanism, scaling as 10·log₁₀(K_s) dB (~27.1 dB at K_s = 512).
- **Geometric diversity:** Secondary gain of +0.70 dB (range) at B = 400 MHz, growing with fractional bandwidth.
- **Compression gap:** ~12.6 dB at N_RF = 16, narrowing to ~9.4 dB at N_RF = 32.

## Citation

If you use this code, please cite:

```bibtex
@inproceedings{senyuva2026wbcrb,
  author    = {\c{S}enyuva, R{\i}fat Volkan},
  title     = {Wideband Compressed-Domain {Cram\'{e}r--Rao} Bounds for
               Near-Field Channel Estimation under Hybrid {XL-MIMO}},
  booktitle = {Proc. IEEE Global Communications Conference (GLOBECOM)},
  year      = {2026},
  address   = {Macau S.A.R., China}
}
```

## Related Work

- **Paper B (narrowband predecessor):** R. V. Şenyuva, "Covariance-Domain Near-Field Channel Estimation under Hybrid Compression: USW/Fresnel Model, Curvature Learning, and KL Covariance Fitting," *IEEE Trans. Wireless Commun.*, submitted Mar. 2026. [Online]. Available: https://arxiv.org/abs/2603.28918.

## License

MIT License. See [LICENSE](LICENSE) for details.
