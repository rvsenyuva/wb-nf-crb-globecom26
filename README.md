# Wideband Compressed-Domain Cramer-Rao Bounds for Near-Field XL-MIMO: Data and Geometric Diversity Decomposition

**IEEE GLOBECOM 2026** - Signal Processing for Communications Track. Accepted for publication. To appear 7-11 December 2026, Macau S.A.R., China.

[![arXiv](https://img.shields.io/badge/arXiv-2604.08531-b31b1b.svg)](https://arxiv.org/abs/2604.08531)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19487207.svg)](https://doi.org/10.5281/zenodo.19487207)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

R. V. Senyuva, Maltepe University, Istanbul, Turkey

---

## Abstract

Wideband OFDM extremely large-scale MIMO (XL-MIMO) in the near-field Fresnel regime produces per-subcarrier compressed covariances that diverge significantly from the narrowband centre-frequency model at practical 5G NR bandwidths, rendering single-frequency estimators biased. This paper derives the wideband compressed-domain Cramer-Rao bound (CRB) under hybrid analog-digital compression and decomposes the Fisher information gain into a dominant data-diversity component and a residual driven by beam squint interacting with the analog combiner under hybrid compression. Results at 28 GHz with 256 antennas and bandwidths up to 800 MHz reveal that wideband processing provides 27+ dB CRB improvement over the narrowband bound.

## Repository Contents

```
matlab/
  wb_crb_globecom2026.m              - CRB computation (Figs. 2-4)
  wb_mismatch_heatmap_globecom2026.m - Covariance mismatch heatmap (Fig. 1)
csv/
  fig1_mismatch_summary.csv          - peak mismatch per bandwidth
  fig1_mismatch_B100MHz.csv          - mismatch heatmap data, B = 100 MHz
  fig1_mismatch_B400MHz.csv          - mismatch heatmap data, B = 400 MHz
  fig1_mismatch_B800MHz.csv          - mismatch heatmap data, B = 800 MHz
  fig1_alpha_B100MHz.csv             - subcarrier frequency ratios, B = 100 MHz
  fig1_alpha_B400MHz.csv             - subcarrier frequency ratios, B = 400 MHz
  fig1_alpha_B800MHz.csv             - subcarrier frequency ratios, B = 800 MHz
  fig2_crb_vs_bw.csv                 - CRB vs bandwidth data
  fig3_crb_vs_range.csv              - CRB vs range data (panel (b) is the
                                        full-Jacobian bound, see Revision
                                        Artefacts below)
  fig4_crb_vs_nrf.csv                - CRB vs N_RF data
  simulation_parameters.csv          - full parameter table (Table I)
  stageD/
    stageD_D1_ctg.csv                - full-Jacobian range-bound decomposition
                                        (config x range grid); required by
                                        wb_crb_globecom2026.m for Fig. 3 panel (b)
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

3. Generate Figs. 2-4 (CRB analysis):
   ```matlab
   run('wb_crb_globecom2026.m')
   ```

4. Organise outputs into repo folders:
   ```bash
   mv *.csv ../csv/
   mv *.pdf ../figures/
   ```

Both scripts produce PDF figures and CSV data files in the current directory. Random seed is fixed (`rng(42, 'twister')`) for exact reproducibility.

Note: as of the CT-G range-bound correction (see Revision Artefacts below),
`wb_crb_globecom2026.m` also reads `../csv/stageD/stageD_D1_ctg.csv` when
generating Fig. 3. This file must be present at that relative path (i.e.
`csv/stageD/stageD_D1_ctg.csv` from the repository root) before running
Step 3.

## Revision Artefacts (Post-Submission CT-A Bound-Scale Check)

Following reviewer comments requesting a bound-scale and SNR-dependence check,
the estimator validation below (tasks CT-A1, CT-A2) was performed against the
wideband compressed-domain CRB derived in this paper. This is a check of
bound scale and SNR dependence; it does not assert bound tightness or
efficiency at every SNR.

### Configuration

| Parameter | Value |
|---|---|
| f_c | 28 GHz |
| M | 256 |
| N_RF | 16 |
| K_s | 64 |
| N_snap | 64 |
| B | 400 MHz |
| theta_0 | 40 deg |
| r_0 | 5 m |
| d | 1 |
| Random seed | rng(42) (first random call in the combiner) |

SNR grid: {-20, -17.5, -15, -10, -5, 0, 5, 10} dB.
N_MC per point: 1400 at -20, -17.5, -15 dB; 600 at all other points.
K_COARSE = 8, N_CAND = 200, maxit = 400.

### Contents

```
matlab/ctA1/  - CT-A1 estimator validation (frozen estimator + smoke/validation/Monte Carlo scripts)
matlab/ctA2/  - CT-A2 SNR sweep and pre-flight diagnostics
csv/ctA1/     - CT-A1 CSV outputs and console logs
csv/ctA2/     - CT-A2 CSV outputs and console logs
figures/ctA_fig.pdf - CT-A2 sweep figure
```

`ctA2_sweep_trials.csv` (~13,600 rows) is the canonical trial-level record;
`ctA2_sweep_summary.csv` is derived from it. The PF-1 scripts
(`ctA2_pf1*`) are pre-flight diagnostics, not required to reproduce the
figure.

### Reproducing the CT-A2 figure

```matlab
cd matlab/ctA2
run('ctA2_sweep.m')
run('ctA2_ctA_figure.m')
```

Requires MATLAB R2025b, base MATLAB plus Parallel Computing Toolbox
(`parfor`). No Statistics Toolbox is required: confidence intervals are
nonparametric bootstraps, and the Wilson interval and McNemar p-value are
closed-form. Sweep runtime is approximately 26 minutes on 6 parallel
workers.

## Revision Artefacts (Post-Submission CT-G Range-Bound Correction)

Following reviewer comments on the Jacobian used in the manuscript's range
Cramer-Rao bound (RK-1), Fig. 3 panel (b) (sqrt(CRB_r) vs. range) was
regenerated under the full-Jacobian bound
`CRB_r = T_omega + T_kappa + T_cross`, replacing the version that used only
`T_kappa` (Eq. (19) of the manuscript, which treats theta as known when
converting kappa-variance to range-variance). The correction reaches
+0.691 dB at r = 1 m and is negligible (0.023 dB) at the r = 5 m operating
point, so the paper's four locked worked-example anchors are unaffected.
Fig. 3 panel (a) (sqrt(CRB_theta) vs. range) is unaffected by this
correction: `T_omega = (2 r cot theta)^2 * CRB_theta` shows CRB_theta is
an input to the correction, not an output of it.

The correction has structure (a deterministic angle-variance contribution
decaying roughly as 1/r^2, material below about r = 3 m) but its sign
varies with the receive combiner realisation across an ensemble; no signed
or single-magnitude claim about the correction should be inferred beyond
what panel (b) plots for the paper's specific combiner draw.

### Contents

```
csv/stageD/stageD_D1_ctg.csv - full-Jacobian range-bound decomposition,
                                config x range grid (3 configs x 11 ranges),
                                columns include T_omega, T_kappa, T_cross,
                                V_fullJac, V_published, sqrtV_fullJac_m
```

`stageD_D1_ctg.csv` is a P-RUN output of `stageD_ctg_o2_o3_s0c.m`, sprint
support code held outside this repository. `wb_crb_globecom2026.m` reads
it directly (via a relative path from `matlab/`) to draw Fig. 3 panel (b)
and to populate `fig3_crb_vs_range.csv`'s range-bound columns; it is
required to reproduce Fig. 3 as published. Fig. 3 panel (a) and Figs.
1, 2, 4 are unaffected and reproduce exactly as before.

## Revision Artefacts (Post-Submission K_s-Cap Sensitivity Check)

Following reviewer comments requesting a sensitivity check on the K_s = 512
subcarrier cap used throughout the manuscript, the geometric-diversity
residual `Delta_GD` (the combiner-dependent term discussed in the
Interpretation paragraph of Section IV) was recomputed at fixed
B = 400 MHz over K_s in {64, 128, 256, 512, 1024, 3333}, where 3333 is the
full subcarrier count at this bandwidth (K = round(B / Delta_f)). The
K_s = 1 reference point used to form `Total_dB` is a dedicated
single-subcarrier evaluation at B = 400 MHz (centre frequency), distinct
from the B = 0.12 MHz point used as the first bandwidth-sweep entry
elsewhere in `wb_crb_globecom2026.m`.

`Delta_GD` varies by only 0.006 dB across the full K_s range tested, and
the operating value at K_s = 512 sits within 0.0006 dB of the full-band
(K_s = 3333) limit, confirming the residual reported in the manuscript is
not an artefact of the subcarrier cap.

### Contents

```
matlab/wb_crb_ks_sweep.m       - K_s sweep script (fixed B = 400 MHz)
csv/ks_sweep/
  wb_crb_ks_sweep_20260812_203138.csv
                                - sweep output: K_s, sqrt(CRB_r) [m],
                                  Total_dB, Delta_DD_dB, Delta_GD_dB
```

`wb_crb_ks_sweep.m` reuses the FIM and pseudoinverse routines from
`wb_crb_globecom2026.m` unmodified and the same fixed seed
(`rng(42, 'twister')`), so the K_s = 512 row reproduces the manuscript's
worked-example value (sqrt(CRB_r) = 487.12 um) as an internal sanity
check before the sweep is reported. This script and its CSV output
produced the K_s-sweep numbers quoted in the manuscript's Interpretation
paragraph (Section IV).

## Revision Artefacts (Post-Submission Fig. 3 Legend/Label Correction)

> **SUPERSEDED 2026-08-21 (R-07).** This section's characterisation of
> `D_ap^2/(4*lambda_c)` as "the classical radiating near-field (Fresnel)
> distance" is incorrect. That value equals `r_RD/8` and is neither
> boundary of the radiating near-field region: Balanis gives
> `0.62*sqrt(D_ap^3/lambda_c) = 9.56` m for the reactive/radiating
> boundary and `r_RD = 348.35` m for the radiating/far-field boundary.
> The T-12b/CT-L change recorded below replaced one wrong label with
> another. See "Post-Submission EBRD Relocation (R-07)" below for the
> correction, which changes the plotted quantity rather than its label.

The vertical reference line in Fig. 3 (`fig3_crb_vs_range.pdf`, both
panels) was previously labelled "EBRD" and attributed to the effective
beamfocused Rayleigh distance metric of Hussain et al. This was a
mislabel: the quantity actually plotted,
`r_fresnel = D_ap^2 / (4 * lambda_c)` (equivalently `r_RD / 8`), is the
classical radiating near-field (Fresnel) distance, a standard
antenna-theory quantity unrelated to Hussain et al.'s polar-domain
metric. The value itself (~43.5 m) was not wrong, only mislabelled; the
in-plot legend now reads "NF (Fresnel) dist." and cites Balanis,
*Antenna Theory: Analysis and Design*, 4th ed., Wiley, 2016, in the
manuscript text. No CRB computation changed: the corrected
`fig3_crb_vs_range.csv` is numerically identical (relative error 0,
verified against the pre-correction committed version) to the prior
release across all six `sqrt_CRB_*` columns.

### Contents

```
matlab/wb_crb_globecom2026.m - variable renamed r_EBRD -> r_fresnel
                                (definition, console output, both xline
                                calls, legend string); formula unchanged
figures/fig3_crb_vs_range.pdf - regenerated with corrected legend text
csv/simulation_parameters.csv - row label r_EBRD_m -> r_fresnel_m,
                                 value unchanged (43.5435267857143 m)
```

This is a label/citation correction only; no numerical or CRB-methodology
change accompanies this revision. The corresponding manuscript-side
relabeling (prose, caption, bibliography) is tracked in the paper's
Dropbox/KB working copy, not in this repository.

## Revision Artefacts (Post-Submission Fixed-Total-Energy Check)

Reviewer items R3-4 and R4-2 asked for the paper's data-diversity gain to
also be reported under an alternative fixed-total-pilot-energy convention,
where a fixed energy budget is spread over `K_s` subcarriers rather than
each subcarrier transmitting at the same fixed power. The manuscript's
Remark~1 (Energy-Normalization Convention) had predicted, based on a
linear-FIM extrapolation of the same `beta_k` machinery underlying
Proposition~1, that this renormalization would make the data-diversity
gain collapse toward approximately 0 dB, leaving only the small
geometric-diversity residual (~+0.70 dB). The Remark explicitly deferred
a verified numerical value to a dedicated check.

That check (`wb_crb_fixed_energy_sweep.m`) rescales per-subcarrier path
power as `p_scaled = p_true / K_s` (noise variance held fixed) and
recomputes the wideband FIM directly via the full nonlinear per-subcarrier
Slepian-Bangs FIM at each `K_s` -- no `beta_k` shortcut, since those
values were characterized only at the paper's higher-SNR default
operating point. **The predicted collapse does not occur.** The measured
wideband-to-narrowband CRB change ranges from -0.57 dB (`K_s = 64`) to
-12.01 dB (`K_s = 3333`), with -5.01 dB at the paper's default operating
point (`K_s = 512`). This is reported in the manuscript as a new quantity,
`Delta_FE`, rather than relabeled as the geometric-diversity residual
`Delta_GD`: calling it `Delta_GD` would presuppose the very
linear-in-power cancellation the check disproves. Proposition~1 itself is
unaffected; its fixed per-subcarrier-power convention remains the
physically natural model for OFDM pilot-based estimation.

As a validation gate, the identical FIM-summing code, run with unscaled
`p` (the standard convention) across the same six `K_s` values, reproduced
the already-committed T-11 sweep CSV to a maximum relative error of
2.2e-15 (machine precision) before the fixed-energy numbers were trusted.

### Contents

```
matlab/wb_crb_fixed_energy_sweep.m - fixed-total-energy K_s sweep script
                                      (fixed B = 400 MHz); includes an
                                      internal Gate 0 regression check
                                      against the T-11 CSV
csv/fixed_energy_sweep/
  wb_crb_fixed_energy_sweep_20260814_175135.csv
                                    - sweep output: K_s, SNR_eff_dB,
                                      sqrtCRBr_fixedEnergy_m, Total_dB,
                                      Delta_DD_dB (identically 0, by the
                                      rescaling construction), Delta_GD_dB
                                      (equal to Total_dB in this script's
                                      internal convention; reported in the
                                      manuscript as Delta_FE, see above),
                                      cond_J, n_singular
```

`wb_crb_fixed_energy_sweep.m` reuses the FIM and pseudoinverse routines
from `wb_crb_globecom2026.m` unmodified (same pattern as
`wb_crb_ks_sweep.m`), and the same fixed seed (`rng(42, 'twister')`) and
single combiner draw used throughout this repository -- not a
combiner-ensemble study. This script and its CSV output produced the
fixed-total-energy numbers quoted in the manuscript's Remark~1 and in
Section V-F (Synthesis and Discussion). The underlying mechanism
(compressed-domain Slepian-Bangs FIM information content is not linear in
per-subcarrier path power at low effective SNR) was independently
cross-checked via second-opinion consultation; only the P-RUN numbers
above were promoted to the manuscript text.

## Revision Artefacts (Post-Submission Figure Regeneration, T-13b)

Following the page-count convergence in T-13, effective figure font
sizes were measured directly from the source PDFs (`Tf` operator
extraction, scaled by each figure's `\includegraphics` width fraction)
and found well below IEEE's ~8 pt guidance across all five figures,
ranging from 3.6 pt to 6.6 pt effective. Two additional cosmetic
defects were identified: legend text overflowing its drawn box on
Figs. 2 and 3, and a missing legend border on Fig. 5 (the CT-A
estimator-validation figure).

All five figures were regenerated with larger native fonts at fixed
canvas dimensions. No plotted data changed: CSV outputs were verified
byte-identical (or within floating-point reproducibility tolerance for
the SVD-pseudoinverse-based CRB figures) against the pre-regeneration
committed versions before any figure was accepted. Legend overflow was
resolved on Figs. 2, 4 (renders as Fig. 3) and the shared legend of
Fig. 3 (renders as Fig. 4); Fig. 5's missing border was fixed by
replacing an explicit `legend(...,'boxoff')` call with `'Box','on'`.
One legend label (`ctA2_ctA_figure.m`) was shortened from "MUSIC,
narrowband model" to "MUSIC, mismatched" to resolve a persistent
overflow that font-size reduction alone could not fix without dropping
below the readability floor; this also better matches the
matched/mismatched terminology already used throughout that script's
own console output and comments.

Three of five figures (Fig. 1, and the two multi-panel/multi-legend
figures in `wb_crb_globecom2026.m`) showed a measurable aspect-ratio
shift after regeneration -- `exportgraphics`'s tight-crop bounding box
expands to accommodate larger rendered text and is not controlled by
the source figure's declared `Position`. This was verified directly:
re-asserting the figure's `Position` immediately before export had no
effect on the exported crop box. Rather than iterate indefinitely
against this MATLAB behaviour, each affected figure was accepted on
the strength of a full local compile confirming the manuscript still
held at 7 pages with unchanged headroom (same bad-box count and
locations as T-13's baseline) -- the page-count risk the aspect-ratio
gate exists to guard against did not materialise in practice.

Two smaller layout regressions surfaced by the larger fonts were also
fixed: `wb_crb_globecom2026.m`'s log-scale axis tick auto-declutter was
silently dropping decade labels once the enlarged font widened each
label past MATLAB's overlap threshold (affecting the bandwidth axis of
Fig. 2 and both range/CRB axes of Fig. 3); explicit `XTick`/`YTick`
values were added to all three affected axes to restore them. (Fig. 2's
bandwidth axis still declutters two of five requested decade ticks even
with explicit values set; the three that do render were judged
sufficient and not pursued further.) Fig. 3's shared legend, originally
positioned close beneath the panel x-axis labels, began visually
overlapping them once font size increased; the panel axes were raised
slightly (`Position` y-floor 0.20 -> 0.28) to restore clearance.

A pre-existing "Negative limits ignored" `colorbar` warning in
`wb_mismatch_heatmap_globecom2026.m` (Fig. 1) was observed throughout
this task's reruns; it was present in the original submission's build
and is unrelated to any change made here, so it was left unresolved.

### Contents

```
matlab/wb_crb_globecom2026.m              - Figs. 2-4 font/legend/tick
                                             fixes (local per-figure font
                                             variables; shared
                                             IEEE_font_size global
                                             retired)
matlab/wb_mismatch_heatmap_globecom2026.m - Fig. 1 font fixes; fixed a
                                             pre-existing bug where an
                                             unconditional YTickLabel
                                             call was silently
                                             overriding the intended
                                             panel (a)-only range-axis
                                             labels on panels (b)/(c)
matlab/ctA2/ctA2_ctA_figure.m             - Fig. 5 font fixes, legend
                                             border fix, legend label
                                             shortened (see above)
figures/ctA_fig.pdf                       - regenerated
figures/fig1_mismatch_heatmap.pdf         - regenerated
figures/fig2_crb_vs_bw.pdf                - regenerated
figures/fig3_crb_vs_range.pdf             - regenerated
figures/fig4_crb_vs_nrf.pdf               - regenerated
```

No CSV outputs changed materially; regenerated CSVs were used only to
verify numerical identity and were not re-committed.

### Reproducing the CT-A2 figure: working-directory requirement (fixed)

`matlab/ctA2/ctA2_ctA_figure.m` previously read its input with a bare
`readtable('ctA2_sweep_summary.csv')` call, which required MATLAB's
current working directory to contain that file directly. As of this
commit, the script resolves its CSV input relative to its own file
location via `mfilename('fullpath')`, so it runs correctly from
`matlab/ctA2/` (its own folder) as the "Reproducing the CT-A2 figure"
instructions above show, regardless of the caller's working directory.

## Revision Artefacts (Post-Submission EBRD Relocation, R-07)

The vertical reference line in the CRB-vs-range figure
(`fig3_crb_vs_range.pdf`, both panels) now marks the effective
beamfocused Rayleigh distance (EBRD) of A. Hussain, A. Abdallah and
A. M. Eltawil, "Redefining polar boundaries for near-field channel
estimation for ultra-massive MIMO antenna array," IEEE Trans. Wireless
Commun., vol. 24, no. 10, pp. 8193-8207, Oct. 2025. Theorem 2 there
gives `r_EBRD < (r_RD/10) cos^2(theta)`, which at this array's default
`theta = 40` deg evaluates to 20.4419 m.

The previously plotted quantity was `D_ap^2/(4*lambda_c) = r_RD/8 =
43.5435` m. That value was never the EBRD, and it is not a standard
antenna-theory boundary under any label, so both the original "EBRD"
label (pre-T-12b) and its "NF (Fresnel) dist." replacement (T-12b/CT-L)
were wrong. The section above is marked superseded accordingly.

Hussain et al. Section III-B works its example for a 256-element ULA at
28 GHz -- this repository's exact array -- reporting `r_RD = 348` m and
`r_EBRD = 34.8 cos^2(theta)` m. The EBRD bounds the region of finite
beam depth and polar-domain sparsity; it governs beamfocusing geometry
rather than the estimation bound, and is plotted for scale only.

No CRB computation changed. The regenerated `fig3_crb_vs_range.csv`,
`fig2_crb_vs_bw.csv` and `fig4_crb_vs_nrf.csv` were verified
byte-identical to their committed versions (identical MD5) and were
therefore not re-committed. The only data change is one row of
`simulation_parameters.csv`.

### Contents

```
matlab/wb_crb_globecom2026.m  - r_fresnel = D_ap^2/(4*lambda_c) replaced
                                by r_ebrd = (2*D_ap^2/lam_c)/10 *
                                cos(theta_true)^2; definition relocated
                                below theta_true, which it now requires;
                                console label and legend string updated
figures/fig3_crb_vs_range.pdf - regenerated; vertical line at 20.44 m,
                                legend entry "EBRD"
csv/simulation_parameters.csv - row r_fresnel_m,43.5435267857143
                                -> r_EBRD_m,20.4419123444979
```

This also corrects a knowledge-base defect: the derived-values ledger
row K-09 carried the label `r_EBRD` against the formula
`D_ap^2/(4 lambda_c)`. That mislabel originated in the ledger and
propagated into both this script and the manuscript.

## Revision Artefacts (Post-Submission R-07 Correction Sprint Provenance, T-12c/T-12d)

The EBRD relocation (R-07, above) and the accompanying camera-ready
defect-register corrections drew on a set of production and diagnostic
scripts developed during the correction sprint (2026-08-19 to
2026-08-21). These are committed here as the provenance record for the
corrected manuscript numbers, following this repository's existing
practice of committing sprint-support code alongside the CSVs it
produced.

`wb_crb_d2_paperconfig.m` is the source of the corrected R-02 two-path
sentence in the manuscript: the original `d = 2` configuration was
computed with machinery that did not exist in this repository at the
time, and the mismatch this produced (factors of 68x and 70x against
the paper's default configuration) is what R-02 corrects.
`wb_crb_headline_certify.m` re-certifies all five headline figures
against the corrected pipeline (maximum deviation 1.526e-04 dB against
a 1e-3 dB gate). `wb_crb_combiner_ensemble.m` provides the evidence
against a D-invariance model considered and rejected during the sprint:
across a combiner-draw ensemble, the variance ratio sd(D)/sd(Delta_GD)
exceeds 1 at all tested bandwidths, with bootstrap confidence intervals
entirely above 1 at 400 and 800 MHz.

The remaining four scripts (`wb_crb_anchor_rank_diag.m`,
`wb_crb_qc_check.m`, `wb_crb_qk_export.m`,
`wb_crb_repeated_centre_sweep.m`) are diagnostics from the same sprint.
None of their numbers enters the manuscript; they are the provenance
trail for internal lessons recorded during the sprint.

**Note on script dependencies:** unlike the Fig. 1-4 pipeline above,
where each script only produces CSV outputs, one script in this set
also consumes a CSV input. `wb_crb_combiner_ensemble.m` reads
`stageA_A2_ensemble.csv` via a `loc_find_input` subfunction that
searches `../csv/stageA/` (relative to `matlab/`) first and the
script's own directory second; the CSV is committed at `csv/stageA/`
to match the preferred path, following the same subfolder-plus-
relative-path pattern already used for `stageD_D1_ctg.csv` above.
Readers reusing any script from this set outside this repository
should check for CSV input dependencies and their expected search
paths before assuming a script is self-contained from its
`csv/t12c/` or `csv/t12d/` outputs alone.

### Contents

```
matlab/wb_crb_d2_paperconfig.m       - d=2 paper-configuration sweep
csv/t12d/wb_crb_d2_paperconfig_*.csv - CJ, ensemble, legacy, proj outputs

matlab/wb_crb_headline_certify.m     - headline figure certification
csv/t12d/wb_crb_headline_certify_*.csv
                                      - certification, cancellation,
                                        projection, rank, and singular-
                                        value outputs for the 5 headline
                                        figures

matlab/wb_crb_combiner_ensemble.m    - D-invariance refutation ensemble
csv/stageA/stageA_A2_ensemble.csv    - input dependency (Stage-A
                                        ensemble draws); read via
                                        loc_find_input, which searches
                                        ../csv/stageA/ (relative to
                                        matlab/) before falling back to
                                        the script's own directory
csv/t12d/wb_crb_combiner_ensemble_*.csv
                                      - draws, held-out, paired,
                                        regression, and W=I anchor
                                        outputs

matlab/wb_crb_anchor_rank_diag.m     - diagnostic (anchor rank)
csv/t12c/wb_crb_anchor_rank_diag_*.csv

matlab/wb_crb_qc_check.m             - diagnostic (QC check)
csv/t12c/wb_crb_qc_check_*.csv

matlab/wb_crb_qk_export.m            - diagnostic (q_k export)
csv/t12c/wb_crb_qk_export_*.csv

matlab/wb_crb_repeated_centre_sweep.m - diagnostic (repeated centre sweep)
csv/t12c/wb_crb_repeated_centre_sweep_20260819_202648.csv
```

## Simulation Parameters

| Parameter | Symbol | Value |
|-----------|--------|-------|
| Carrier frequency | f_c | 28 GHz |
| Element spacing | d | lambda_c / 2 |
| Array elements | M | 256 |
| RF chains | N_RF | 16 (default) |
| Subcarrier spacing | Delta f | 120 kHz (5G NR numerology 3) |
| Bandwidth sweep | B | 0.12-800 MHz |
| Subcarriers (CRB) | K_s | 512 |
| Paths | L | 1 |
| Default angle | theta | 40 deg |
| Default range | r | 5 m |
| SNR | -- | 10 dB |
| Snapshots | N | 64 |

## Key Results

- **Covariance mismatch:** Exceeds 5% at all tested bandwidths; reaches 64% at B = 100 MHz, 177% at B = 400 MHz, and 194% at B = 800 MHz.
- **Data diversity:** Dominant CRB gain mechanism, scaling as 10 x log10(K_s) dB (~27.1 dB at K_s = 512).
- **Residual (beam-squint/combiner):** Mean +0.157 dB, standard deviation 0.767 dB over 385 realizations at N_RF = 16, B = 400 MHz -- not a geometric-diversity effect (proven <= 3e-4 dB) but a combiner-dependent fluctuation of either sign, shrinking toward zero as N_RF grows.
- **Compression gap:** ~12.6 dB at N_RF = 16, narrowing to ~9.4 dB at N_RF = 32.

## Citation

If you use this code, please cite:

```bibtex
@inproceedings{senyuva2026wbcrb,
  author    = {\c{S}enyuva, R{\i}fat Volkan},
  title     = {Wideband Compressed-Domain {Cram\'{e}r--Rao} Bounds for
               Near-Field {XL-MIMO}: Data and Geometric Diversity Decomposition},
  booktitle = {Proc. IEEE Global Communications Conference (GLOBECOM)},
  year      = {2026},
  address   = {Macau S.A.R., China},
  note      = {Accepted for publication}
}
```

## Related Work

- **Wideband successor (companion journal paper):** R. V. Senyuva, "Wideband Near-Field Channel Estimation Under Hybrid Compression: Cross-Subcarrier KL Covariance Fitting With OFDM Fresnel Model," under review. [Online]. Available: https://arxiv.org/abs/2606.25101.

  ```bibtex
  @misc{senyuva2026wbclkl,
    author = {\c{S}enyuva, R{\i}fat Volkan},
    title  = {Wideband Near-Field Channel Estimation Under Hybrid Compression:
              Cross-Subcarrier {KL} Covariance Fitting With {OFDM} Fresnel Model},
    year   = {2026},
    eprint = {2606.25101},
    archivePrefix = {arXiv},
    primaryClass  = {cs.IT},
    note   = {Under review}
  }
  ```

- **Narrowband predecessor:** R. V. Senyuva, "Covariance-Domain Near-Field Channel Estimation under Hybrid Compression: USW/Fresnel Model, Curvature Learning, and KL Covariance Fitting," under review. [Online]. Available: https://arxiv.org/abs/2603.28918.

  ```bibtex
  @misc{senyuva2026clkl,
    author = {\c{S}enyuva, R{\i}fat Volkan},
    title  = {Covariance-Domain Near-Field Channel Estimation under Hybrid
              Compression: {USW}/Fresnel Model, Curvature Learning, and {KL}
              Covariance Fitting},
    year   = {2026},
    eprint = {2603.28918},
    archivePrefix = {arXiv},
    primaryClass  = {eess.SP},
    note   = {Under review}
  }
  ```

## License

MIT License. See [LICENSE](LICENSE) for details.
