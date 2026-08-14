% =========================================================================
% wb_crb_fixed_energy_sweep.m
% =========================================================================
% GLOBECOM 2026 camera-ready sprint, follow-up task T-12b, Part 4 (CT-C).
%
% Tests the linear-FIM cancellation argument in the K_s-cap sensitivity
% Remark (T-11, R3-3): under a FIXED TOTAL pilot-energy budget, spreading
% that budget over K_s subcarriers drops per-subcarrier SNR by a factor
% 1/K_s. If the FIM were exactly linear in path power p at this operating
% point, the K_s-fold observation-count gain (Proposition 1,
% Delta_DD = 10*log10(K_s)) would be cancelled almost exactly by the
% 1/K_s SNR loss, leaving only the residual (geometric-diversity /
% combiner-dependent) term as the surviving wideband-attributable
% contribution. This script tests that claim with the FULL nonlinear
% Slepian-Bangs FIM (no beta_k shortcut, no linear approximation assumed)
% at K_s in {64,128,256,512,1024,3333}, down to an effective per-subcarrier
% SNR of about -17 dB at K_s=512.
%
% Design points confirmed with author before this script was written
% (session of 2026-08-14, T-12b Part 4 pre-code confirmation):
%
%   1. NB reference (K_s=1 anchor): NOT recomputed. Read directly from
%      the committed T-11 sweep CSV
%      (../csv/ks_sweep/wb_crb_ks_sweep_20260812_203138.csv) and
%      back-derived via CRB_r_NB = (sqrtCRBr_m)^2 * 10^(Total_dB/10),
%      cross-checked across two independent rows for consistency. This
%      keeps the task a one-script exercise rather than a two-baseline
%      exercise (author-confirmed simplification).
%
%   2. Energy rescaling: p_scaled(K_s) = p_true / K_s, N0 held FIXED at
%      the manuscript default (0.1, from SNR=10 dB). This reproduces the
%      Remark's own claimed effective SNR (~-17.09 dB at K_s=512):
%      SNR_eff_dB(K_s) = SNR_dB - 10*log10(K_s).
%
%   3. FIM assembly: reuses loc_compute_fim_single / loc_pinv_svd from
%      wb_crb_globecom2026.m verbatim (same pattern as wb_crb_ks_sweep.m),
%      NOT wb_crb_compressed.m (Paper C's function). wb_crb_compressed.m
%      defaults to a 50-draw random-combiner ensemble -- a different
%      experimental design from GLOBECOM's fixed single seed-42 combiner
%      used throughout this repository's Figs. 2-4 and the T-11 sweep.
%      Single path (L=1), single fixed W, matching the manuscript's
%      specific worked example.
%
%   4. Delta_DD / Delta_GD decomposition under fixed-total-energy:
%      Delta_DD (implied by the rescaling construction) = 0 dB EXACTLY,
%      for every K_s -- this is the theoretical claim under exact
%      linear-FIM cancellation, not a fitted or closed-form quantity.
%      Delta_GD (the remainder) = Total_dB - 0 = Total_dB itself, where
%      Total_dB is the EMPIRICALLY measured quantity from the full
%      nonlinear FIM computed here. The test is whether Total_dB stays
%      close to the ~0.70 dB geometric-diversity range already found
%      under the standard (unscaled) convention, or departs from it.
%      Both columns are exported explicitly (Delta_DD_dB will read 0 at
%      every row) so the logic is self-documenting in the CSV itself.
%
%   5. SVD diagnostics: cond_J = cond(J_total) (standard 2-norm
%      condition number); n_singular = count of singular values
%      exceeding 1e-6*max(s), the SAME tolerance loc_pinv_svd uses
%      internally. Computed via a LOCAL extended copy of loc_pinv_svd
%      (loc_pinv_svd_diag) that also returns these; the original
%      function in wb_crb_globecom2026.m / wb_crb_ks_sweep.m is not
%      modified.
%
%   6. N_MC: this is a DETERMINISTIC single-combiner-draw computation
%      (seed 42, same W as every other GLOBECOM script in this
%      repository), NOT a Monte Carlo / combiner-ensemble study.
%      N_MC = 1, stated explicitly rather than assumed silently.
%
%   7. Sanity gate ("Gate 0"): before trusting the fixed-energy numbers,
%      this script FIRST runs its own FIM-summing machinery with
%      UNSCALED p (standard convention) across the same six K_s values
%      and verifies it reproduces the committed T-11 CSV's sqrtCRBr_m
%      column to near machine precision. Hard-error gate; the fixed-
%      energy sweep does not run if this fails.
%
%   8. Output: new file (this one), does not modify
%      wb_crb_globecom2026.m or wb_crb_ks_sweep.m. CSV columns: K_s,
%      SNR_eff_dB, sqrtCRBr_fixedEnergy_m, Total_dB, Delta_DD_dB,
%      Delta_GD_dB, cond_J, n_singular.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12b (follow-up, no Sprint_Task_Register.md row until session
%          closure), Part 4 / CT-C, follow-up to T-11 (R3-3).
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (matches manuscript worked example, and
%  matches wb_crb_ks_sweep.m / wb_crb_globecom2026.m exactly so that W is
%  bit-identical across all three scripts)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  T-12b -- CT-C FIXED-TOTAL-ENERGY K_s SWEEP\n');
fprintf('=============================================================\n\n');

fc      = 28e9;                          % carrier frequency [Hz]
c0      = 3e8;                           % speed of light [m/s]
lam_c   = c0 / fc;                       % carrier wavelength [m]
d_ant   = lam_c / 2;                     % element spacing [m]
M       = 256;                           % number of antennas
N_RF    = 16;                            % number of RF chains
Delta_f = 120e3;                         % subcarrier spacing [Hz]
B_val   = 400e6;                         % operating bandwidth, FIXED [Hz]

L       = 1;                             % single path
theta_true_deg = 40;                     % operating-point angle [deg]
theta_true = theta_true_deg * pi / 180;
r_true     = 5;                          % operating-point range [m]
omega_true = (2*pi*d_ant / lam_c) * cos(theta_true);
c_chirp    = (pi * d_ant^2 / lam_c) * sin(theta_true)^2;
kappa_true = c_chirp / r_true;
p_true     = 1;                          % path power, DEFAULT (unscaled)
SNR_dB     = 10;                         % operating-point SNR [dB], DEFAULT
N0_true    = sum(p_true) / (10^(SNR_dB/10));   % HELD FIXED throughout
N_snap     = 64;
N_MC       = 1;                          % deterministic, single combiner draw

m_bar = ((0:M-1) - (M-1)/2).';          % centred element indices
W     = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));  % seed-42 combiner

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m\n', theta_true_deg, r_true);
fprintf('  Default SNR=%d dB, N0=%.4f (fixed throughout), N=%d snapshots\n', ...
        SNR_dB, N0_true, N_snap);
fprintf('  B (fixed) = %.0f MHz, Delta_f = %.0f kHz, N_MC = %d (deterministic)\n', ...
        B_val/1e6, Delta_f/1e3, N_MC);

K_val_full = round(B_val / Delta_f);
fprintf('  K = round(B/Delta_f) = %d  (expected 3333)\n', K_val_full);
if K_val_full ~= 3333
    error('wb_crb_fixed_energy_sweep:K_mismatch', ...
        'K_val_full = %d, expected 3333. STOP and flag before proceeding.', ...
        K_val_full);
end

K_s_sweep = [64, 128, 256, 512, 1024, K_val_full];
n_Ks = length(K_s_sweep);

k_v_full = (0:K_val_full-1).';
f_v_full = fc + (k_v_full - (K_val_full-1)/2) * Delta_f;
al_v_full = f_v_full / fc;
fprintf('-------------------------------------------------------------\n\n');

%% ========================================================================
%  SECTION 2: NB REFERENCE -- read from the committed T-11 CSV, do NOT
%  recompute (design point 1)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  NB REFERENCE (pulled from T-11 CSV, not recomputed)\n');
fprintf('=============================================================\n\n');

t11_csv_path = '../csv/ks_sweep/wb_crb_ks_sweep_20260812_203138.csv';
if ~isfile(t11_csv_path)
    error('wb_crb_fixed_energy_sweep:t11_csv_missing', ...
        ['Cannot find %s. This script must be run from the matlab/ ' ...
         'folder of the repo clone, with the T-11 CSV already committed ' ...
         'at csv/ks_sweep/. STOP.'], t11_csv_path);
end
T11 = readtable(t11_csv_path);

% Primary row: K_s = 512 (manuscript's default operating point)
row_512 = T11(T11.K_s == 512, :);
if height(row_512) ~= 1
    error('wb_crb_fixed_energy_sweep:t11_row_missing', ...
        'Expected exactly one K_s=512 row in the T-11 CSV, found %d.', ...
        height(row_512));
end
CRB_r_NB_reference = (row_512.sqrtCRBr_m)^2 * 10^(row_512.Total_dB / 10);

% Cross-check row: K_s = 64, independent back-derivation must agree
row_64 = T11(T11.K_s == 64, :);
CRB_r_NB_crosscheck = (row_64.sqrtCRBr_m)^2 * 10^(row_64.Total_dB / 10);
rel_err_nb = abs(CRB_r_NB_reference - CRB_r_NB_crosscheck) / CRB_r_NB_reference;

fprintf('  Back-derived from K_s=512 row: sqrt(CRB_r_NB) = %.9f mm\n', ...
        sqrt(CRB_r_NB_reference) * 1000);
fprintf('  Cross-check from K_s=64 row:   sqrt(CRB_r_NB) = %.9f mm\n', ...
        sqrt(CRB_r_NB_crosscheck) * 1000);
fprintf('  Relative error between the two back-derivations: %.6e\n\n', ...
        rel_err_nb);

if rel_err_nb > 1e-9
    error('wb_crb_fixed_energy_sweep:nb_crosscheck_fail', ...
        ['NB reference back-derivation is inconsistent across T-11 CSV ' ...
         'rows (rel_err=%.4e). Do not trust this reference. STOP and ' ...
         'check the T-11 CSV for corruption or a formula error.'], ...
        rel_err_nb);
else
    fprintf('  NB reference cross-check PASSED (tolerance 1e-9 relative).\n\n');
end

%% ========================================================================
%  SECTION 3: GATE 0 -- REGRESSION CHECK AGAINST T-11 (unscaled control),
%  design point 7. Hard-error gate; the fixed-energy sweep does not run
%  if this fails.
% =========================================================================
fprintf('=============================================================\n');
fprintf('  GATE 0: regression check vs. T-11 CSV (unscaled p control)\n');
fprintf('=============================================================\n\n');

CRB_r_gate0 = zeros(n_Ks, 1);
for ik = 1:n_Ks
    K_s_here = K_s_sweep(ik);
    if K_s_here == K_val_full
        idx_s = (1:K_val_full).';
    else
        idx_s = round(linspace(1, K_val_full, K_s_here));
    end
    al_sub = al_v_full(idx_s);

    J_total = zeros(3*L+1);
    for ks = 1:K_s_here
        J_k = loc_compute_fim_single(omega_true, kappa_true, ...
                                      p_true, N0_true, al_sub(ks), ...
                                      m_bar, W, N_snap);
        J_total = J_total + J_k;
    end
    [J_inv, ~, ~] = loc_pinv_svd_diag(J_total);
    CRB_r_gate0(ik) = J_inv(2,2) * (r_true^2 / c_chirp)^2;
end

fprintf('  K_s   | This script (unscaled) | T-11 CSV       | rel. error\n');
fprintf('  ------+-------------------------+----------------+------------\n');
max_gate0_relerr = 0;
for ik = 1:n_Ks
    K_s_here = K_s_sweep(ik);
    row_t11 = T11(T11.K_s == K_s_here, :);
    sqrtCRB_here = sqrt(CRB_r_gate0(ik));
    sqrtCRB_t11  = row_t11.sqrtCRBr_m;
    relerr = abs(sqrtCRB_here - sqrtCRB_t11) / sqrtCRB_t11;
    max_gate0_relerr = max(max_gate0_relerr, relerr);
    fprintf('  %5d | %.9e     | %.9e   | %.4e\n', ...
            K_s_here, sqrtCRB_here, sqrtCRB_t11, relerr);
end
fprintf('\n  Max relative error across all six K_s: %.6e\n\n', max_gate0_relerr);

if max_gate0_relerr > 1e-9
    error('wb_crb_fixed_energy_sweep:gate0_fail', ...
        ['GATE 0 FAILED: this script''s unscaled-p FIM-summing machinery ' ...
         'does not reproduce the committed T-11 CSV to near machine ' ...
         'precision (max rel_err=%.4e). STOP. Do not trust the fixed-' ...
         'energy sweep below until this is resolved.'], max_gate0_relerr);
else
    fprintf('  GATE 0 PASSED (tolerance 1e-9 relative). Proceeding to the ');
    fprintf('fixed-energy sweep.\n\n');
end

%% ========================================================================
%  SECTION 4: FIXED-TOTAL-ENERGY SWEEP (T-12b / CT-C main result)
%  p_scaled(K_s) = p_true / K_s, N0 held fixed. Full nonlinear FIM, no
%  beta_k shortcut (design points 2-3).
% =========================================================================
fprintf('=============================================================\n');
fprintf('  FIXED-TOTAL-ENERGY SWEEP AT B = 400 MHz (T-12b, CT-C)\n');
fprintf('=============================================================\n\n');

CRB_r_fixedE = zeros(n_Ks, 1);
cond_J_vec   = zeros(n_Ks, 1);
n_singular_vec = zeros(n_Ks, 1);
SNR_eff_dB   = zeros(n_Ks, 1);

for ik = 1:n_Ks
    K_s_here = K_s_sweep(ik);
    p_scaled = p_true / K_s_here;
    SNR_eff_dB(ik) = SNR_dB - 10*log10(K_s_here);

    if K_s_here == K_val_full
        idx_s = (1:K_val_full).';
    else
        idx_s = round(linspace(1, K_val_full, K_s_here));
    end
    al_sub = al_v_full(idx_s);

    J_total = zeros(3*L+1);
    for ks = 1:K_s_here
        J_k = loc_compute_fim_single(omega_true, kappa_true, ...
                                      p_scaled, N0_true, al_sub(ks), ...
                                      m_bar, W, N_snap);
        J_total = J_total + J_k;
    end

    [J_inv, cond_J_vec(ik), n_singular_vec(ik)] = loc_pinv_svd_diag(J_total);
    CRB_r_fixedE(ik) = J_inv(2,2) * (r_true^2 / c_chirp)^2;

    fprintf('  K_s=%5d | SNR_eff=%+8.4f dB | sqrt(CRB_r)=%10.6e m | cond_J=%10.4e | n_sing=%d\n', ...
            K_s_here, SNR_eff_dB(ik), sqrt(CRB_r_fixedE(ik)), ...
            cond_J_vec(ik), n_singular_vec(ik));
end
fprintf('\n');

%% ========================================================================
%  SECTION 5: Total_dB / Delta_DD / Delta_GD DECOMPOSITION
%  (design point 4: Delta_DD == 0 by construction; Delta_GD == Total_dB)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  DECOMPOSITION: Total_dB = Delta_DD(=0, by construction) + Delta_GD\n');
fprintf('=============================================================\n\n');

Total_dB = zeros(n_Ks, 1);
Delta_DD_dB = zeros(n_Ks, 1);   % identically 0, see design point 4
Delta_GD_dB = zeros(n_Ks, 1);   % == Total_dB, see design point 4

fprintf('  K_s   | SNR_eff [dB] | Total [dB] | Delta_DD [dB] | Delta_GD [dB]\n');
fprintf('  ------+--------------+------------+---------------+---------------\n');
for ik = 1:n_Ks
    Total_dB(ik) = 10*log10(CRB_r_NB_reference / CRB_r_fixedE(ik));
    Delta_DD_dB(ik) = 0;                    % by construction (design point 4)
    Delta_GD_dB(ik) = Total_dB(ik) - Delta_DD_dB(ik);
    fprintf('  %5d | %+10.4f   | %+9.4f  | %+12.4f  | %+12.4f\n', ...
            K_s_sweep(ik), SNR_eff_dB(ik), Total_dB(ik), ...
            Delta_DD_dB(ik), Delta_GD_dB(ik));
end
fprintf('\n');

Delta_GD_range = max(Delta_GD_dB) - min(Delta_GD_dB);
fprintf('  Delta_GD range across sweep: %.4f dB (max %.4f, min %.4f)\n', ...
        Delta_GD_range, max(Delta_GD_dB), min(Delta_GD_dB));
fprintf('  For comparison, the standard-convention (fixed-per-subcarrier-\n');
fprintf('  energy) Delta_GD range from T-11 was 0.0057 dB (0.6996 to 0.7057).\n\n');

cond_J_range = max(cond_J_vec) / min(cond_J_vec);
fprintf('  cond_J range across sweep: min=%.4e, max=%.4e (ratio %.4e)\n', ...
        min(cond_J_vec), max(cond_J_vec), cond_J_range);
fprintf('  n_singular across sweep: min=%d, max=%d\n\n', ...
        min(n_singular_vec), max(n_singular_vec));

%% ========================================================================
%  SECTION 6: CSV EXPORT
% =========================================================================
ts = datestr(now, 'yyyymmdd_HHMMSS');
csv_name = sprintf('wb_crb_fixed_energy_sweep_%s.csv', ts);

T_out = table(K_s_sweep(:), SNR_eff_dB(:), sqrt(CRB_r_fixedE(:)), ...
              Total_dB(:), Delta_DD_dB(:), Delta_GD_dB(:), ...
              cond_J_vec(:), n_singular_vec(:), ...
    'VariableNames', {'K_s', 'SNR_eff_dB', 'sqrtCRBr_fixedEnergy_m', ...
                       'Total_dB', 'Delta_DD_dB', 'Delta_GD_dB', ...
                       'cond_J', 'n_singular'});
writetable(T_out, csv_name);
fprintf('  Exported: %s\n\n', csv_name);

fprintf('=============================================================\n');
fprintf('  T-12b / CT-C FIXED-TOTAL-ENERGY SWEEP COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================
function J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_COMPUTE_FIM_SINGLE  Reused verbatim from wb_crb_globecom2026.m /
% wb_crb_ks_sweep.m (design point 3). See those files for the full
% docstring; unchanged here.

    L_loc = length(omega);
    N_RF_loc = size(W, 2);
    n_params = 3*L_loc + 1;

    WtW = W' * W;
    Ry = N0 * WtW;
    d_all = zeros(N_RF_loc, L_loc);
    a_all = zeros(length(m_bar), L_loc);

    for ell = 1:L_loc
        a_nf = exp(1j*alpha_k*omega(ell)*m_bar ...
                 - 1j*alpha_k*kappa(ell)*m_bar.^2);
        a_all(:, ell) = a_nf;
        d_all(:, ell) = W' * a_nf;
        Ry = Ry + p(ell) * (d_all(:,ell) * d_all(:,ell)');
    end

    Ry_inv = inv(Ry); %#ok<MINV>

    dR = cell(n_params, 1);
    for ell = 1:L_loc
        da_domega = 1j * alpha_k * (m_bar .* a_all(:, ell));
        dot_d_omega = W' * da_domega;
        dR{ell} = p(ell) * (dot_d_omega * d_all(:,ell)' ...
                           + d_all(:,ell) * dot_d_omega');
        da_dkappa = -1j * alpha_k * (m_bar.^2 .* a_all(:, ell));
        dot_d_kappa = W' * da_dkappa;
        dR{L_loc + ell} = p(ell) * (dot_d_kappa * d_all(:,ell)' ...
                                   + d_all(:,ell) * dot_d_kappa');
        dR{2*L_loc + ell} = d_all(:,ell) * d_all(:,ell)';
    end
    dR{n_params} = WtW;

    J = zeros(n_params);
    for ii = 1:n_params
        Ry_inv_dRi = Ry_inv * dR{ii};
        for jj = ii:n_params
            val = N_snap * real(trace(Ry_inv_dRi * Ry_inv * dR{jj}));
            J(ii, jj) = val;
            J(jj, ii) = val;
        end
    end
end

function [J_inv, cond_J, n_singular] = loc_pinv_svd_diag(J)
% LOC_PINV_SVD_DIAG  Extends loc_pinv_svd (wb_crb_globecom2026.m /
% wb_crb_ks_sweep.m) with SVD diagnostics (design point 5). The
% pseudoinverse computation itself (relative tolerance 1e-6) is
% unchanged; only the two extra return values are new.
%
%   J_inv      - SVD pseudoinverse of J, relative tolerance 1e-6
%   cond_J     - standard 2-norm condition number, cond(J) = max(s)/min(s)
%                 over ALL singular values of J (not just retained ones)
%   n_singular - count of singular values exceeding 1e-6*max(s), i.e.
%                the effective rank under the same tolerance used above

    [U, S, V] = svd(J);
    s = diag(S);
    tol = 1e-6 * max(s);
    s_inv = zeros(size(s));
    s_inv(s > tol) = 1 ./ s(s > tol);
    J_inv = V * diag(s_inv) * U';

    cond_J = max(s) / min(s);
    n_singular = sum(s > tol);
end
