% =========================================================================
% wb_crb_repeated_centre_sweep.m
% =========================================================================
% GLOBECOM 2026 camera-ready sprint, follow-up task T-12c.
%
% Isolates the POWER/COUNT component (Delta_PC) from the GEOMETRIC
% component (Delta_GD_isolated) inside the already-measured total
% fixed-total-energy residual Delta_FE (T-12b/CT-C, closed 2026-08-14).
% Delta_FE is currently reported only as an undecomposed total in
% wb_crb_fixed_energy_sweep_20260814_175135.csv; this script splits it.
%
% Promoted from optional GLOBECOM closure/curiosity to REQUIRED
% 2026-08-19: Paper C's TWC rejection included Reviewer 1's objection
% that "the CRB analysis rests on simulation rather than derivation,"
% naming Proposition 1 specifically. This script produces the missing
% analytical separation the revision needs. Full rationale:
% PaperC_Revision_Foundation.md Section 2.4.
%
% CONSTRUCTION (fully specified, not redesigned here):
%
%   J_rep^FE(K_s) = K_s * J_c(p/K_s, alpha=1)
%
%   i.e. a SINGLE Slepian-Bangs FIM evaluation at the centre-frequency
%   manifold (alpha_k = 1, one physical evaluation point, not a sweep
%   over the real subcarrier grid), with power scaled to p/K_s to match
%   T-12b's fixed-total-energy convention, then the whole FIM scaled by
%   the scalar K_s. This is NOT a sum over K_s distinct subcarrier FIMs
%   the way the true wideband FIM is assembled (contrast with T-12b's
%   Section 4 loop, which sums loc_compute_fim_single over K_s distinct
%   alpha_k values). J_rep isolates the power/count effect on a
%   FREQUENCY-FLAT (repeated centre-frequency) manifold: it removes
%   cross-subcarrier geometric information while retaining the model's
%   true, NONLINEAR dependence on per-subcarrier power. It is NOT a
%   linear-in-power reference -- such a reference would give
%   Delta_PC = 0 dB identically. Verified 2026-08-20 (T-12c P-RUN A/C):
%   Delta_PC(K_s) = 10*log10[(1+rho_0)/(K_s+rho_0)] exactly, with
%   rho_0 = p*b_c^H*Q^-1*b_c/N0 = 213.6206 measured, residual 4.2e-15 dB.
%
%   Decomposition:
%     CRB_rep^FE(K_s) = [pinv_svd(J_rep^FE(K_s))]_{r,r}
%     Delta_PC(K_s)   = 10*log10( CRB_NB / CRB_rep^FE(K_s) )
%     Delta_GD_isolated(K_s) = Delta_FE(K_s) - Delta_PC(K_s)
%
%   where CRB_NB is the SAME narrowband reference already used by
%   wb_crb_fixed_energy_sweep.m (back-derived from the T-11 CSV,
%   CRB_r_NB = (sqrtCRBr_m)^2 * 10^(Total_dB/10), reused verbatim, not
%   recomputed independently), and Delta_FE(K_s) is read directly from
%   the existing, already-P-RUN
%   wb_crb_fixed_energy_sweep_20260814_175135.csv (its Total_dB column
%   -- NOT its Delta_GD_dB column, which under that file's own
%   undecomposed framing is identically equal to Total_dB; T-12c's
%   output uses distinct column names throughout so the two files can
%   never be confused under an identical header).
%
% Design points confirmed with author before this script was written
% (session of 2026-08-19, T-12c pre-code confirmation):
%
%   1. Six K_s values: [64, 128, 256, 512, 1024, 3333], identical to
%      wb_crb_fixed_energy_sweep.m's K_s_sweep, so every T-12b row gets
%      a matching T-12c row. No different grid run.
%
%   2. NB reference: NOT recomputed independently. Read from the same
%      T-11 CSV (../csv/ks_sweep/wb_crb_ks_sweep_20260812_203138.csv)
%      via the identical back-derivation formula and cross-check used
%      in wb_crb_fixed_energy_sweep.m Section 2, reproduced verbatim
%      here for this script's self-containedness.
%
%   3. Delta_FE(K_s) source: read directly from
%      wb_crb_fixed_energy_sweep_20260814_175135.csv's Total_dB column
%      (the undecomposed total under the fixed-energy convention), NOT
%      recomputed. Path resolved as
%      ../csv/fixed_energy_sweep/wb_crb_fixed_energy_sweep_20260814_175135.csv,
%      relative to the matlab/ folder (author-confirmed location,
%      2026-08-19, matching the T-11 CSV's csv/ks_sweep/ pattern),
%      matching this repo's established run-from-matlab/ convention
%      (see T-13c closure note on why this differs from a
%      mfilename('fullpath')-relative resolution).
%
%   4. FIM assembly: reuses loc_compute_fim_single / loc_pinv_svd_diag,
%      copied verbatim from wb_crb_fixed_energy_sweep.m (itself reused
%      from wb_crb_globecom2026.m). Same array/source parameters
%      (M=256, N_RF=16, theta=40 deg, r=5 m, B=400 MHz), same seed-42
%      combiner W, so J_rep is evaluated on the bit-identical geometry
%      and hardware as every other GLOBECOM script in this repository.
%
%   5. Repeated-centre FIM evaluation: ONE call to
%      loc_compute_fim_single at alpha_k = 1 with p_scaled = p_true/K_s,
%      N0 held fixed at the manuscript default -- identical rescaling
%      convention to T-12b. The returned single-evaluation FIM is then
%      scaled by the scalar K_s (J_rep = K_s * J_single), NOT summed
%      K_s times in a loop (mathematically equivalent since every term
%      in such a sum would be numerically identical at alpha=1, but
%      implemented as a scalar multiply per the construction's own
%      "no loop over varying alpha_k" statement, and to keep the
%      distinction from the true wideband sum visually explicit in
%      the code).
%
%   6. SVD diagnostics: cond_J_rep, n_singular_rep, via the same
%      loc_pinv_svd_diag routine and 1e-6*max(s) tolerance used
%      throughout this repository. Checked for full rank at every
%      K_s point (same numerical-artifact-ruling-out discipline
%      T-12b applied).
%
%   7. Gate 0 (repeated-centre regression / sanity check): before
%      trusting the six-point sweep, this script checks the
%      repeated-centre construction against a hand-computable
%      expectation at K_s=1: at K_s=1, J_rep^FE(1) = 1 * J_c(p_true, 1)
%      is IDENTICAL (not just close) to a single-subcarrier,
%      unscaled-power FIM evaluation at the centre frequency -- i.e.
%      the repeated-centre construction, the fixed-energy rescaling,
%      and the true wideband sum all collapse to the same single FIM
%      call when K_s=1 (p_scaled = p_true/1 = p_true, and summing one
%      term at alpha=1 is the same as "repeating" it once). This is a
%      structural identity of the construction itself, checked here to
%      near machine precision as an internal consistency gate, NOT a
%      comparison against any external CSV (K_s=1 is not itself one of
%      the six sweep points, so this is a pure self-consistency check
%      run once, separately, before the main sweep). Hard-error gate.
%
%   8. Primary correctness gate for the six-point sweep itself:
%      sum_check_dB = Delta_PC_dB + Delta_GD_isolated_dB -
%      Delta_FE_total_dB, which is ~0 by algebraic construction
%      (Delta_GD_isolated is DEFINED as Delta_FE - Delta_PC, so this
%      checks internal arithmetic consistency and CSV-column-copy
%      correctness, not an independent physical prediction). Reported
%      explicitly at every row; not a hard-error gate (should be ~0 to
%      floating-point precision by construction, so any nonzero value
%      signals a bug, not a physical surprise) -- flagged loudly if it
%      is not effectively zero, but does not halt the script, since a
%      halt would only be diagnostic on the same run that already
%      revealed the bug.
%
%   9. Optional q_c = b_c^H * Q^-1 * b_c companion check: DEFERRED,
%      author-confirmed, not included in this script. May be added as
%      a follow-up if time permits after this decomposition is
%      verified.
%
%  10. Output: new file (this one), does not modify
%      wb_crb_globecom2026.m, wb_crb_ks_sweep.m, or
%      wb_crb_fixed_energy_sweep.m. CSV columns: K_s, SNR_eff_dB,
%      sqrtCRBr_repCentre_m, Delta_PC_dB, Delta_GD_isolated_dB,
%      Delta_FE_total_dB, sum_check_dB, cond_J_rep, n_singular_rep.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12c (REQUIRED, promoted 2026-08-19), follow-up to
%          T-12b/CT-C (Delta_FE, closed 2026-08-14).
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (matches wb_crb_fixed_energy_sweep.m /
%  wb_crb_ks_sweep.m / wb_crb_globecom2026.m exactly so that W is
%  bit-identical across all four scripts)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  T-12c -- REPEATED-CENTRE-MANIFOLD DECOMPOSITION\n');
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
    error('wb_crb_repeated_centre_sweep:K_mismatch', ...
        'K_val_full = %d, expected 3333. STOP and flag before proceeding.', ...
        K_val_full);
end

K_s_sweep = [64, 128, 256, 512, 1024, K_val_full];
n_Ks = length(K_s_sweep);
fprintf('-------------------------------------------------------------\n\n');

%% ========================================================================
%  SECTION 2: NB REFERENCE -- read from the committed T-11 CSV, do NOT
%  recompute (design point 2). Verbatim reuse of
%  wb_crb_fixed_energy_sweep.m Section 2.
% =========================================================================
fprintf('=============================================================\n');
fprintf('  NB REFERENCE (pulled from T-11 CSV, not recomputed)\n');
fprintf('=============================================================\n\n');

t11_csv_path = '../csv/ks_sweep/wb_crb_ks_sweep_20260812_203138.csv';
if ~isfile(t11_csv_path)
    error('wb_crb_repeated_centre_sweep:t11_csv_missing', ...
        ['Cannot find %s. This script must be run from the matlab/ ' ...
         'folder of the repo clone, with the T-11 CSV already committed ' ...
         'at csv/ks_sweep/. STOP.'], t11_csv_path);
end
T11 = readtable(t11_csv_path);

row_512 = T11(T11.K_s == 512, :);
if height(row_512) ~= 1
    error('wb_crb_repeated_centre_sweep:t11_row_missing', ...
        'Expected exactly one K_s=512 row in the T-11 CSV, found %d.', ...
        height(row_512));
end
CRB_r_NB_reference = (row_512.sqrtCRBr_m)^2 * 10^(row_512.Total_dB / 10);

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
    error('wb_crb_repeated_centre_sweep:nb_crosscheck_fail', ...
        ['NB reference back-derivation is inconsistent across T-11 CSV ' ...
         'rows (rel_err=%.4e). Do not trust this reference. STOP and ' ...
         'check the T-11 CSV for corruption or a formula error.'], ...
        rel_err_nb);
else
    fprintf('  NB reference cross-check PASSED (tolerance 1e-9 relative).\n\n');
end

%% ========================================================================
%  SECTION 3: Delta_FE INPUT -- read directly from the committed T-12b
%  CSV, do NOT recompute (design point 3).
% =========================================================================
fprintf('=============================================================\n');
fprintf('  Delta_FE INPUT (pulled from T-12b CSV, not recomputed)\n');
fprintf('=============================================================\n\n');

t12b_csv_path = '../csv/fixed_energy_sweep/wb_crb_fixed_energy_sweep_20260814_175135.csv';
if ~isfile(t12b_csv_path)
    error('wb_crb_repeated_centre_sweep:t12b_csv_missing', ...
        ['Cannot find %s. This script must be run from the matlab/ ' ...
         'folder of the repo clone, with the T-12b CSV already ' ...
         'committed at csv/fixed_energy_sweep/. STOP.'], t12b_csv_path);
end
T12b = readtable(t12b_csv_path);

if height(T12b) ~= n_Ks || ~isequal(sort(T12b.K_s(:)), sort(K_s_sweep(:)))
    error('wb_crb_repeated_centre_sweep:t12b_grid_mismatch', ...
        ['T-12b CSV K_s grid does not match this script''s K_s_sweep. ' ...
         'STOP -- do not proceed with a mismatched grid.']);
end

Delta_FE_total_dB = zeros(n_Ks, 1);
for ik = 1:n_Ks
    row_here = T12b(T12b.K_s == K_s_sweep(ik), :);
    if height(row_here) ~= 1
        error('wb_crb_repeated_centre_sweep:t12b_row_missing', ...
            'Expected exactly one K_s=%d row in the T-12b CSV, found %d.', ...
            K_s_sweep(ik), height(row_here));
    end
    Delta_FE_total_dB(ik) = row_here.Total_dB;
    fprintf('  K_s=%5d | Delta_FE_total_dB (T-12b Total_dB) = %+9.4f\n', ...
            K_s_sweep(ik), Delta_FE_total_dB(ik));
end
fprintf('\n');

%% ========================================================================
%  SECTION 4: GATE 0 -- repeated-centre construction self-consistency
%  check at K_s=1 (design point 7). Hard-error gate; the main sweep
%  does not run if this fails.
% =========================================================================
fprintf('=============================================================\n');
fprintf('  GATE 0: repeated-centre construction self-consistency at K_s=1\n');
fprintf('=============================================================\n\n');

% At K_s=1: J_rep^FE(1) = 1 * J_c(p_true/1, alpha=1) must be IDENTICAL to
% a direct single-subcarrier, unscaled-power FIM evaluation at the centre
% frequency. This is a structural identity of the construction itself
% (not an external-CSV comparison), checked to near machine precision.
J_rep_at_1 = 1 * loc_compute_fim_single(omega_true, kappa_true, ...
                                         p_true / 1, N0_true, 1, ...
                                         m_bar, W, N_snap);
J_direct_at_1 = loc_compute_fim_single(omega_true, kappa_true, ...
                                        p_true, N0_true, 1, ...
                                        m_bar, W, N_snap);
gate0_relerr = norm(J_rep_at_1 - J_direct_at_1, 'fro') / norm(J_direct_at_1, 'fro');

fprintf('  ||J_rep(K_s=1) - J_direct|| / ||J_direct|| = %.6e\n\n', gate0_relerr);

if gate0_relerr > 1e-9
    error('wb_crb_repeated_centre_sweep:gate0_fail', ...
        ['GATE 0 FAILED: repeated-centre construction does not reduce ' ...
         'to the expected K_s=1 identity (rel_err=%.4e). STOP. Do not ' ...
         'trust the repeated-centre sweep below until this is ' ...
         'resolved.'], gate0_relerr);
else
    fprintf('  GATE 0 PASSED (tolerance 1e-9 relative). Proceeding to the ');
    fprintf('repeated-centre sweep.\n\n');
end

%% ========================================================================
%  SECTION 5: REPEATED-CENTRE-MANIFOLD SWEEP (T-12c main result)
%  J_rep^FE(K_s) = K_s * J_c(p/K_s, alpha=1). ONE FIM evaluation per
%  K_s point, scaled by K_s -- no loop over varying alpha_k (design
%  points 4-5).
% =========================================================================
fprintf('=============================================================\n');
fprintf('  REPEATED-CENTRE SWEEP AT B = 400 MHz (T-12c)\n');
fprintf('=============================================================\n\n');

CRB_r_rep      = zeros(n_Ks, 1);
cond_J_rep_vec = zeros(n_Ks, 1);
n_singular_rep_vec = zeros(n_Ks, 1);
SNR_eff_dB     = zeros(n_Ks, 1);

for ik = 1:n_Ks
    K_s_here = K_s_sweep(ik);
    p_scaled = p_true / K_s_here;
    SNR_eff_dB(ik) = SNR_dB - 10*log10(K_s_here);

    J_single = loc_compute_fim_single(omega_true, kappa_true, ...
                                       p_scaled, N0_true, 1, ...
                                       m_bar, W, N_snap);
    J_rep = K_s_here * J_single;

    [J_inv, cond_J_rep_vec(ik), n_singular_rep_vec(ik)] = loc_pinv_svd_diag(J_rep);
    CRB_r_rep(ik) = J_inv(2,2) * (r_true^2 / c_chirp)^2;

    fprintf('  K_s=%5d | SNR_eff=%+8.4f dB | sqrt(CRB_r_rep)=%10.6e m | cond_J_rep=%10.4e | n_sing=%d\n', ...
            K_s_here, SNR_eff_dB(ik), sqrt(CRB_r_rep(ik)), ...
            cond_J_rep_vec(ik), n_singular_rep_vec(ik));
end
fprintf('\n');

%% ========================================================================
%  SECTION 6: Delta_PC / Delta_GD_isolated DECOMPOSITION
%  (design point: Delta_PC from CRB_NB vs CRB_rep; Delta_GD_isolated =
%  Delta_FE - Delta_PC; sum_check as the primary correctness gate)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  DECOMPOSITION: Delta_FE = Delta_PC + Delta_GD_isolated\n');
fprintf('=============================================================\n\n');

Delta_PC_dB          = zeros(n_Ks, 1);
Delta_GD_isolated_dB = zeros(n_Ks, 1);
sum_check_dB         = zeros(n_Ks, 1);

fprintf('  K_s   | Delta_PC [dB] | Delta_GD_iso [dB] | Delta_FE [dB] | sum_check [dB]\n');
fprintf('  ------+---------------+--------------------+---------------+----------------\n');
for ik = 1:n_Ks
    Delta_PC_dB(ik) = 10*log10(CRB_r_NB_reference / CRB_r_rep(ik));
    Delta_GD_isolated_dB(ik) = Delta_FE_total_dB(ik) - Delta_PC_dB(ik);
    sum_check_dB(ik) = Delta_PC_dB(ik) + Delta_GD_isolated_dB(ik) ...
                        - Delta_FE_total_dB(ik);
    fprintf('  %5d | %+12.4f  | %+17.4f  | %+12.4f  | %+13.4e\n', ...
            K_s_sweep(ik), Delta_PC_dB(ik), Delta_GD_isolated_dB(ik), ...
            Delta_FE_total_dB(ik), sum_check_dB(ik));
end
fprintf('\n');

max_sum_check = max(abs(sum_check_dB));
fprintf('  Max |sum_check_dB| across sweep: %.4e\n', max_sum_check);
if max_sum_check > 1e-9
    fprintf('  *** WARNING: sum_check is not ~0. This checks pure algebraic\n');
    fprintf('  *** consistency (Delta_GD_isolated is DEFINED as Delta_FE -\n');
    fprintf('  *** Delta_PC), so a nonzero value indicates a bug -- likely a\n');
    fprintf('  *** CSV row-alignment or column-copy error -- not a physical\n');
    fprintf('  *** surprise. Investigate before trusting any number below.\n\n');
else
    fprintf('  Sum-check PASSED (~0 to floating-point precision, as expected\n');
    fprintf('  by algebraic construction).\n\n');
end

% Report at K_s=512 against the prior session's least-squares-fit
% predictions (targets to check against, not values to assume/hardcode --
% design point: predicted approx -5.71 dB / +0.70 dB, 0.0074 dB max
% residual against the six T-12b points).
idx_512 = find(K_s_sweep == 512, 1);
fprintf('  At K_s=512: Delta_PC = %+.4f dB (predicted approx -5.71 dB, ', ...
        Delta_PC_dB(idx_512));
fprintf('deviation %.4f dB)\n', Delta_PC_dB(idx_512) - (-5.71));
fprintf('  At K_s=512: Delta_GD_isolated = %+.4f dB (predicted approx ', ...
        Delta_GD_isolated_dB(idx_512));
fprintf('+0.70 dB, deviation %.4f dB)\n', Delta_GD_isolated_dB(idx_512) - 0.70);
fprintf('  At K_s=512: Delta_FE_total (already-verified P-RUN) = %+.4f dB\n\n', ...
        Delta_FE_total_dB(idx_512));

cond_J_rep_range = max(cond_J_rep_vec) / min(cond_J_rep_vec);
fprintf('  cond_J_rep range across sweep: min=%.4e, max=%.4e (ratio %.4e)\n', ...
        min(cond_J_rep_vec), max(cond_J_rep_vec), cond_J_rep_range);
fprintf('  n_singular_rep across sweep: min=%d, max=%d\n\n', ...
        min(n_singular_rep_vec), max(n_singular_rep_vec));

%% ========================================================================
%  SECTION 7: CSV EXPORT
% =========================================================================
ts = datestr(now, 'yyyymmdd_HHMMSS');
csv_name = sprintf('wb_crb_repeated_centre_sweep_%s.csv', ts);

T_out = table(K_s_sweep(:), SNR_eff_dB(:), sqrt(CRB_r_rep(:)), ...
              Delta_PC_dB(:), Delta_GD_isolated_dB(:), ...
              Delta_FE_total_dB(:), sum_check_dB(:), ...
              cond_J_rep_vec(:), n_singular_rep_vec(:), ...
    'VariableNames', {'K_s', 'SNR_eff_dB', 'sqrtCRBr_repCentre_m', ...
                       'Delta_PC_dB', 'Delta_GD_isolated_dB', ...
                       'Delta_FE_total_dB', 'sum_check_dB', ...
                       'cond_J_rep', 'n_singular_rep'});
writetable(T_out, csv_name);
fprintf('  Exported: %s\n\n', csv_name);

fprintf('=============================================================\n');
fprintf('  T-12c REPEATED-CENTRE-MANIFOLD DECOMPOSITION COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS (reused verbatim from wb_crb_fixed_energy_sweep.m /
%  wb_crb_globecom2026.m -- design point 4)
% =========================================================================
function J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_COMPUTE_FIM_SINGLE  Reused verbatim from wb_crb_globecom2026.m /
% wb_crb_ks_sweep.m / wb_crb_fixed_energy_sweep.m. See those files for
% the full docstring; unchanged here.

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
% LOC_PINV_SVD_DIAG  Reused verbatim from wb_crb_fixed_energy_sweep.m
% (itself extending loc_pinv_svd from wb_crb_globecom2026.m /
% wb_crb_ks_sweep.m with SVD diagnostics).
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
