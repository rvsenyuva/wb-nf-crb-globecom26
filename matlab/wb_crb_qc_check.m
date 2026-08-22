% =========================================================================
% wb_crb_qc_check.m
% =========================================================================
% GLOBECOM 2026 / Paper C revision sprint, follow-up task T-12c P-RUN (A).
%
% PURPOSE
%
% Measures the centre-frequency post-whitening spike SNR
%
%     q_c   = b_c^H * Q^{-1} * b_c,      Q = W^H W,   b_c = W^H a_c
%     rho_0 = p * q_c / N0
%
% and uses it to convert the repeated-centre-manifold law
%
%     Delta_PC(K_s) = 10*log10( (1 + rho_0) / (K_s + rho_0) )
%
% from a ONE-PARAMETER FIT (rho_0 back-solved from the T-12c P-RUN
% output, a P-CALC quantity) into a ZERO-PARAMETER PREDICTION (rho_0
% measured directly from the array/combiner geometry, a P-RUN quantity).
%
% This distinction is the whole point of the check. Paper C's TWC
% Reviewer 1 objected that "the CRB analysis rests on simulation rather
% than derivation". A fitted scalar does not answer that objection; a
% measured one does.
%
% ANALYTICAL BACKGROUND (Opus adjudication session, 2026-08-19)
%
% For the per-evaluation covariance used throughout this repository,
%
%     R = N0 * Q + p * b * b^H,
%
% whitening by Q^{-1/2} gives R~ = N0 * (I + rho * u u^H) with
% u = Q^{-1/2} b / sqrt(q), q = b^H Q^{-1} b, rho = p*q/N0. Differentiating
% with respect to (omega, kappa) produces two pieces: a dq/d(eta) piece
% lying exactly along dR/dp, and a directional piece
% p*q*(udot_i u^H + u udot_i^H) with udot_i = P_u^perp d(u)/d(eta_i).
% The directional piece is trace-orthogonal to BOTH u u^H and I, so
% eliminating the (p, N0) nuisance block is exactly clean and removes only
% the dq/d(eta) piece. Carrying the Slepian-Bangs trace through (two of
% four terms vanish because u^H udot_i = 0) gives
%
%     [J_eff]_ij = 2 * N_snap * w(rho) * Re{ udot_i^H udot_j },
%     w(rho)     = rho^2 / (1 + rho),
%
% with the geometry factor Re{udot_i^H udot_j} INDEPENDENT of rho. Hence
% w(rho) ~ rho^2 at low SNR (quadratic) and ~ rho - 1 at high SNR
% (linear); J_rep sits on this curve at neither asymptote.
%
% Because the repeated-centre construction uses K_s IDENTICAL copies,
% J_rep = K_s * J_c and the Schur complement commutes with the scalar, so
%
%     CRB_r,rep proportional to 1 / ( K_s * w(rho_0/K_s) ),
%
% and, with rho_k = p_k * q_c / N0, the convention-general law is
%
%     Delta_PC(K_s) = 10*log10[ K_s * w(rho_k) / w(rho_0) ].
%
%   - Standard convention (p_k = p, rho_k = rho_0): the w factors cancel
%     identically and Delta_PC = 10*log10(K_s). This IS Proposition 1.
%   - Fixed-energy convention (p_k = p/K_s): the law reduces to
%     Delta_PC = 10*log10( (1+rho_0) / (K_s+rho_0) ), tested below.
%
% DESIGN POINTS (author-confirmed before this script was written,
% session of 2026-08-19, T-12c P-RUN (A) pre-code confirmation)
%
%   1. Standalone new file. Does NOT modify, and is not called by,
%      wb_crb_repeated_centre_sweep.m, wb_crb_fixed_energy_sweep.m,
%      wb_crb_ks_sweep.m, or wb_crb_globecom2026.m. Placed in matlab/,
%      run from matlab/, per this repository's established convention.
%
%   2. Parameter block copied verbatim from
%      wb_crb_repeated_centre_sweep.m Section 1, including
%      rng(42,'twister') immediately before the W draw and with W as the
%      FIRST consumer of the random stream, so that W is bit-identical to
%      the combiner used by every other script in this repository.
%
%   3. q_c evaluated at the centre frequency only (alpha_k = 1). Uses the
%      MATLAB backslash operator (Q \ b_c), not inv(Q).
%
%   4. Gate 0 (numerical hygiene) -- HARD ERROR. Checks that the
%      Hermitian form b_c^H Q^{-1} b_c is real to within 1e-10 relative,
%      and that Q is positive definite. cond(Q) reported for the record.
%
%   5. Gate 1 (rho_0 identification) -- REPORTED, DOES NOT HALT.
%      |rho_0 - 213.60| / 213.60 < 0.01. The target 213.60 is the P-CALC
%      value back-solved from the six T-12c Delta_PC points (point-by-
%      point spread 0.016 percent), so genuine agreement should land far
%      inside a 1 percent gate; the loose tolerance keeps a pass
%      unambiguous rather than tuned. Predicted q_c = 21.36.
%
%   6. Gate 2 (zero-parameter closed-form reproduction) -- REPORTED,
%      DOES NOT HALT. Using the MEASURED rho_0 (not the back-solved
%      target), predicts Delta_PC at the six K_s values and compares
%      against the T-12c P-RUN column. Tolerance: max |residual| <
%      0.01 dB. Expectation from the Opus session's P-CALC analysis:
%      about 2.4e-4 dB.
%
%      Gates 1 and 2 deliberately do NOT halt: a failure is itself the
%      informative result, and halting would suppress the six-row residual
%      table and the Section 5 diagnostics needed to diagnose it. This
%      mirrors T-12c's own treatment of its sum-check. Gate 0 halts
%      because a Gate 0 failure means the numbers below are meaningless.
%
%   7. Optional add-on (author-approved): q_k spread across the K_s = 512
%      decimated subcarrier grid, plus participation ratios under linear
%      (w ~ q) and quadratic (w ~ q^2) weighting. This probes the
%      weight-concentration hypothesis offered for the observed
%      SNR-dependence of Delta_GD under the fixed-energy convention, and
%      gives T-12d a pre-registered mechanistic prediction rather than a
%      purely empirical curve. DIAGNOSTIC ONLY -- not gated, not
%      manuscript-facing.
%
%   8. Subcarrier grid: decimation over the FULL fixed band,
%      idx_s = round(linspace(1, K, K_s)), copied verbatim from
%      wb_crb_fixed_energy_sweep.m. Confirmed 2026-08-19 by direct
%      inspection of that script: every K_s samples the same 400 MHz
%      span, so the geometric span is identical across the sweep and only
%      the per-subcarrier power varies.
%
%   9. Outputs: two CSVs written to the current directory (matlab/), per
%      this repository's run-from-matlab-then-move convention.
%
% PROVENANCE NOTE
%
% rho_0 = 213.60 is currently P-CALC (Claude-side, back-solved from the
% T-12c console table). If Gate 1 passes, rho_0 becomes P-RUN and the
% closed form becomes manuscript-eligible. If Gate 1 fails, the law still
% fits the six points but rho_0 loses its physical identification and the
% closed form must NOT be promoted to Paper C without further work.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12c P-RUN (A), follow-up to T-12c (repeated-centre
%          decomposition) and T-12b/CT-C (Delta_FE, closed 2026-08-14).
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

% -------------------------------------------------------------------------
% T-12c CSV path. Currently held locally in matlab/ (NOT committed to the
% repository pending the T-12c adjudication outcome). If and when that CSV
% is committed under csv/repeated_centre/, change this one line to
% '../csv/repeated_centre/wb_crb_repeated_centre_sweep_20260819_202648.csv'.
% -------------------------------------------------------------------------
CSV_T12C = 'wb_crb_repeated_centre_sweep_20260819_202648.csv';

% Gate 1 target and tolerances (see design points 5 and 6).
RHO0_TARGET_PCALC = 213.60;   % P-CALC back-solve from T-12c Delta_PC
GATE1_REL_TOL     = 0.01;     % 1 percent
GATE2_ABS_TOL_DB  = 0.01;     % dB
GATE0_IMAG_TOL    = 1e-10;    % relative

fprintf('=============================================================\n');
fprintf('  T-12c P-RUN (A) -- q_c COMPANION CHECK\n');
fprintf('=============================================================\n\n');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (verbatim from
%  wb_crb_repeated_centre_sweep.m Section 1, so that W is bit-identical)
% =========================================================================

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

m_bar = ((0:M-1) - (M-1)/2).';          % centred element indices
W     = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));  % seed-42 combiner

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m\n', theta_true_deg, r_true);
fprintf('  p=%.4f, N0=%.4f (SNR=%d dB), N=%d snapshots\n', ...
        p_true, N0_true, SNR_dB, N_snap);
fprintf('  B (fixed) = %.0f MHz, Delta_f = %.0f kHz\n', ...
        B_val/1e6, Delta_f/1e3);

K_val_full = round(B_val / Delta_f);
fprintf('  K = round(B/Delta_f) = %d  (expected 3333)\n', K_val_full);
if K_val_full ~= 3333
    error('wb_crb_qc_check:K_mismatch', ...
        'K_val_full = %d, expected 3333. STOP and flag before proceeding.', ...
        K_val_full);
end

K_s_sweep = [64, 128, 256, 512, 1024, K_val_full];
n_Ks      = length(K_s_sweep);

fprintf('-------------------------------------------------------------\n\n');

%% ========================================================================
%  SECTION 2: CENTRE-FREQUENCY q_c AND rho_0, WITH GATE 0
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 2: q_c AT THE CENTRE FREQUENCY (alpha_k = 1)\n');
fprintf('=============================================================\n\n');

alpha_c = 1;
a_c = exp(1j*alpha_c*omega_true*m_bar - 1j*alpha_c*kappa_true*m_bar.^2);

Q   = W' * W;
b_c = W' * a_c;

z_c        = Q \ b_c;
qc_complex = b_c' * z_c;
q_c        = real(qc_complex);
imag_rel   = abs(imag(qc_complex)) / abs(q_c);

Q_herm  = (Q + Q') / 2;
eig_Q   = eig(Q_herm);
minEigQ = min(real(eig_Q));
cond_Q  = cond(Q);

fprintf('  q_c = b_c^H * Q^-1 * b_c    = %.9f\n', q_c);
fprintf('  relative |imag| of the form = %.3e\n', imag_rel);
fprintf('  min eig(Q)                  = %.6e\n', minEigQ);
fprintf('  cond(Q)                     = %.6e\n\n', cond_Q);

% ---- GATE 0 (HARD ERROR) ------------------------------------------------
gate0_pass = (imag_rel < GATE0_IMAG_TOL) && (minEigQ > 0);
if ~gate0_pass
    error('wb_crb_qc_check:gate0', ...
        ['GATE 0 FAILED. imag_rel = %.3e (tol %.1e), min eig(Q) = %.6e ' ...
         '(must be > 0). The Hermitian form is not real or Q is not ' ...
         'positive definite; every number downstream is meaningless. ' ...
         'STOP and diagnose.'], imag_rel, GATE0_IMAG_TOL, minEigQ);
end
fprintf('  GATE 0 PASSED (Hermitian form real, Q positive definite).\n\n');

rho_0    = p_true * q_c / N0_true;
rho_0_dB = 10*log10(rho_0);

fprintf('  rho_0 = p * q_c / N0        = %.6f  (%.4f dB)\n', rho_0, rho_0_dB);
fprintf('  E[q_c] for a random combiner = %d (= N_RF); this is one draw.\n\n', ...
        N_RF);

%% ========================================================================
%  SECTION 3: GATE 1 -- rho_0 IDENTIFICATION AGAINST THE P-CALC TARGET
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 3: GATE 1 -- rho_0 IDENTIFICATION\n');
fprintf('=============================================================\n\n');

qc_target   = RHO0_TARGET_PCALC * N0_true / p_true;
rho0_relerr = abs(rho_0 - RHO0_TARGET_PCALC) / RHO0_TARGET_PCALC;
gate1_pass  = (rho0_relerr < GATE1_REL_TOL);

fprintf('  Target rho_0 (P-CALC back-solve from T-12c) = %.4f\n', ...
        RHO0_TARGET_PCALC);
fprintf('  Implied target q_c                          = %.4f\n', qc_target);
fprintf('  Measured rho_0 (P-RUN, this script)         = %.6f\n', rho_0);
fprintf('  Measured q_c   (P-RUN, this script)         = %.6f\n', q_c);
fprintf('  Relative error                              = %.6e  (tol %.1e)\n', ...
        rho0_relerr, GATE1_REL_TOL);
if gate1_pass
    fprintf('\n  GATE 1 PASSED.\n\n');
else
    fprintf('\n  ***** GATE 1 FAILED *****\n');
    fprintf('  The closed form may still fit the six points, but rho_0 loses\n');
    fprintf('  its physical identification. Do NOT promote the law to Paper C\n');
    fprintf('  on the basis of this run. Continuing so the full diagnostic\n');
    fprintf('  output below is available.\n\n');
end

%% ========================================================================
%  SECTION 4: GATE 2 -- ZERO-PARAMETER CLOSED-FORM REPRODUCTION
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 4: GATE 2 -- ZERO-PARAMETER PREDICTION OF Delta_PC\n');
fprintf('=============================================================\n\n');

if exist(CSV_T12C, 'file') ~= 2
    error('wb_crb_qc_check:csv_missing', ...
        ['T-12c CSV not found: %s\nExpected in the current directory ' ...
         '(run this script from matlab/). Update CSV_T12C at the top of ' ...
         'this file if the CSV has been moved.'], CSV_T12C);
end

T12c = readtable(CSV_T12C);
varn = T12c.Properties.VariableNames;

req = {'K_s', 'Delta_PC_dB'};
for ii = 1:numel(req)
    if ~ismember(req{ii}, varn)
        error('wb_crb_qc_check:csv_column', ...
            ['Required column ''%s'' not present in %s.\nAvailable ' ...
             'columns: %s'], req{ii}, CSV_T12C, strjoin(varn, ', '));
    end
end

if height(T12c) ~= n_Ks || ~isequal(sort(T12c.K_s(:)), sort(K_s_sweep(:)))
    error('wb_crb_qc_check:grid_mismatch', ...
        ['T-12c CSV K_s grid does not match this script''s K_s_sweep. ' ...
         'CSV has %d rows. STOP and reconcile before proceeding.'], ...
        height(T12c));
end

Delta_PC_meas = zeros(n_Ks, 1);
for ik = 1:n_Ks
    row_here = T12c(T12c.K_s == K_s_sweep(ik), :);
    if height(row_here) ~= 1
        error('wb_crb_qc_check:row_count', ...
            'Expected exactly one K_s=%d row in the T-12c CSV, found %d.', ...
            K_s_sweep(ik), height(row_here));
    end
    Delta_PC_meas(ik) = row_here.Delta_PC_dB;
end

% Closed form, using the MEASURED rho_0. No fitted parameters.
Delta_PC_pred = 10*log10( (1 + rho_0) ./ (K_s_sweep(:) + rho_0) );
resid_dB      = Delta_PC_pred - Delta_PC_meas;

% Point-by-point back-solve of rho_0 from each measured Delta_PC, reported
% for reference (this is the P-CALC route the target came from).
r_K      = 10.^(Delta_PC_meas / 10);
rho_hat  = (K_s_sweep(:) .* r_K - 1) ./ (1 - r_K);

fprintf('  Closed form: Delta_PC(K_s) = 10*log10[ (1+rho_0)/(K_s+rho_0) ]\n');
fprintf('  evaluated at the MEASURED rho_0 = %.6f (no fitted parameters).\n\n', ...
        rho_0);
fprintf('  K_s   | Delta_PC meas | Delta_PC pred | residual [dB] | rho_hat(row)\n');
fprintf('  ------+---------------+---------------+---------------+-------------\n');
for ik = 1:n_Ks
    fprintf('  %5d |     %+9.4f |     %+9.4f |   %+10.3e | %11.4f\n', ...
            K_s_sweep(ik), Delta_PC_meas(ik), Delta_PC_pred(ik), ...
            resid_dB(ik), rho_hat(ik));
end

max_abs_resid = max(abs(resid_dB));
rms_resid     = sqrt(mean(resid_dB.^2));
gate2_pass    = (max_abs_resid < GATE2_ABS_TOL_DB);

fprintf('\n  Max |residual| = %.6e dB   (tol %.1e dB)\n', ...
        max_abs_resid, GATE2_ABS_TOL_DB);
fprintf('  RMS residual   = %.6e dB\n', rms_resid);
fprintf('  rho_hat spread across rows: min=%.4f, max=%.4f (%.4f percent)\n', ...
        min(rho_hat), max(rho_hat), ...
        100*(max(rho_hat) - min(rho_hat))/mean(rho_hat));
if gate2_pass
    fprintf('\n  GATE 2 PASSED. The closed form reproduces all six P-RUN\n');
    fprintf('  points with ZERO free parameters.\n\n');
else
    fprintf('\n  ***** GATE 2 FAILED *****\n');
    fprintf('  The measured rho_0 does not reproduce the T-12c sweep within\n');
    fprintf('  tolerance. Compare rho_hat(row) above against the measured\n');
    fprintf('  rho_0 to see whether the discrepancy is a constant offset\n');
    fprintf('  (suggesting a definition mismatch) or K_s-dependent\n');
    fprintf('  (suggesting the law itself is incomplete).\n\n');
end

%% ========================================================================
%  SECTION 5: OPTIONAL DIAGNOSTIC -- q_k SPREAD AND WEIGHT CONCENTRATION
%  (design point 7; NOT gated, NOT manuscript-facing)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 5: q_k SPREAD DIAGNOSTIC (K_s = 512, DIAGNOSTIC ONLY)\n');
fprintf('=============================================================\n\n');

K_s_diag = 512;

k_v_full = (0:K_val_full-1).';
f_v_full = fc + (k_v_full - (K_val_full-1)/2) * Delta_f;
al_v_full = f_v_full / fc;

idx_s  = round(linspace(1, K_val_full, K_s_diag));
al_sub = al_v_full(idx_s);

q_k = zeros(K_s_diag, 1);
for ks = 1:K_s_diag
    a_k     = exp(1j*al_sub(ks)*omega_true*m_bar ...
                - 1j*al_sub(ks)*kappa_true*m_bar.^2);
    b_k     = W' * a_k;
    q_k(ks) = real(b_k' * (Q \ b_k));
end

qk_min = min(q_k);
qk_med = median(q_k);
qk_max = max(q_k);
qk_mean = mean(q_k);
qk_std = std(q_k);
qk_cv  = qk_std / qk_mean;

% Participation ratios: effective number of subcarriers actually carrying
% the information, under linear (w ~ q, high-SNR) and quadratic
% (w ~ q^2, low-SNR) weighting. A materially smaller N_eff under quadratic
% weighting is the weight-concentration mechanism proposed for the observed
% SNR-dependence of Delta_GD under the fixed-energy convention.
N_eff_lin  = (sum(q_k)   )^2 / sum(q_k.^2);
N_eff_quad = (sum(q_k.^2))^2 / sum(q_k.^4);

fprintf('  alpha_k range over the decimated grid: [%.6f, %.6f]\n', ...
        min(al_sub), max(al_sub));
fprintf('  q_k  min / median / max = %.4f / %.4f / %.4f\n', ...
        qk_min, qk_med, qk_max);
fprintf('  q_k  mean = %.4f, std = %.4f, CV = %.4f\n', ...
        qk_mean, qk_std, qk_cv);
fprintf('  q_c (alpha=1, Section 2)  = %.4f\n\n', q_c);
fprintf('  Participation ratio, linear weighting    (w ~ q)   : %.2f of %d\n', ...
        N_eff_lin, K_s_diag);
fprintf('  Participation ratio, quadratic weighting (w ~ q^2) : %.2f of %d\n', ...
        N_eff_quad, K_s_diag);
fprintf('  Concentration ratio N_eff_quad / N_eff_lin         : %.4f\n\n', ...
        N_eff_quad / N_eff_lin);
fprintf('  DIAGNOSTIC ONLY. Not a gate. Feeds the T-12d hypothesis that\n');
fprintf('  the SNR-dependence of Delta_GD under fixed energy is driven by\n');
fprintf('  weight concentration as w(rho) crosses from linear to quadratic.\n\n');

%% ========================================================================
%  SECTION 6: CSV EXPORT
% =========================================================================

ts = datestr(now, 'yyyymmdd_HHMMSS');

fn_summary = sprintf('wb_crb_qc_check_%s.csv', ts);
T_summary = table(q_c, rho_0, rho_0_dB, cond_Q, imag_rel, minEigQ, ...
    RHO0_TARGET_PCALC, qc_target, rho0_relerr, double(gate1_pass), ...
    max_abs_resid, rms_resid, double(gate2_pass), ...
    qk_min, qk_med, qk_max, qk_mean, qk_std, qk_cv, ...
    N_eff_lin, N_eff_quad, ...
    'VariableNames', {'q_c', 'rho_0', 'rho_0_dB', 'cond_Q', 'imag_rel', ...
    'min_eig_Q', 'rho_0_target_PCALC', 'q_c_target_PCALC', ...
    'rho_0_rel_err', 'gate1_pass', 'max_abs_resid_dB', 'rms_resid_dB', ...
    'gate2_pass', 'qk_min', 'qk_median', 'qk_max', 'qk_mean', 'qk_std', ...
    'qk_cv', 'N_eff_linear', 'N_eff_quadratic'});
writetable(T_summary, fn_summary);

fn_pred = sprintf('wb_crb_qc_check_predtable_%s.csv', ts);
T_pred = table(K_s_sweep(:), Delta_PC_meas, Delta_PC_pred, resid_dB, rho_hat, ...
    'VariableNames', {'K_s', 'Delta_PC_meas_dB', 'Delta_PC_pred_dB', ...
    'resid_dB', 'rho_hat_backsolved'});
writetable(T_pred, fn_pred);

fprintf('  Exported: %s\n', fn_summary);
fprintf('  Exported: %s\n\n', fn_pred);

%% ========================================================================
%  SECTION 7: VERDICT
% =========================================================================

fprintf('=============================================================\n');
fprintf('  VERDICT\n');
fprintf('=============================================================\n\n');
fprintf('  GATE 0 (Hermitian form real, Q pos. def.) : PASSED\n');
if gate1_pass
    fprintf('  GATE 1 (rho_0 identification)             : PASSED\n');
else
    fprintf('  GATE 1 (rho_0 identification)             : ***** FAILED *****\n');
end
if gate2_pass
    fprintf('  GATE 2 (zero-parameter closed form)       : PASSED\n');
else
    fprintf('  GATE 2 (zero-parameter closed form)       : ***** FAILED *****\n');
end
fprintf('\n');
if gate1_pass && gate2_pass
    fprintf('  rho_0 = %.6f is now P-RUN, not P-CALC. The law\n', rho_0);
    fprintf('    Delta_PC(K_s) = 10*log10[ (1+rho_0)/(K_s+rho_0) ]\n');
    fprintf('  is a zero-parameter prediction confirmed to %.3e dB.\n', ...
            max_abs_resid);
else
    fprintf('  At least one gate failed. rho_0 remains P-CALC and the closed\n');
    fprintf('  form must NOT be promoted to manuscript-facing text.\n');
end
fprintf('\n');
fprintf('=============================================================\n');
fprintf('  T-12c P-RUN (A) -- q_c COMPANION CHECK COMPLETE\n');
fprintf('=============================================================\n');
