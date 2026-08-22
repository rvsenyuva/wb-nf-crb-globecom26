% =========================================================================
% wb_crb_anchor_rank_diag.m
% =========================================================================
% GLOBECOM 2026 / Paper C revision sprint, follow-up to T-12c P-RUN (B-pre).
%
% PURPOSE
%
% P-RUN (A) found that the closed form
%
%     Delta_PC(K_s) = 10*log10[ (1 + rho_0) / (K_s + rho_0) ]
%
% reproduces all six T-12c points with a residual that is EXACTLY CONSTANT
% at +1.525851e-04 dB (agreeing to 13 significant figures). P-RUN (B-pre)
% then ruled out the hypothesis that this offset came from the T-11
% narrowband CSV: a direct single-subcarrier evaluation reproduced the
% back-derived anchor to -8.7e-16 relative. That hypothesis is dead.
%
% But the same run printed the actual explanation alongside it:
%
%     cond(J_nb) = 5.7522e+09,   n_singular = 2
%
% The narrowband FIM is RANK-2 under the pipeline's 1e-6 relative
% pseudoinverse tolerance -- two of its four singular values fall below
% 1e-6 * s_max, so CRB_r_NB is computed from a TRUNCATED inverse. Every
% J_rep in the T-12c sweep, by contrast, had n_singular = 4 with cond
% between 3.2e3 and 4.6e4. The anchor and the sweep points are therefore
% being inverted at different effective ranks, while the derivation
% assumes exact full-rank inverses on both sides.
%
% Truncation discards the large 1/s contributions and so makes CRB_NB
% optimistically SMALL, which is the correct sign: the law says
% CRB_NB_law exceeds CRB_NB_used by 3.51e-05 relative.
%
% Note also that ill-conditioning here is a HIGH-power effect: J_rep is
% evaluated at p/K_s, and cond improves monotonically as K_s grows
% (4.6e4 at K_s=64 down to 3.2e3 at K_s=3333). The K_s=1 anchor sits at
% full power, rho_0 = 213.6, the worst-conditioned point of the family.
%
% THIS SCRIPT TESTS THAT EXPLANATION AND NOTHING ELSE.
%
% MANUSCRIPT IMPACT: NONE, and it is bounded here rather than asserted.
% The effect is 3.51e-05 relative in CRB, i.e. at most 1.53e-04 dB. The
% anchor normalises every Total_dB in the paper, so every reported dB
% figure shifts by at most 0.00015 dB: 27.793 stays 27.793, 0.700 stays
% 0.700, 11.948 mm stays 11.948 mm. Nothing moves at any printed digit.
% This is a provenance note, not a correction. The GLOBECOM camera-ready
% and arXiv v3 are unaffected.
%
% DESIGN POINTS (author-confirmed 2026-08-20, before this was written)
%
%   1. Standalone new file in matlab/, run from matlab/. Modifies and
%      calls nothing else. Diagnostic only.
%
%   2. Parameter block verbatim from wb_crb_repeated_centre_sweep.m
%      Section 1, rng(42,'twister') with W the FIRST consumer of the
%      random stream, so W is bit-identical to the five sibling scripts.
%
%   3. loc_compute_fim_single and loc_pinv_svd_diag copied verbatim, so
%      the "current pipeline" branch below is bit-identical to what
%      produced the T-11 / T-12b / T-12c numbers. A generalised
%      loc_pinv_svd_tol is added ONLY for the alternative tolerances.
%
%   4. Section 4 recomputes the whole Delta_PC sweep from scratch with
%      full inverses on BOTH sides, rather than algebraically shifting
%      the T-12c column by the Section 3 offset. Shifting would be
%      circular; recomputation is an independent test that also confirms
%      the rep points are themselves unaffected by truncation.
%
%   5. Gate 0 (hygiene) HARD ERROR. Gates A1 and A2 REPORTED, NOT
%      HALTING, per the standing convention in this sprint.
%
% PRE-REGISTERED PREDICTIONS (P-CALC, recorded before the run)
%
%   P1. sqrt(CRB_r_NB) via FULL inverse  = 11.9483176 mm, against
%       11.9481076 mm via the pipeline's pinv at 1e-6.
%   P2. offset = 10*log10(CRB_NB_full / CRB_NB_pinv1e6)
%              = +1.525851e-04 dB, reproducing P-RUN (A)'s constant
%       Gate 2 residual.
%   P3. With full inverses everywhere, the six Gate 2 residuals collapse
%       from 1.53e-04 dB to order 1e-12 dB.
%   P4. The near-null right-singular directions of J_nb lie predominantly
%       in the (p, N0) block, which is why truncating them barely
%       perturbs the kappa-kappa entry.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12c P-RUN (C), follow-up to wb_crb_qc_check.m and
%          wb_crb_qk_export.m.
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

CSV_T12C = 'wb_crb_repeated_centre_sweep_20260819_202648.csv';

OFFSET_PRED_DB    = 1.525851e-04;   % P-RUN (A) constant Gate 2 residual
SQRT_NB_FULL_PRED = 11.9483176;     % mm, P-CALC
GATE_A1_TOL_DB    = 1e-6;
GATE_A2_TOL_DB    = 1e-6;
TOL_PIPELINE      = 1e-6;           % pipeline default relative SVD tol
TOL_TIGHT         = 1e-12;          % alternative tolerance

fprintf('=============================================================\n');
fprintf('  T-12c P-RUN (C) -- NARROWBAND ANCHOR RANK DIAGNOSTIC\n');
fprintf('=============================================================\n\n');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (verbatim)
% =========================================================================

fc      = 28e9;
c0      = 3e8;
lam_c   = c0 / fc;
d_ant   = lam_c / 2;
M       = 256;
N_RF    = 16;
Delta_f = 120e3;
B_val   = 400e6;

L       = 1;
theta_true_deg = 40;
theta_true = theta_true_deg * pi / 180;
r_true     = 5;
omega_true = (2*pi*d_ant / lam_c) * cos(theta_true);
c_chirp    = (pi * d_ant^2 / lam_c) * sin(theta_true)^2;
kappa_true = c_chirp / r_true;
p_true     = 1;
SNR_dB     = 10;
N0_true    = sum(p_true) / (10^(SNR_dB/10));
N_snap     = 64;

m_bar = ((0:M-1) - (M-1)/2).';
W     = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));

K_val_full = round(B_val / Delta_f);
if K_val_full ~= 3333
    error('wb_crb_anchor_rank_diag:K_mismatch', ...
        'K_val_full = %d, expected 3333. STOP.', K_val_full);
end
K_s_sweep = [64, 128, 256, 512, 1024, K_val_full];
n_Ks      = length(K_s_sweep);

jac_r = (r_true^2 / c_chirp)^2;   % dr/dkappa squared, kappa = c_chirp / r
par_lab = {'omega', 'kappa', 'p', 'N0'};

% Centre-frequency q_c and rho_0, recomputed here (not hardcoded).
a_c   = exp(1j*omega_true*m_bar - 1j*kappa_true*m_bar.^2);
Q     = W' * W;
b_c   = W' * a_c;
q_c   = real(b_c' * (Q \ b_c));
rho_0 = p_true * q_c / N0_true;

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m\n', theta_true_deg, r_true);
fprintf('  p=%.4f, N0=%.4f (SNR=%d dB), N=%d snapshots\n', ...
        p_true, N0_true, SNR_dB, N_snap);
fprintf('  q_c = %.9f, rho_0 = %.9f (%.4f dB)\n\n', ...
        q_c, rho_0, 10*log10(rho_0));

%% ========================================================================
%  SECTION 2: SINGULAR STRUCTURE OF THE NARROWBAND FIM
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 2: SINGULAR STRUCTURE OF J_nb (K_s=1, alpha=1)\n');
fprintf('=============================================================\n\n');

J_nb = loc_compute_fim_single(omega_true, kappa_true, p_true, N0_true, ...
                              1, m_bar, W, N_snap);

% ---- GATE 0 (HARD ERROR) ----------------------------------------------
sym_rel = norm(J_nb - J_nb.', 'fro') / norm(J_nb, 'fro');
if ~all(isfinite(J_nb(:))) || sym_rel > 1e-12
    error('wb_crb_anchor_rank_diag:gate0', ...
        ['GATE 0 FAILED. finite = %d, symmetry rel = %.3e (tol 1e-12). ' ...
         'STOP and diagnose.'], all(isfinite(J_nb(:))), sym_rel);
end
fprintf('  GATE 0 PASSED (J_nb finite, symmetric to %.3e).\n\n', sym_rel);

[~, S_nb, V_nb] = svd(J_nb);
s_nb   = diag(S_nb);
s_rat  = s_nb / s_nb(1);
n_pipe = sum(s_nb > TOL_PIPELINE * s_nb(1));
n_tight = sum(s_nb > TOL_TIGHT * s_nb(1));

fprintf('  idx |  s_i          | s_i/s_max   | retained @1e-6 | retained @1e-12\n');
fprintf('  ----+---------------+-------------+----------------+----------------\n');
for ii = 1:length(s_nb)
    fprintf('   %2d | %13.6e | %11.4e |       %d        |       %d\n', ...
        ii, s_nb(ii), s_rat(ii), ...
        double(s_nb(ii) > TOL_PIPELINE*s_nb(1)), ...
        double(s_nb(ii) > TOL_TIGHT*s_nb(1)));
end
fprintf('\n  cond(J_nb) = %.6e\n', s_nb(1)/s_nb(end));
fprintf('  n_singular @ 1e-6  = %d   (pipeline default)\n', n_pipe);
fprintf('  n_singular @ 1e-12 = %d\n\n', n_tight);

fprintf('  Parameter composition |V(:,j)|^2 of each singular direction\n');
fprintf('  (tests prediction P4: near-null directions in the (p,N0) block)\n\n');
fprintf('  idx |   omega   |   kappa   |     p     |    N0\n');
fprintf('  ----+-----------+-----------+-----------+-----------\n');
Vcomp = abs(V_nb).^2;
for jj = 1:size(V_nb, 2)
    fprintf('   %2d | %9.6f | %9.6f | %9.6f | %9.6f\n', ...
        jj, Vcomp(1,jj), Vcomp(2,jj), Vcomp(3,jj), Vcomp(4,jj));
end
nullmass_pN0 = sum(sum(Vcomp(3:4, (n_pipe+1):end)));
nullmass_tot = size(Vcomp, 2) - n_pipe;
if nullmass_tot > 0
    fprintf('\n  Mass of the truncated directions in the (p,N0) block: %.4f of %d\n\n', ...
            nullmass_pN0, nullmass_tot);
else
    fprintf('\n  No directions truncated at the pipeline tolerance.\n\n');
end

%% ========================================================================
%  SECTION 3: THREE-WAY NARROWBAND ANCHOR COMPARISON (GATE A1)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 3: CRB_r_NB THREE WAYS (GATE A1)\n');
fprintf('=============================================================\n\n');

% (a) pipeline default: verbatim loc_pinv_svd_diag, relative tol 1e-6
[Jinv_a, cond_a, nsing_a] = loc_pinv_svd_diag(J_nb);
CRB_a = Jinv_a(2,2) * jac_r;

% (b) full inverse, no truncation
Jinv_b = J_nb \ eye(size(J_nb, 1));
CRB_b  = Jinv_b(2,2) * jac_r;
rcond_b = rcond(J_nb);

% (c) pseudoinverse at a tight tolerance
[Jinv_c, ~, nsing_c] = loc_pinv_svd_tol(J_nb, TOL_TIGHT);
CRB_c = Jinv_c(2,2) * jac_r;

sq_a = sqrt(CRB_a); sq_b = sqrt(CRB_b); sq_c = sqrt(CRB_c);

offset_ba_dB = 10*log10(CRB_b / CRB_a);
offset_ca_dB = 10*log10(CRB_c / CRB_a);
gate_a1_pass = (abs(offset_ba_dB - OFFSET_PRED_DB) < GATE_A1_TOL_DB);

fprintf('  (a) pinv, rel tol 1e-6  (PIPELINE) : sqrt(CRB_r_NB) = %.9f mm  [rank %d]\n', ...
        sq_a*1e3, nsing_a);
fprintf('  (b) full inverse (backslash)       : sqrt(CRB_r_NB) = %.9f mm  [rcond %.3e]\n', ...
        sq_b*1e3, rcond_b);
fprintf('  (c) pinv, rel tol 1e-12            : sqrt(CRB_r_NB) = %.9f mm  [rank %d]\n', ...
        sq_c*1e3, nsing_c);
fprintf('  P1 prediction for (b)              :                  %.7f mm\n\n', ...
        SQRT_NB_FULL_PRED);
fprintf('  offset (b) vs (a) = %.9e dB\n', offset_ba_dB);
fprintf('  offset (c) vs (a) = %.9e dB\n', offset_ca_dB);
fprintf('  P2 prediction     = %.9e dB\n', OFFSET_PRED_DB);
fprintf('  difference        = %.6e dB   (tol %.1e)\n', ...
        offset_ba_dB - OFFSET_PRED_DB, GATE_A1_TOL_DB);
if gate_a1_pass
    fprintf('\n  GATE A1 PASSED. The constant Gate 2 residual is the\n');
    fprintf('  pseudoinverse truncation at the narrowband anchor. The closed\n');
    fprintf('  form is exact; the pipeline anchor is optimistic by %.4e\n', ...
            10^(offset_ba_dB/10) - 1);
    fprintf('  relative, i.e. at most %.2e dB on any reported figure.\n\n', ...
            abs(offset_ba_dB));
else
    fprintf('\n  ***** GATE A1 FAILED *****\n');
    fprintf('  Truncation at the anchor does not account for the constant\n');
    fprintf('  residual. Compare (b) and (c): if they agree with each other\n');
    fprintf('  but not with the prediction, the offset is elsewhere in the\n');
    fprintf('  chain. Continuing so Section 4 output is available.\n\n');
end

%% ========================================================================
%  SECTION 4: FULL-INVERSE RECOMPUTATION OF THE Delta_PC SWEEP (GATE A2)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 4: Delta_PC RECOMPUTED WITH FULL INVERSES (GATE A2)\n');
fprintf('=============================================================\n\n');

if exist(CSV_T12C, 'file') ~= 2
    error('wb_crb_anchor_rank_diag:csv_missing', ...
        ['T-12c CSV not found: %s\nRun from matlab/, or update CSV_T12C ' ...
         'at the top of this file.'], CSV_T12C);
end
T12c = readtable(CSV_T12C);
v12c = T12c.Properties.VariableNames;
if ~ismember('Delta_PC_dB', v12c) || ~ismember('K_s', v12c)
    error('wb_crb_anchor_rank_diag:csv_column', ...
        'Required columns not in %s.\nAvailable: %s', ...
        CSV_T12C, strjoin(v12c, ', '));
end
if height(T12c) ~= n_Ks || ~isequal(sort(T12c.K_s(:)), sort(K_s_sweep(:)))
    error('wb_crb_anchor_rank_diag:grid_mismatch', ...
        'T-12c CSV K_s grid does not match K_s_sweep. STOP.');
end

CRB_rep_a   = zeros(n_Ks, 1);
CRB_rep_b   = zeros(n_Ks, 1);
nsing_rep   = zeros(n_Ks, 1);
cond_rep    = zeros(n_Ks, 1);
dPC_meas    = zeros(n_Ks, 1);

for ik = 1:n_Ks
    K_s_here = K_s_sweep(ik);
    p_scaled = p_true / K_s_here;

    J_c_here = loc_compute_fim_single(omega_true, kappa_true, p_scaled, ...
                                      N0_true, 1, m_bar, W, N_snap);
    J_rep = K_s_here * J_c_here;

    [Jinv_rep_a, cond_here, nsing_here] = loc_pinv_svd_diag(J_rep);
    CRB_rep_a(ik) = Jinv_rep_a(2,2) * jac_r;

    Jinv_rep_b = J_rep \ eye(size(J_rep, 1));
    CRB_rep_b(ik) = Jinv_rep_b(2,2) * jac_r;

    nsing_rep(ik) = nsing_here;
    cond_rep(ik)  = cond_here;

    row_here = T12c(T12c.K_s == K_s_here, :);
    dPC_meas(ik) = row_here.Delta_PC_dB;
end

% Reproduction check: pipeline anchor + pipeline rep must reproduce T-12c.
dPC_repro   = 10*log10(CRB_a ./ CRB_rep_a);
repro_resid = dPC_repro - dPC_meas;

% Full inverses on BOTH sides, versus the closed form at the measured rho_0.
dPC_full    = 10*log10(CRB_b ./ CRB_rep_b);
dPC_law     = 10*log10( (1 + rho_0) ./ (K_s_sweep(:) + rho_0) );
resid_full  = dPC_law - dPC_full;
resid_pipe  = dPC_law - dPC_meas;

rep_trunc_dB = 10*log10(CRB_rep_b ./ CRB_rep_a);

fprintf('  K_s   | n_sing | cond(J_rep) | rep trunc [dB] | repro resid [dB]\n');
fprintf('  ------+--------+-------------+----------------+------------------\n');
for ik = 1:n_Ks
    fprintf('  %5d |   %d    | %11.4e |   %+11.4e |    %+11.4e\n', ...
        K_s_sweep(ik), nsing_rep(ik), cond_rep(ik), ...
        rep_trunc_dB(ik), repro_resid(ik));
end

fprintf('\n  K_s   | dPC pipeline | dPC full-inv | closed form  | resid full [dB]\n');
fprintf('  ------+--------------+--------------+--------------+----------------\n');
for ik = 1:n_Ks
    fprintf('  %5d |   %+10.6f |   %+10.6f |   %+10.6f |   %+11.4e\n', ...
        K_s_sweep(ik), dPC_meas(ik), dPC_full(ik), dPC_law(ik), ...
        resid_full(ik));
end

max_resid_full = max(abs(resid_full));
max_resid_pipe = max(abs(resid_pipe));
max_repro      = max(abs(repro_resid));
gate_a2_pass   = (max_resid_full < GATE_A2_TOL_DB);

fprintf('\n  Max |repro resid| (pipeline path vs T-12c CSV) = %.4e dB\n', ...
        max_repro);
fprintf('  Max |resid| closed form vs PIPELINE Delta_PC    = %.4e dB\n', ...
        max_resid_pipe);
fprintf('  Max |resid| closed form vs FULL-INVERSE Delta_PC = %.4e dB  (tol %.1e)\n', ...
        max_resid_full, GATE_A2_TOL_DB);
fprintf('  P3 prediction: the full-inverse residual falls to order 1e-12 dB.\n');
if gate_a2_pass
    fprintf('\n  GATE A2 PASSED. With truncation removed, the closed form is\n');
    fprintf('  exact to %.2e dB. Delta_PC(K_s) = 10*log10[(1+rho_0)/(K_s+rho_0)]\n', ...
            max_resid_full);
    fprintf('  is an identity for the repeated-centre construction, not a fit.\n\n');
else
    fprintf('\n  ***** GATE A2 FAILED *****\n');
    fprintf('  Removing truncation did not close the residual. Inspect the\n');
    fprintf('  resid-full column for K_s structure: a constant offset points\n');
    fprintf('  to a remaining reference mismatch, a trend to a genuine gap in\n');
    fprintf('  the derivation.\n\n');
end

%% ========================================================================
%  SECTION 5: CSV EXPORT
% =========================================================================

ts = datestr(now, 'yyyymmdd_HHMMSS');

fn_sv = sprintf('wb_crb_anchor_rank_diag_sv_%s.csv', ts);
T_sv = table((1:length(s_nb)).', s_nb, s_rat, ...
    Vcomp(1,:).', Vcomp(2,:).', Vcomp(3,:).', Vcomp(4,:).', ...
    'VariableNames', {'idx', 's_i', 's_i_over_s_max', ...
    'V2_omega', 'V2_kappa', 'V2_p', 'V2_N0'});
writetable(T_sv, fn_sv);

fn_anchor = sprintf('wb_crb_anchor_rank_diag_anchor_%s.csv', ts);
T_anchor = table(sq_a, sq_b, sq_c, CRB_a, CRB_b, CRB_c, ...
    offset_ba_dB, offset_ca_dB, OFFSET_PRED_DB, double(gate_a1_pass), ...
    nsing_a, nsing_c, cond_a, rcond_b, q_c, rho_0, ...
    'VariableNames', {'sqrtCRB_NB_pinv1e6_m', 'sqrtCRB_NB_fullinv_m', ...
    'sqrtCRB_NB_pinv1e12_m', 'CRB_NB_pinv1e6', 'CRB_NB_fullinv', ...
    'CRB_NB_pinv1e12', 'offset_b_vs_a_dB', 'offset_c_vs_a_dB', ...
    'offset_predicted_dB', 'gate_A1_pass', 'n_singular_pinv1e6', ...
    'n_singular_pinv1e12', 'cond_J_nb', 'rcond_J_nb', 'q_c', 'rho_0'});
writetable(T_anchor, fn_anchor);

fn_sweep = sprintf('wb_crb_anchor_rank_diag_sweep_%s.csv', ts);
T_sweep = table(K_s_sweep(:), nsing_rep, cond_rep, ...
    CRB_rep_a, CRB_rep_b, rep_trunc_dB, ...
    dPC_meas, dPC_repro, repro_resid, dPC_full, dPC_law, ...
    resid_pipe, resid_full, ...
    'VariableNames', {'K_s', 'n_singular_rep', 'cond_J_rep', ...
    'CRB_rep_pinv1e6', 'CRB_rep_fullinv', 'rep_trunc_dB', ...
    'Delta_PC_T12c_dB', 'Delta_PC_repro_dB', 'repro_resid_dB', ...
    'Delta_PC_fullinv_dB', 'Delta_PC_law_dB', ...
    'resid_pipeline_dB', 'resid_fullinv_dB'});
writetable(T_sweep, fn_sweep);

fprintf('  Exported: %s\n', fn_sv);
fprintf('  Exported: %s\n', fn_anchor);
fprintf('  Exported: %s\n\n', fn_sweep);

%% ========================================================================
%  SECTION 6: VERDICT
% =========================================================================

fprintf('=============================================================\n');
fprintf('  VERDICT\n');
fprintf('=============================================================\n\n');
fprintf('  GATE 0  (J_nb finite and symmetric)  : PASSED\n');
if gate_a1_pass
    fprintf('  GATE A1 (truncation explains offset) : PASSED\n');
else
    fprintf('  GATE A1 (truncation explains offset) : ***** FAILED *****\n');
end
if gate_a2_pass
    fprintf('  GATE A2 (closed form exact, no trunc): PASSED  (%.2e dB)\n', ...
            max_resid_full);
else
    fprintf('  GATE A2 (closed form exact, no trunc): ***** FAILED *****  (%.2e dB)\n', ...
            max_resid_full);
end
fprintf('\n  Bound on manuscript impact: at most %.2e dB on any reported\n', ...
        max(abs(offset_ba_dB), abs(offset_ca_dB)));
fprintf('  figure. Nothing in the camera-ready moves at any printed digit.\n');
fprintf('\n=============================================================\n');
fprintf('  T-12c P-RUN (C) COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_COMPUTE_FIM_SINGLE  Copied verbatim from
% wb_crb_repeated_centre_sweep.m. Unchanged.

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
% LOC_PINV_SVD_DIAG  Copied verbatim from
% wb_crb_repeated_centre_sweep.m. Unchanged. Relative tolerance 1e-6.

    [U, S, V] = svd(J);
    s = diag(S);
    tol = 1e-6 * max(s);
    n_singular = sum(s > tol);
    s_inv = zeros(size(s));
    s_inv(s > tol) = 1 ./ s(s > tol);
    J_inv = V * diag(s_inv) * U';
    if min(s) > 0
        cond_J = max(s) / min(s);
    else
        cond_J = Inf;
    end
end

function [J_inv, cond_J, n_singular] = loc_pinv_svd_tol(J, rel_tol)
% LOC_PINV_SVD_TOL  Generalisation of loc_pinv_svd_diag to an arbitrary
% relative tolerance. Used ONLY for the alternative-tolerance branch in
% Section 3; the pipeline branch calls the verbatim function above.

    [U, S, V] = svd(J);
    s = diag(S);
    tol = rel_tol * max(s);
    n_singular = sum(s > tol);
    s_inv = zeros(size(s));
    s_inv(s > tol) = 1 ./ s(s > tol);
    J_inv = V * diag(s_inv) * U';
    if min(s) > 0
        cond_J = max(s) / min(s);
    else
        cond_J = Inf;
    end
end
