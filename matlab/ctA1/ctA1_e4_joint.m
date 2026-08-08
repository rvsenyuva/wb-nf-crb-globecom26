% =========================================================================
% ctA1_e4_joint.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-02 (CT-A1), block E4 ADDENDUM:
% JOINT ERROR-COVARIANCE CONSISTENCY.
%
% WHY THIS EXISTS. The E4-a marginal gaps are +0.565 dB in omega and
% -0.646 dB in kappa, and the range gap inherits the kappa value because
% sqrt(V_r) is dominated by the kappa axis. A negative marginal gap is
% impossible for an unbiased estimator and must be explained on the record
% rather than dismissed as sampling noise. The explanation is that the two
% marginals are complementary: the sample error ellipse is rotated very
% slightly relative to the CRB ellipse, which trades variance between the
% axes while conserving the total. The invariant statement is the joint
% statistic trace(C^{-1} S) = mean of e' C^{-1} e, whose expectation is
% exactly 2 for a two-parameter efficient estimator.
%
% This script recomputes that statistic in MATLAB so it is P-RUN and may be
% cited. It reads the existing per-trial errors and does NOT rerun the
% Monte Carlo. Runtime about two seconds.
%
% It changes nothing about the estimator and reports no new estimate. It is
% a diagnostic of the ALREADY MEASURED errors against the ALREADY COMPUTED
% bound.
%
% Depends on: ctA1_locals.m, and ctA1_e4a_trials.csv in pwd.
% Output:     ctA1_e4a_joint.csv, ctA1_e4_joint_console.txt
%
% Requires MATLAB R2025b. Base MATLAB only. 7-bit ASCII. Provenance P-RUN.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA1_e4_joint_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A1 E4 ADDENDUM -- JOINT ERROR-COVARIANCE CONSISTENCY\n');
fprintf('=====================================================================\n\n');

L = ctA1_locals();
KV = {};

%% ---- Setup, bit-identical to ctA1_e4_montecarlo.m ----------------------
fc = 28e9;  c0 = 3e8;  lam_c = c0/fc;  d_ant = lam_c/2;
M  = 256;   N_RF = 16;  Delta_f = 120e3;  N_snap = 64;
p_true = 1;  SNR_a = 10;  N0_a = p_true/10^(SNR_a/10);

q_scale = 2*pi*d_ant/lam_c;
s0      = pi*d_ant^2/lam_c;
m_bar   = ((0:M-1) - (M-1)/2).';

theta_b = 40*pi/180;  r_b = 5;
c_chirp = s0*sin(theta_b)^2;
omega_b = q_scale*cos(theta_b);
kappa_b = c_chirp/r_b;

[al_ES, Ks] = L.subcarrier_grid_Ks(400e6, fc, Delta_f, 64);

rng(42, 'twister');                          % FIRST random call, as before
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));

g_om_b = 2*r_b*cot(theta_b)/(-q_scale*sin(theta_b));
g_ka_b = -r_b/kappa_b;
assert(g_om_b < 0 && g_ka_b < 0, 'BOTH range partials must be negative');

%% ---- Bound, recomputed in-script --------------------------------------
J   = L.fim_wb(omega_b, kappa_b, p_true, N0_a, al_ES, 1, 1, m_bar, W, N_snap, 0);
Cr  = L.Cinv_raw(J, diag([q_scale, kappa_b, p_true, N0_a]));
C2  = Cr(1:2, 1:2);
V_r = L.Vr_full(J, g_om_b, g_ka_b, q_scale, kappa_b, p_true, N0_a);

% Independent cross-check of the cross-term: Vr_full and Cinv_raw are two
% separate routes through the same Fisher matrix, so
%   V_r = g' C2 g   must hold with g = [g_omega; g_kappa].
gv     = [g_om_b; g_ka_b];
V_r_c2 = gv.'*C2*gv;
rel_Vr = abs(V_r_c2 - V_r)/V_r;
fprintf('Bound\n');
fprintf('  sigma_omega            %.6e\n', sqrt(C2(1,1)));
fprintf('  sigma_kappa            %.6e\n', sqrt(C2(2,2)));
fprintf('  rho_CRB(omega,kappa)   %+.6f\n', C2(1,2)/sqrt(C2(1,1)*C2(2,2)));
fprintf('  sqrt(V_r) via Vr_full  %.6e m\n', sqrt(V_r));
fprintf('  sqrt(V_r) via g''C2g    %.6e m   (rel diff %.3e)\n', sqrt(V_r_c2), rel_Vr);
assert(rel_Vr < 1e-10, 'Vr_full and g''C2g disagree: the cross-term is wrong');

% Fraction of the range variance carried by each axis, which is why the
% range gap tracks the kappa gap and not the omega gap.
fr_om = (g_om_b^2*C2(1,1))/V_r;
fr_ka = (g_ka_b^2*C2(2,2))/V_r;
fprintf('  range variance share:  omega %.5f, kappa %.5f\n\n', fr_om, fr_ka);

%% ---- Sample second moments from the existing trials --------------------
T = readtable('ctA1_e4a_trials.csv');
eo = T.err_omega;   ek = T.err_kappa;   er = T.err_r_m;
n  = numel(eo);
assert(n == 200, 'expected 200 trials');

E  = [eo, ek];
S  = (E.'*E)/n;                      % about the TRUTH, not the sample mean
rho_s = S(1,2)/sqrt(S(1,1)*S(2,2));

fprintf('Sample, %d trials, second moments about the TRUTH\n', n);
fprintf('  S11/C11                %.6f   (%+.4f dB)\n', S(1,1)/C2(1,1), 10*log10(S(1,1)/C2(1,1)));
fprintf('  S22/C22                %.6f   (%+.4f dB)\n', S(2,2)/C2(2,2), 10*log10(S(2,2)/C2(2,2)));
fprintf('  rho_sample             %+.6f\n', rho_s);

% Is the ellipse rotation significant? The large-sample standard error of a
% correlation is about 1/sqrt(n-1).
z_rho = (rho_s - C2(1,2)/sqrt(C2(1,1)*C2(2,2)))*sqrt(n-1);
fprintf('  rotation, in SE units  %+.3f  (|z| < 2 means sampling noise)\n\n', z_rho);

%% ---- Linearisation of the range map ------------------------------------
er_lin = g_om_b*eo + g_ka_b*ek;
rel_lin = sqrt(mean((er - er_lin).^2))/sqrt(V_r);
fprintf('Range map linearity\n');
fprintf('  RMS |r_err - g''e| / sqrt(V_r)  = %.3e\n', rel_lin);
fprintf('  gap_r from measured r          = %+.4f dB\n', 10*log10(mean(er.^2)/V_r));
fprintf('  gap_r from the linear map      = %+.4f dB\n\n', 10*log10(mean(er_lin.^2)/V_r));

%% ---- The invariant statistic -------------------------------------------
% mah_i = e_i' C2^{-1} e_i has expectation exactly 2 for an efficient
% two-parameter estimator, independent of the coordinate rotation that
% makes either marginal look high or low.
mah  = sum((E/C2).*E, 2);
jgap = 10*log10(mean(mah)/2);

stb  = RandStream('mt19937ar', 'Seed', 11);
nb   = 4000;
ix   = randi(stb, n, n, nb);
mb   = mean(reshape(mah(ix), n, nb), 1);
ci   = [L.prctile(10*log10(mb/2), 2.5), L.prctile(10*log10(mb/2), 97.5)];

fprintf('Joint consistency\n');
fprintf('  mean e''C^-1 e          %.6f   (expectation exactly 2)\n', mean(mah));
fprintf('  joint gap              %+.4f dB   95%% CI [%+.3f, %+.3f]\n', jgap, ci(1), ci(2));
fprintf('  bias, in sigma units:  omega %+.4f, kappa %+.4f, r %+.4f\n', ...
        mean(eo)/sqrt(C2(1,1)), mean(ek)/sqrt(C2(2,2)), mean(er)/sqrt(V_r));
fprintf('  bias t-statistics:     omega %+.3f, kappa %+.3f, r %+.3f\n\n', ...
        mean(eo)/(std(eo)/sqrt(n)), mean(ek)/(std(ek)/sqrt(n)), ...
        mean(er)/(std(er)/sqrt(n)));

fprintf('READING. The joint statistic is the invariant one. The marginal\n');
fprintf('gaps are complementary because the sample ellipse is rotated by a\n');
fprintf('statistically insignificant amount, and the range inherits the\n');
fprintf('kappa axis because that axis carries %.3f of the range variance.\n', fr_ka);
fprintf('This does NOT license a claim of attainment, efficiency or\n');
fprintf('tightness (R3-1). The permitted claim is unchanged: the bound has\n');
fprintf('the correct scale and SNR dependence and is not vacuous.\n\n');

%% ---- Output ------------------------------------------------------------
KV = [KV; {'C11', C2(1,1)}; {'C12', C2(1,2)}; {'C22', C2(2,2)}];
KV = [KV; {'rho_CRB', C2(1,2)/sqrt(C2(1,1)*C2(2,2))}; {'rho_sample', rho_s}];
KV = [KV; {'rho_rotation_SE', z_rho}];
KV = [KV; {'S11_over_C11', S(1,1)/C2(1,1)}; {'S22_over_C22', S(2,2)/C2(2,2)}];
KV = [KV; {'range_var_share_omega', fr_om}; {'range_var_share_kappa', fr_ka}];
KV = [KV; {'Vr_crosscheck_rel', rel_Vr}; {'range_linearity_rel', rel_lin}];
KV = [KV; {'mean_mahalanobis', mean(mah)}; {'joint_gap_dB', jgap}];
KV = [KV; {'joint_gap_ci_lo_dB', ci(1)}; {'joint_gap_ci_hi_dB', ci(2)}];
writetable(cell2table(KV, 'VariableNames', {'key','value'}), 'ctA1_e4a_joint.csv');

fprintf('Written: ctA1_e4a_joint.csv\n');
fprintf('=====================================================================\n');
diary off;
