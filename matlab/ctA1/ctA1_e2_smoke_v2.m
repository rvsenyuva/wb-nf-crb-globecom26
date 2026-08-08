% =========================================================================
% ctA1_e2_smoke_v2.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-02 (CT-A1), block E2.
%
% SMOKE TEST ONLY. Confirms that the three E2 functions execute, honour the
% frozen conventions, and produce plausible estimates. It is NOT block E3.
%
%   - It emits NO gate verdicts. G-E1 through G-E8 are E3's job.
%   - Every number it prints is diagnostic. NONE may enter the manuscript.
%   - It is not a Monte Carlo and says nothing about RMSE or the CRB.
%
% CHANGES FROM v1 (all prompted by the v1 run, 2026-08-06):
%   S6  reports the predicted subspace-perturbation floor
%       f = (N_RF-1)(gamma+1)/(N_snap gamma^2) beside the measured Chat.
%       In v1 these agreed to 1.8 percent, which is the single strongest
%       end-to-end check available at zero cost.
%   S7  new: mismatched-model probe, alpha_model = 1. Exercises the
%       unique-alpha collapse of the coarse manifold build, which R4-8's
%       paired design depends on and which v1 never touched. Also exercises
%       the 2-D (single-trial) input path.
%   S8  new: chunking and parfor determinism probe. Runs 20 trials twice,
%       once with batch = 8 and npar = 6 and once with batch = 200 and
%       npar = 0, and requires bit-identical estimates. Neither the
%       multi-chunk path nor the parfor path was exercised in v1, and both
%       carry E4 and CT-A2. Doubles as the per-trial cost measurement for
%       the T-03 runtime projection.
%
% Self-contained: depends only on wb_nf_gen_eigvecs.m, wb_nf_music_grad.m
% and wb_nf_music_est.m. The three helper locals at the bottom are VERBATIM
% copies from stageD_ctg_o2_o3_s0c.m (loc_subcarrier_grid_Ks, loc_whiten,
% loc_bvec). They must not be allowed to diverge from that file.
%
% Requires: MATLAB R2025b. Base MATLAB, plus Parallel Computing Toolbox for
% section 8 only (set N_PAR_PROBE = 0 to skip the pool). Opening the pool
% for the first time adds 10 to 30 s that is not estimator runtime.
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA1_e2_smoke_v2_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=============================================================\n');
fprintf('  CT-A1 BLOCK E2 -- SMOKE TEST v2 (no gates, no manuscript values)\n');
fprintf('=============================================================\n\n');

t_all = tic;

N_PROBE     = 20;    % section 8 trial count
N_PAR_PROBE = 6;     % workers for the section 8 parfor path; 0 disables

%% ------------------------------------------------------------------------
%  1. Frozen conventions (spec v2 Section 2)
% -------------------------------------------------------------------------
fc      = 28e9;
c0      = 3e8;                       % NOT 299792458
lam_c   = c0/fc;
d_ant   = lam_c/2;
M       = 256;
N_RF    = 16;
Delta_f = 120e3;
N_snap  = 64;

theta_true_deg = 40;
theta_true     = theta_true_deg*pi/180;
r_true         = 5;
q_scale        = 2*pi*d_ant/lam_c;              % = pi
omega_true     = q_scale*cos(theta_true);       % CODE convention, +q cos
s0             = pi*d_ant^2/lam_c;
c_chirp        = s0*sin(theta_true)^2;
kappa_true     = c_chirp/r_true;
p_true         = 1;
SNR_dB         = 10;
N0             = p_true/(10^(SNR_dB/10));

m_bar = ((0:M-1) - (M-1)/2).';
mb2   = m_bar.^2;

d_omega_d_theta = -q_scale*sin(theta_true);
g_omega_ref     = 2*r_true*cot(theta_true)/d_omega_d_theta;
g_kappa_ref     = -r_true/kappa_true;

fprintf('  M=%d  N_RF=%d  fc=%.0f GHz  N_snap=%d\n', M, N_RF, fc/1e9, N_snap);
fprintf('  theta=%.0f deg  r=%g m  omega_0=%.15f  kappa_0=%.15e\n', ...
        theta_true_deg, r_true, omega_true, kappa_true);
fprintf('  s0=%.15e  c_chirp=%.16e\n', s0, c_chirp);
fprintf('  g_omega=%.12f m   g_kappa=%.6f m   [BOTH NEGATIVE]\n', ...
        g_omega_ref, g_kappa_ref);

assert(abs(q_scale - pi) < 1e-14, 'q must equal pi at half-wavelength');
assert(abs(s0 - 8.414980322115517e-03) < 1e-17, 's0');
assert(abs(c_chirp - 3.4768671620385386e-03) < 1e-18, 'c_chirp');
assert(abs(omega_true - 2.406599594825865) < 1e-14, 'omega_0');
assert(abs(g_omega_ref + 5.901590894117862) < 1e-9,  'g_omega sign/value');
assert(abs(g_kappa_ref + 7190.38112038256)  < 1e-6,  'g_kappa sign/value');
assert(abs(max(mb2) - 16256.25) < 1e-9, 'max(mb2)');
assert(abs(sum(m_bar))    < 1e-9, 'centring sum(m_bar)');
assert(abs(sum(m_bar.^3)) < 1e-6, 'centring sum(m_bar^3)');
fprintf('  Section 2 constants: OK\n\n');

%% ------------------------------------------------------------------------
%  2. Estimator subcarrier grid (al_ES, K_s = 64)
% -------------------------------------------------------------------------
B_WB   = 400e6;
KS_EST = 64;
[al_ES, Ks_ES] = loc_subcarrier_grid_Ks(B_WB, fc, Delta_f, KS_EST);

md2 = mean((al_ES - 1).^2);
assert(Ks_ES == 64, 'estimator grid must retain 64 subcarriers');
assert(abs(md2 - 1.753195982142857e-05) < 1e-15, 'EST mean(delta^2)');
fprintf('  al_ES: K_s=%d   mean(delta^2)=%.15e   OK\n', Ks_ES, md2);

%% ------------------------------------------------------------------------
%  3. Canonical combiner -- MUST be the first random call
% -------------------------------------------------------------------------
rng(42, 'twister');
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));
[Gw, Tw] = loc_whiten(W);

id_err = norm(Tw*Gw*Tw' - eye(N_RF), 'fro');
a_chk  = exp(1j*al_ES(1)*omega_true*m_bar - 1j*al_ES(1)*kappa_true*mb2);
nrm_a  = real(a_chk'*a_chk);

b0  = loc_bvec(W, Tw, al_ES, m_bar, mb2, omega_true, kappa_true);
eb  = sum(abs(b0).^2, 1);

fprintf('  ||T_W G_W T_W^H - I||_F = %.3e   (S0-C: 1.062e-15)\n', id_err);
fprintf('  ||a_k||^2               = %.10f   (must be %d)\n', nrm_a, M);
fprintf('  mean ||b_k||^2          = %.4f      (S0-C: 18.31)\n', mean(eb));
assert(id_err < 1e-10, 'whitening identity');
assert(abs(nrm_a - M) < 1e-8, 'steering norm: 1/sqrt(M) lives in W, not a');
fprintf('\n');

%% ------------------------------------------------------------------------
%  4. Search grid (inherited from S0-C without modification)
% -------------------------------------------------------------------------
N_OMEGA = 1536;  N_KAPPA = 288;  K_COARSE = 8;  N_CAND = 200;
R_MIN_SEARCH = 0.5;  R_MAX_SEARCH = 200;

om_grid = linspace(-pi, pi, N_OMEGA).';
om_grid = om_grid(2:end-1);
ka_max  = c_chirp/R_MIN_SEARCH;
ka_min  = c_chirp/R_MAX_SEARCH;
ka_grid = linspace(ka_min, ka_max, N_KAPPA).';
idx_c   = round(linspace(1, Ks_ES, K_COARSE));

assert(isequal(idx_c(:).', [1 10 19 28 37 46 55 64]), 'idx_c');
assert(all(idx_c(1:4) + idx_c(8:-1:5) == 65), ...
       'detection subcarriers must be symmetric about the carrier');
fprintf('  idx_c = %s   pairwise sums = 65   OK\n', mat2str(idx_c(:).'));
fprintf('  omega grid %d pts, kappa grid %d pts, N_CAND=%d, K_COARSE=%d\n\n', ...
        numel(om_grid), numel(ka_grid), N_CAND, K_COARSE);

GRID = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
              'idx_c', idx_c, 'N_CAND', N_CAND);

OPT = struct();
OPT.s0       = s0;
OPT.q        = q_scale;
OPT.eta_true = [omega_true, kappa_true];   % post-hoc CAPTURED/RANK only
OPT.npar     = 0;
OPT.batch    = 200;

%% ------------------------------------------------------------------------
%  5. Two trials: noise-free, then 10 dB
% -------------------------------------------------------------------------
fprintf('  -- generating eigenvectors --\n');

[U1, meta1] = wb_nf_gen_eigvecs(b0, p_true, 0, N_snap);

st = RandStream('mt19937ar', 'Seed', 20260806);
[U2, meta2] = wb_nf_gen_eigvecs(b0, p_true, N0, N_snap, st);

fprintf('    noise-free : unit-norm max err = %.3e\n', meta1.unit_norm_max_err);
fprintf('    10 dB      : gamma = %.4f   (S0-C seed 42: 183.1)\n', meta2.gamma);
fprintf('    10 dB      : measured/nominal noise power - 1 = %+.4e\n', ...
        meta2.noise_power_rel_err);
fprintf('    10 dB      : mean |s|^2 = %.6f  (must be ~1)\n', ...
        meta2.signal_power_meas);
fprintf('    10 dB      : eigengap ratio, min %.2f  median %.2f\n\n', ...
        min(meta2.eiggap_ratio), median(meta2.eiggap_ratio));

U = cat(3, U1, U2);

fprintf('  -- running estimator on a batch of 2 --\n');
t_est2 = tic;
[eta_hat, info] = wb_nf_music_est(U, W, Tw, al_ES, m_bar, GRID, OPT);
t_est2 = toc(t_est2);
fprintf('    elapsed %.2f s for 2 trials\n\n', t_est2);

%% ------------------------------------------------------------------------
%  6. Report
% -------------------------------------------------------------------------
% Rescaled K_s = 64 sigmas, P-CALC (spec v2 finding F-A1). Used only to
% express errors in sigma units. NOT manuscript values.
sig_om_64 = 1.092156e-05;
sig_ka_64 = 1.916140e-07;

lab = {'noise-free', 'SNR 10 dB'};
fprintf('  %-11s %14s %14s %13s %11s %6s %5s %5s %5s\n', ...
        'trial', 'd_omega/sigma', 'd_kappa/sigma', 'r_hat [m]', ...
        'Chat', 'iters', 'vrd', 'cert', 'capt');
for it = 1:2
    dom = (eta_hat(it,1) - omega_true)/sig_om_64;
    dka = (eta_hat(it,2) - kappa_true)/sig_ka_64;
    fprintf('  %-11s %14.3e %14.3e %13.9f %11.3e %6d %5s %5d %5d\n', ...
            lab{it}, dom, dka, info.r_hat(it), info.Chat_final(it), ...
            info.n_iter(it), info.verdict{it}, info.cert_pass(it), ...
            info.captured(it));
end
fprintf('\n');

% Predicted subspace-perturbation floor. The terminal cost of the matched
% estimator at the truth should sit at this value; it is the same f that
% drives the Section 12.1 Hessian-shrinkage factor a = 1 - 16f/15.
f_pred = (N_RF-1)*(meta2.gamma + 1)/(N_snap*meta2.gamma^2);
fprintf('  predicted floor f = (N_RF-1)(gamma+1)/(N_snap gamma^2) = %.6e\n', ...
        f_pred);
fprintf('  measured Chat at 10 dB                                = %.6e\n', ...
        info.Chat_final(2));
fprintf('  ratio measured/predicted                              = %.4f\n\n', ...
        info.Chat_final(2)/f_pred);

fprintf('  noise-free |r_hat/r_0 - 1|      = %.3e   (E3 G-E1 asks <= 1e-6)\n', ...
        abs(info.r_hat(1)/r_true - 1));
fprintf('  10 dB      |r_hat/r_0 - 1|      = %.3e\n', ...
        abs(info.r_hat(2)/r_true - 1));
fprintf('  stage2/stage3 cost mismatch max = %.3e   (must be ~0)\n', ...
        max(info.coarse_cost_mismatch));
fprintf('  RANK (stage-1 position of truth): %s\n', mat2str(info.rank(:).'));
fprintf('  lambda2:      %s\n', mat2str(info.lambda2(:).', 4));
fprintf('  ||g_s||_inf:  %s\n', mat2str(info.g_inf(:).', 4));
fprintf('  cond(H_s) max:%s\n', mat2str(info.cond_Hs_max(:).', 6));
fprintf('  terminal step [mainlobes]: %s\n', mat2str(info.step_ml(:).', 4));
fprintf('  accepted-step fraction:    %s\n', mat2str(info.acc_frac(:).', 4));
fprintf('  certificate deltas (4 per trial):\n');
disp(info.cert_delta);

%% ------------------------------------------------------------------------
%  7. Mismatched-model probe (alpha_model = 1), R4-8 paired design
% -------------------------------------------------------------------------
% The data is the SAME 10 dB realisation; only the model manifold changes.
% All subcarriers then share one manifold, so the coarse build collapses to
% a single subcarrier while the reduction still runs K_COARSE and K_s terms.
fprintf('\n  -- mismatched-model probe: alpha_model = 1 --\n');
al_mis = ones(Ks_ES, 1);
t_mis = tic;
[eta_mis, info_mis] = wb_nf_music_est(U2, W, Tw, al_mis, m_bar, GRID, OPT);
t_mis = toc(t_mis);
fprintf('    elapsed %.2f s for 1 trial (single unique alpha)\n', t_mis);
fprintf('    d_omega/sigma = %+.4e   d_kappa/sigma = %+.4e\n', ...
        (eta_mis(1) - omega_true)/sig_om_64, ...
        (eta_mis(2) - kappa_true)/sig_ka_64);
fprintf('    r_hat = %.9f m   |r_hat/r_0 - 1| = %.3e\n', ...
        info_mis.r_hat(1), abs(info_mis.r_hat(1)/r_true - 1));
fprintf('    Chat = %.6e   iters = %d   verdict = %s   cert = %d   capt = %d\n', ...
        info_mis.Chat_final(1), info_mis.n_iter(1), info_mis.verdict{1}, ...
        info_mis.cert_pass(1), info_mis.captured(1));
fprintf('    NOTE: a displaced estimate here is the EXPECTED behaviour and\n');
fprintf('          is what R4-8 measures. Only execution is being checked.\n');

%% ------------------------------------------------------------------------
%  8. Chunking and parfor determinism, plus per-trial cost
% -------------------------------------------------------------------------
fprintf('\n  -- chunking / parfor determinism probe, %d trials --\n', N_PROBE);
stp = RandStream('mt19937ar', 'Seed', 20260807);
Up  = zeros(N_RF, Ks_ES, N_PROBE);
for it = 1:N_PROBE
    Up(:,:,it) = wb_nf_gen_eigvecs(b0, p_true, N0, N_snap, stp);
end

OPTa = OPT;  OPTa.batch = 8;    OPTa.npar = N_PAR_PROBE;   % 3 chunks
OPTb = OPT;  OPTb.batch = 200;  OPTb.npar = 0;             % 1 chunk, serial

t_a = tic;
eta_a = wb_nf_music_est(Up, W, Tw, al_ES, m_bar, GRID, OPTa);
t_a = toc(t_a);

t_b = tic;
[eta_b, info_b] = wb_nf_music_est(Up, W, Tw, al_ES, m_bar, GRID, OPTb);
t_b = toc(t_b);

d_ab = max(abs(eta_a(:) - eta_b(:)));
fprintf('    batch=8,   npar=%d : %.2f s\n', N_PAR_PROBE, t_a);
fprintf('    batch=200, npar=0 : %.2f s\n', t_b);
fprintf('    max |eta_a - eta_b| = %.3e   (must be exactly 0)\n', d_ab);
assert(d_ab == 0, 'chunking or parfor changed the result');

t_marg = (t_b - t_est2)/(N_PROBE - 2);
fprintf('    trial-independent cost  ~ %.2f s per batch\n', ...
        max(t_b - t_marg*N_PROBE, 0));
fprintf('    marginal cost per trial ~ %.3f s\n', t_marg);
fprintf('    => projected 200-trial cell ~ %.1f s serial\n', ...
        max(t_b - t_marg*N_PROBE, 0) + 200*t_marg);
fprintf('    captured %d/%d   verdicts: %s\n', sum(info_b.captured), ...
        N_PROBE, strjoin(unique(info_b.verdict).', ', '));
fprintf('    iters: min %d median %g max %d\n', min(info_b.n_iter), ...
        median(info_b.n_iter), max(info_b.n_iter));
fprintf('    RANK: max %g   cond(H_s) max %.4f\n', max(info_b.rank), ...
        max(info_b.cond_Hs_max));

%% ------------------------------------------------------------------------
%  9. CSV
% -------------------------------------------------------------------------
lab3 = [lab, {'mismatched'}];
EH   = [eta_hat; eta_mis];
RH   = [info.r_hat;        info_mis.r_hat];
TH   = [info.theta_hat_deg; info_mis.theta_hat_deg];
CC   = [info.Chat_coarse;  info_mis.Chat_coarse];
CF   = [info.Chat_final;   info_mis.Chat_final];
NI   = [info.n_iter;       info_mis.n_iter];
L2   = [info.lambda2;      info_mis.lambda2];
GI   = [info.g_inf;        info_mis.g_inf];
CH   = [info.cond_Hs_max;  info_mis.cond_Hs_max];
SM   = [info.step_ml;      info_mis.step_ml];
AF   = [info.acc_frac;     info_mis.acc_frac];
CP   = [info.cert_pass;    info_mis.cert_pass];
CA   = [info.captured;     info_mis.captured];
RK   = [info.rank;         info_mis.rank];
BD   = [info.boundary;     info_mis.boundary];
IL   = [info.illcond;      info_mis.illcond];
NS   = [info.nonstationary; info_mis.nonstationary];

T = table((1:3).', lab3.', EH(:,1), EH(:,2), RH, TH, CC, CF, NI, L2, GI, ...
          CH, SM, AF, CP, CA, RK, BD, IL, NS, ...
          'VariableNames', {'trial','case','omega_hat','kappa_hat', ...
          'r_hat_m','theta_hat_deg','Chat_coarse','Chat_final','n_iter', ...
          'lambda2','g_inf','cond_Hs_max','step_ml','acc_frac','cert_pass', ...
          'captured','rank','boundary','illcond','nonstationary'});
writetable(T, 'ctA1_e2_smoke_v2.csv');

Tp = table((1:N_PROBE).', eta_b(:,1), eta_b(:,2), info_b.r_hat, ...
           info_b.Chat_final, info_b.n_iter, info_b.lambda2, ...
           info_b.cond_Hs_max, info_b.cert_pass, info_b.captured, ...
           info_b.rank, info_b.verdict, ...
           'VariableNames', {'trial','omega_hat','kappa_hat','r_hat_m', ...
           'Chat_final','n_iter','lambda2','cond_Hs_max','cert_pass', ...
           'captured','rank','verdict'});
writetable(Tp, 'ctA1_e2_smoke_v2_probe.csv');

fprintf('\n  -> ctA1_e2_smoke_v2.csv and ctA1_e2_smoke_v2_probe.csv written\n');
fprintf('  Total elapsed: %.1f s\n', toc(t_all));
fprintf('=============================================================\n');

diary off;

%% ========================================================================
%  LOCAL FUNCTIONS -- VERBATIM from stageD_ctg_o2_o3_s0c.m
% =========================================================================

function [al_sub, Ks] = loc_subcarrier_grid_Ks(B_val, fc, Delta_f, Ks_target)
% Estimator grid: same physical band, Ks_target retained subcarriers,
% endpoints included. Register decision D2 fixes Ks_target = 64.
    K_val = max(1, round(B_val / Delta_f));
    Ks    = min(Ks_target, K_val);
    k_v   = (0:K_val-1).';
    f_v   = fc + (k_v - (K_val-1)/2) * Delta_f;
    al_v  = f_v / fc;
    idx_s = round(linspace(1, K_val, Ks));
    al_sub = al_v(idx_s);
end

function [Gw, Tw] = loc_whiten(W)
% G_W = W^H W = L L^H,  T_W = L^{-1} by triangular solve (never inv()).
    Gw = W'*W;
    Gw = (Gw + Gw')/2;
    L  = chol(Gw, 'lower');
    Tw = L \ eye(size(L,1));
end

function b = loc_bvec(W, Tw, al_sub, m_bar, mb2, omega, kappa)
% Whitened compressed steering vectors, N_RF x K_s.
    al_sub = al_sub(:);
    Ks = numel(al_sub);
    b  = zeros(size(W,2), Ks);
    for k = 1:Ks
        a = exp(1j*al_sub(k)*omega*m_bar - 1j*al_sub(k)*kappa*mb2);
        b(:,k) = Tw * (W' * a);
    end
end
