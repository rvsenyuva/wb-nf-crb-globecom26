% =========================================================================
% ctA2_sweep.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-03 (CT-A2): THE PRODUCTION
% MONTE CARLO SWEEP. Produces every number that reaches the CT-A figure.
%
% Paper #1571275672, accepted at IEEE GLOBECOM 2026. CT-A is 0.80 col,
% requested by name by three reviewers (R3-1, R4-7, partially R4-8).
%
% CLAIM DISCIPLINE, BINDING (R3-1). Incoherent MUSIC is not statistically
% efficient here and a finite-sample gap is EXPECTED.
%   PERMITTED : the bound has the correct scale and SNR dependence and is
%               not vacuous.
%   FORBIDDEN : attainment, efficiency, tightness.
% Nothing in this script gates on the gap. The gap is measured and
% reported; the estimator is never tuned to it. No CRB value enters the
% estimator at any point.
%
% -------------------------------------------------------------------------
% CONFIGURATION -- frozen by the Stage 0 pre-flight (PF-1, PF-1c, PF-1d,
% PF-1e) and the second-opinion consultation of 2026-08-07
% -------------------------------------------------------------------------
%   SNR grid    {-20, -17.5, -15, -10, -5, 0, 5, 10} dB. The -17.5 dB point
%               was added on the consultation's recommendation: capture is
%               1.0000 at -15 dB and 0.5100 at -20 dB, so the seven-point
%               grid could only bracket the operational transition to 5 dB.
%               Spec v2 Sec. 12.3 makes measuring that transition this
%               task's responsibility. GRID FROZEN; no further points.
%   K_COARSE=8  RETAINED. The E4 closure ties the production K_COARSE to the
%               validated configuration and requires the two-cell Monte
%               Carlo to be rerun if it changes; T-02 is closed. The
%               baseline is also the conservative direction, since a weaker
%               estimator widens the gap.
%   N_CAND=200  RETAINED, same reason.
%   maxit=400   RAISED from 50, uniformly across all SNR and both
%               processors. PF-1d evidence: convergence 56 -> 96 percent,
%               MEDIAN 200->400 displacement exactly zero, p95 below 2e-03
%               mainlobes, gross classification BIT-IDENTICAL per trial,
%               cost +8 percent at the worst cell and nil above threshold.
%               A uniform compute budget is not tuning under R3-1;
%               per-point adjustment WOULD be and is excluded.
%   tangent     MUST be true for every number that reaches the figure.
%
% -------------------------------------------------------------------------
% PAIRING -- R4-8's requirement, satisfied by construction
% -------------------------------------------------------------------------
% ONE eigenvector stack is generated per SNR point and processed TWICE:
% matched (alpha_model = al_ES) and narrowband-mismatched (alpha_model = 1).
% The estimator's input is the sample eigenvectors, not an RNG seed (spec
% v2 Sec. 9.2 item 2), so the two processors see the identical realisation
% and the variance of their difference is sharply reduced.
%
% -------------------------------------------------------------------------
% PRECISION GATE (PF-2, LOCKED) -- replaces the withdrawn 400/600 agreement
% -------------------------------------------------------------------------
%   PASS if the 95 percent bootstrap half-width on the JOINT GAP is at most
%   0.5 dB at every sweep point on both curves.
% Branch: add 400 trials AT THAT POINT ONLY with an independent stream, and
% pool. Ladder 600 -> 1000 -> 1400, then stop and report the achieved
% precision. The stopping rule is on PRECISION and never on the VALUE, so
% it cannot bias the result.
%
% EXPECTED FAILURE AT THE TWO THRESHOLD POINTS, stated before the run so it
% is not mistaken for a defect. PF-2's 1/sqrt(n) calibration assumes
% e'C^-1 e is approximately chi-square with two degrees of freedom, which
% holds above threshold. At -20 dB the matched gross-error rate is 0.41 and
% the statistic is outlier-dominated: one box-truncated trial contributes of
% order (100 m / 0.044 m)^2. No achievable N_MC brings the half-width to
% 0.5 dB there. The ladder is run unmodified anyway, at a cost of roughly
% eight minutes, because making the gate conditional on the gross rate
% would make a stopping rule read the value -- precisely what PF-2 exists
% to prevent. The closure states the achieved precision.
%
% -------------------------------------------------------------------------
% REPORTING RULES, BINDING
% -------------------------------------------------------------------------
%   * EVERY trial enters the primary MSE (spec v2 Sec. 8.3). Gross,
%     boundary, ill-conditioning and nonstationary rates are reported
%     separately at every point. No conditional RMSE is computed here.
%   * MAXIT is NONSTATIONARY by the definition in the stopping rule.
%     Neither a small Newton decrement nor a passing model-free certificate
%     overrides that. The estimator must NEVER be described as having
%     converged in all trials.
%   * The joint statistic mean e' C^-1 e is exported at every point. It is
%     invariant to the coordinate rotation that makes either marginal look
%     high or low, and it is the quantity CT-A leads with when answering
%     R3-1. It is NOT plotted; 0.80 col will not take a second panel.
%   * OPEN-MARKER FLAG, pre-specified: a point is flagged threshold-region
%     for a given processor when THAT PROCESSOR's capture rate is below
%     0.99. Per-processor, so the mismatched curve may open earlier than
%     matched -- which is the visual form of the robustness result.
%
% Depends on (ALL FROZEN, none modified): ctA1_locals.m,
%   wb_nf_gen_eigvecs.m, wb_nf_music_est.m, wb_nf_music_grad.m.
%
% Outputs, REWRITTEN AFTER EVERY SWEEP POINT so a fault preserves the rest:
%   ctA2_sweep_console.txt   diary
%   ctA2_sweep_summary.csv   one row per (SNR point, processor)
%   ctA2_sweep_trials.csv    per-trial record, WIDE
%
% The per-trial file is deliberately WIDE, including estimates and errors.
% The E4-b narrowness was health-probe discipline; the E4 provenance lesson
% applies here instead -- a diagnostic conceived after the run must cost
% seconds of post-processing, not a rerun.
%
% MATLAB R2025b, 6 workers. Base MATLAB only (no Statistics Toolbox: the
% confidence intervals are nonparametric bootstraps). 7-bit ASCII.
% Provenance class P-RUN.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA2_sweep_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A2 -- PRODUCTION MONTE CARLO SWEEP\n');
fprintf('=====================================================================\n\n');

t_all = tic;
L  = ctA1_locals();
KV = {};      % summary rows (cell matrix, assembled at the end)
RW = {};      % per-trial tables

%% ========================================================================
%  SETUP -- bit-identical to E3, E4 and the pre-flight
% =========================================================================
fc = 28e9;  c0 = 3e8;  lam_c = c0/fc;  d_ant = lam_c/2;
M  = 256;   N_RF = 16;  Delta_f = 120e3;  N_snap = 64;
p_true = 1;

q_scale = 2*pi*d_ant/lam_c;
s0      = pi*d_ant^2/lam_c;
m_bar   = ((0:M-1) - (M-1)/2).';
mb2     = m_bar.^2;

theta_b = 40*pi/180;
r_b     = 5;
c_chirp = s0*sin(theta_b)^2;
omega_b = q_scale*cos(theta_b);
kappa_b = c_chirp/r_b;

B_WB = 400e6;
[al_ES, Ks] = L.subcarrier_grid_Ks(B_WB, fc, Delta_f, 64);

% W is the FIRST random call. Combiner bit-identical to every prior block.
rng(42, 'twister');
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));
[Gw, Tw] = L.whiten(W);                                        %#ok<ASGLU>

% Production grid, spec v2 Sec. 4
K_COARSE = 8;   N_CAND = 200;
om_grid  = linspace(-pi, pi, 1536).';  om_grid = om_grid(2:end-1);
ka_max   = c_chirp/0.5;   ka_min = c_chirp/200;
ka_grid  = linspace(ka_min, ka_max, 288).';
GRID     = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
                  'idx_c', round(linspace(1, Ks, K_COARSE)), 'N_CAND', N_CAND);

% Range partials, BOTH NEGATIVE (KB-P1). Angle partial: theta = acos(omega/q)
% depends on omega ALONE, so the single-coordinate map IS the full-Jacobian
% bound for theta.
g_om_b    = 2*r_b*cot(theta_b)/(-q_scale*sin(theta_b));
g_ka_b    = -r_b/kappa_b;
g_th_b    = -1/(q_scale*sin(theta_b));
ml_om     = 2*pi/M;
ml_th_deg = ml_om*abs(g_th_b)*180/pi;

SNR_LIST = [-20 -17.5 -15 -10 -5 0 5 10];      % FROZEN
NMC_LADDER = [600 1000 1400];                  % PF-2, locked
HALFWIDTH_TARGET = 0.5;                        % dB, on the joint gap
NBOOT = 2000;
MAXIT = 400;

PROC = {'matched', 'mismatched'};

OPT0 = struct('s0', s0, 'q', q_scale, 'npar', 6, ...
              'batch', NMC_LADDER(end), 'assert_internal', true, ...
              'tangent', true, 'eta_true', [omega_b kappa_b], ...
              'tol_dec', 2e-12, 'tol_ml', 1e-9, 'maxit', MAXIT);
assert(OPT0.tangent, 'OPT.tangent must be true for every number in the figure');
assert(OPT0.maxit == MAXIT, 'maxit must be the uniform production budget');

fprintf('Configuration\n');
fprintf('  M = %d, N_RF = %d, K_s = %d, N_snap = %d, B = %.0f MHz\n', ...
        M, N_RF, Ks, N_snap, B_WB/1e6);
fprintf('  truth: theta_0 = %.1f deg, r_0 = %.1f m\n', theta_b*180/pi, r_b);
fprintf('  grid : %d x %d, K_COARSE = %d, N_CAND = %d, maxit = %d\n', ...
        numel(om_grid), numel(ka_grid), K_COARSE, N_CAND, MAXIT);
fprintf('  SNR  : '); fprintf('%g ', SNR_LIST); fprintf('dB (FROZEN, 8 points)\n');
fprintf('  N_MC : ladder %d -> %d -> %d on a %.1f dB joint-gap half-width\n\n', ...
        NMC_LADDER(1), NMC_LADDER(2), NMC_LADDER(3), HALFWIDTH_TARGET);

%% ========================================================================
%  HARNESS REGRESSION [BLOCKING] -- evaluated before any data exists
% =========================================================================
% A drifted harness must not be allowed to produce numbers that look
% publishable. Anchors are the E3 P-RUN values at r = 5 m, SNR = +10 dB.
fprintf('--- Harness regression [BLOCKING] --------------------------------\n');
N0_ref = p_true/10^(10/10);
Cref   = loc_crb(L, omega_b, kappa_b, p_true, N0_ref, al_ES, m_bar, W, ...
                 N_snap, q_scale, g_om_b, g_ka_b, g_th_b);
b_ref   = L.bvec(W, Tw, al_ES, m_bar, mb2, omega_b, kappa_b);
gamma_r = p_true*mean(sum(abs(b_ref).^2, 1))/N0_ref;

A_sig_om = 1.091125e-05;   A_sig_ka = 1.915020e-07;
A_sqrtVr = 1.378920e-03;   A25      = 4.87771815003594e-04;
d_FA1 = 10*log10(Cref.V_r/(8*A25^2));

r1 = loc_rel(Cref.sigma_omega, A_sig_om);
r2 = loc_rel(Cref.sigma_kappa, A_sig_ka);
r3 = loc_rel(Cref.sqrt_Vr,     A_sqrtVr);
fprintf('  sigma_omega  %.6e  (E3 %.6e, rel %.2e)\n', Cref.sigma_omega, A_sig_om, r1);
fprintf('  sigma_kappa  %.6e  (E3 %.6e, rel %.2e)\n', Cref.sigma_kappa, A_sig_ka, r2);
fprintf('  sqrt(V_r)    %.6e  (E3 %.6e, rel %.2e)\n', Cref.sqrt_Vr,     A_sqrtVr, r3);
fprintf('  sigma_theta  %.6e deg\n', Cref.sigma_theta_deg);
fprintf('  F-A1         %+.5f dB (must be within 0.01)\n', d_FA1);
fprintf('  gamma(+10)   %.4f (expect 183.1409)\n', gamma_r);

harness_ok = (r1 <= 1e-6) && (r2 <= 1e-6) && (r3 <= 1e-6) && ...
             (abs(d_FA1) <= 0.01) && (loc_rel(gamma_r, 183.1409) <= 1e-3);
fprintf('  harness: %s\n\n', loc_vs(harness_ok));
if ~harness_ok
    fprintf('  BRANCH: harness regression failed. NO sweep data generated. STOP.\n');
    diary off; return;
end

%% ========================================================================
%  SWEEP
% =========================================================================
try

for ip_snr = 1:numel(SNR_LIST)
    SNR = SNR_LIST(ip_snr);
    N0  = p_true/10^(SNR/10);
    t_pt = tic;

    fprintf('=================================================================\n');
    fprintf('  SNR = %+.1f dB   (point %d of %d)\n', SNR, ip_snr, numel(SNR_LIST));
    fprintf('=================================================================\n');

    % ---- Comparator bounds, RECOMPUTED IN-SCRIPT (spec v2 Sec. 1) ------
    % No stored CRB value is used anywhere, at any point.
    C = loc_crb(L, omega_b, kappa_b, p_true, N0, al_ES, m_bar, W, ...
                N_snap, q_scale, g_om_b, g_ka_b, g_th_b);
    gam = p_true*mean(sum(abs(b_ref).^2, 1))/N0;
    fprintf('  gamma %.4f   sqrt(CRB_r) %.6e m   sigma_theta %.6e deg\n', ...
            gam, C.sqrt_Vr, C.sigma_theta_deg);

    % ---- Ladder -------------------------------------------------------
    R = {[], []};                 % per-processor accumulated results
    n_have = 0;
    for il = 1:numel(NMC_LADDER)
        n_new = NMC_LADDER(il) - n_have;

        % Independent stream per ladder rung. Point seeds are spaced by 10
        % so no rung of any point collides with any other, or with the
        % pre-flight stack (seed 20260901).
        stn = RandStream('mt19937ar', 'Seed', 20261000 + 10*ip_snr + (il-1));
        Unew = zeros(N_RF, Ks, n_new);
        for it = 1:n_new
            Unew(:,:,it) = wb_nf_gen_eigvecs(b_ref, p_true, N0, N_snap, stn);
        end
        % Each rung is estimated on its OWN trials and the per-trial records
        % are pooled. This is exact: trials are independent and the
        % estimator is deterministic per trial, so a trial's result does not
        % depend on which batch it was processed in. Only the trial-
        % independent coarse manifold build is repeated.
        n_have = NMC_LADDER(il);

        O = OPT0;  O.batch = n_have;
        for ipr = 1:2
            if ipr == 1; amod = al_ES; else; amod = 1; end
            t_r = tic;
            [eta, info] = wb_nf_music_est(Unew, W, Tw, amod, m_bar, GRID, O);
            R{ipr} = loc_cat(R{ipr}, loc_pack(eta, info));
            fprintf('  [%s] +%d trials in %.1f s (%.3f s/trial), total %d\n', ...
                    PROC{ipr}, n_new, toc(t_r), toc(t_r)/n_new, n_have);
        end

        % ---- Statistics and the PF-2 precision gate --------------------
        % ONE shared bootstrap resample index per point, applied to BOTH
        % processors, so any later paired difference uses the same draws
        % (R4-8: resample whole paired trials, never the two estimators
        % independently).
        stb = RandStream('mt19937ar', 'Seed', 70000 + ip_snr);
        ix  = randi(stb, n_have, n_have, NBOOT);

        S = cell(1,2);
        for ipr = 1:2
            S{ipr} = loc_stats(R{ipr}, C, omega_b, kappa_b, r_b, theta_b, ...
                               ml_th_deg, ix, L);
        end
        hw = max(S{1}.joint_hw_dB, S{2}.joint_hw_dB);
        fprintf('  joint-gap 95%% half-width: matched %.4f dB, mismatched %.4f dB', ...
                S{1}.joint_hw_dB, S{2}.joint_hw_dB);
        if hw <= HALFWIDTH_TARGET
            fprintf('   -> PASS\n');
            break;
        elseif il < numel(NMC_LADDER)
            fprintf('   -> above %.1f dB, escalating to %d\n', ...
                    HALFWIDTH_TARGET, NMC_LADDER(il+1));
        else
            fprintf('   -> above %.1f dB at the top of the ladder.\n', HALFWIDTH_TARGET);
            fprintf('  The achieved precision is reported as measured. Below the\n');
            fprintf('  operational transition the joint statistic is outlier-\n');
            fprintf('  dominated, so its 1/sqrt(n) calibration does not hold and\n');
            fprintf('  no achievable N_MC would reach the target. This is a\n');
            fprintf('  property of the regime, not a defect.\n');
        end
    end

    % ---- Report -------------------------------------------------------
    for ipr = 1:2
        loc_report(PROC{ipr}, S{ipr}, C, n_have, HALFWIDTH_TARGET);
        KV = loc_row(KV, SNR, PROC{ipr}, S{ipr}, C, gam, n_have, ...
                     K_COARSE, N_CAND, MAXIT, HALFWIDTH_TARGET);
        RW{end+1} = loc_trials(R{ipr}, S{ipr}, SNR, PROC{ipr}, n_have); %#ok<SAGROW>
    end

    loc_flush(RW, KV);
    fprintf('  point complete in %.1f s\n\n', toc(t_pt));
end

catch ME
    fprintf('\n*** SWEEP FAULTED: %s\n', ME.message);
    fprintf('*** Completed points have been written to CSV and are usable.\n');
    loc_flush(RW, KV);
    diary off;
    rethrow(ME);
end

%% ========================================================================
%  CLOSE
% =========================================================================
loc_flush(RW, KV);
fprintf('=====================================================================\n');
fprintf('CSV written: ctA2_sweep_summary.csv, ctA2_sweep_trials.csv\n');
fprintf('Total runtime %.1f s (%.1f min).\n', toc(t_all), toc(t_all)/60);
fprintf('\nREMINDERS FOR THE PROSE SESSION, not conclusions:\n');
fprintf('  * Lead with the joint statistic. It is invariant to the rotation\n');
fprintf('    that makes either marginal look high or low.\n');
fprintf('  * Permitted: correct scale and SNR dependence, not vacuous.\n');
fprintf('    Forbidden: attainment, efficiency, tightness.\n');
fprintf('  * Do not describe the estimator as converged in all trials.\n');
fprintf('  * -15 dB is a COST-SEPARATION threshold and must never be\n');
fprintf('    presented as an estimator threshold (spec v2 Sec. 12.3).\n');
fprintf('=====================================================================\n');
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function C = loc_crb(L, om0, ka0, p, N0, al, m_bar, W, N_snap, q, g_om, g_ka, g_th)
% Comparator bounds, recomputed in-script. No stored CRB value is used.
J  = L.fim_wb(om0, ka0, p, N0, al, 1, 1, m_bar, W, N_snap, 0);
Cr = L.Cinv_raw(J, diag([q, ka0, p, N0]));
C  = struct();
C.sigma_omega     = sqrt(Cr(1,1));
C.sigma_kappa     = sqrt(Cr(2,2));
C.sigma_theta_deg = abs(g_th)*(180/pi)*sqrt(Cr(1,1));
C.C2              = Cr(1:2,1:2);      % 2x2 block for the joint statistic
C.V_r             = L.Vr_full(J, g_om, g_ka, q, ka0, p, N0);
C.sqrt_Vr         = sqrt(C.V_r);
C.rho             = Cr(1,2)/sqrt(Cr(1,1)*Cr(2,2));
end

function P = loc_pack(eta, info)
% Fields are assigned INDIVIDUALLY, never through the struct() constructor.
% struct('f', c) with a cell-valued c builds a STRUCT ARRAY of size(c)
% rather than a scalar struct holding the cell -- which would silently
% shred stop_reason and verdict into 600 one-element structs.
P = struct();
P.eta           = eta;
P.r_hat         = info.r_hat;
P.theta_hat_deg = info.theta_hat_deg;
P.n_iter        = info.n_iter;
P.lambda2       = info.lambda2;
P.g_inf         = info.g_inf;
P.cond_min      = info.cond_Hs_min;
P.cond_max      = info.cond_Hs_max;
P.step_ml       = info.step_ml;
P.acc_frac      = info.acc_frac;
P.cert_pass     = info.cert_pass;
P.boundary      = info.boundary;
P.illcond       = info.illcond;
P.nonstationary = info.nonstationary;
P.captured      = info.captured;
P.rank          = info.rank;
P.Chat_coarse   = info.Chat_coarse;
P.Chat_final    = info.Chat_final;
P.stop_reason   = info.stop_reason;      % n x 1 cell, assigned directly
P.verdict       = info.verdict;          % n x 1 cell, assigned directly
end

function A = loc_cat(A, B)
if isempty(A); A = B; return; end
f = fieldnames(B);
for i = 1:numel(f)
    A.(f{i}) = [A.(f{i}); B.(f{i})];
end
end

function S = loc_stats(R, C, om0, ka0, r0, th0, ml_th_deg, ix, L)
% All statistics for one processor at one sweep point. NOTHING here tunes
% anything: the gap is measured, never gated.
n = numel(R.r_hat);
S = struct();

e_om = R.eta(:,1) - om0;
e_ka = R.eta(:,2) - ka0;
e_r  = R.r_hat - r0;
e_th = R.theta_hat_deg - th0*180/pi;
S.e_om = e_om;  S.e_ka = e_ka;  S.e_r = e_r;  S.e_th = e_th;

% Gross-error flag, declared in spec v2 Sec. 8.3 before any result was seen.
S.gross = (abs(e_th) > ml_th_deg/2) | (R.r_hat < r0/2) | (R.r_hat > 2*r0);

S.RMSE_omega = sqrt(mean(e_om.^2));
S.RMSE_kappa = sqrt(mean(e_ka.^2));
S.RMSE_r     = sqrt(mean(e_r.^2));
S.RMSE_theta = sqrt(mean(e_th.^2));

% ---- Marginal gaps, 10 log10(MSE/CRB) = 20 log10(RMSE/sqrt(CRB)) -------
[S.gap_omega, S.ci_omega] = loc_gap(e_om, C.sigma_omega^2,     ix, L);
[S.gap_kappa, S.ci_kappa] = loc_gap(e_ka, C.sigma_kappa^2,     ix, L);
[S.gap_theta, S.ci_theta] = loc_gap(e_th, C.sigma_theta_deg^2, ix, L);
[S.gap_r,     S.ci_r]     = loc_gap(e_r,  C.V_r,               ix, L);

% ---- RMSE error bars for the figure ------------------------------------
S.ci_RMSE_r = loc_ci_rmse(e_r, ix, L);

% ---- Joint statistic. Expectation exactly 2 for an efficient unbiased
% estimator in two parameters; invariant to the coordinate rotation that
% makes either marginal look high or low.
Ev = [e_om e_ka];
qf = sum((Ev/C.C2).*Ev, 2);       % X/C2 = X*inv(C2), without forming inv
S.joint_mean = mean(qf);
S.joint_gap  = 10*log10(S.joint_mean/2);
qb = mean(reshape(qf(ix), n, size(ix,2)), 1);
gb = 10*log10(qb/2);
S.joint_ci   = [L.prctile(gb, 2.5), L.prctile(gb, 97.5)];
S.joint_hw_dB = (S.joint_ci(2) - S.joint_ci(1))/2;

% ---- Health, taxonomy, detection ---------------------------------------
S.capture       = mean(R.captured);
S.cert_pass     = mean(R.cert_pass);
S.nonstat_rate  = mean(R.nonstationary);
S.boundary_rate = mean(R.boundary);
S.illcond_rate  = mean(R.illcond);
S.gross_rate    = mean(S.gross);
S.n_iter_med    = median(R.n_iter);
S.n_iter_p95    = L.prctile(R.n_iter, 95);
S.n_iter_max    = max(R.n_iter);
S.n_CONVERGED   = sum(strcmp(R.stop_reason, 'CONVERGED'));
S.n_MAXIT       = sum(strcmp(R.stop_reason, 'MAXIT'));
S.n_STALL       = sum(strcmp(R.stop_reason, 'STALL'));
S.n_OK          = sum(strcmp(R.verdict, 'OK'));
S.n_v_MAXIT     = sum(strcmp(R.verdict, 'MAXIT'));
S.n_v_BOUNDARY  = sum(strcmp(R.verdict, 'BOUNDARY'));
S.n_v_STALL     = sum(strcmp(R.verdict, 'STALL'));
S.n_v_ILLCOND   = sum(strcmp(R.verdict, 'ILLCOND'));
S.cond_max      = max(R.cond_max);

rk = R.rank(R.captured);
if isempty(rk)
    S.rank_p50 = NaN; S.rank_p95 = NaN; S.rank_p99 = NaN; S.rank_max = NaN;
else
    S.rank_p50 = median(rk);        S.rank_p95 = L.prctile(rk, 95);
    S.rank_p99 = L.prctile(rk, 99); S.rank_max = max(rk);
end

% Pre-specified open-marker flag: threshold-region for THIS processor.
S.open_marker = double(S.capture < 0.99);
S.N_MC = n;
end

function [g, ci] = loc_gap(err, CRB, ix, L)
e2 = err(:).^2;
g  = 10*log10(mean(e2)/CRB);
gb = 10*log10(mean(reshape(e2(ix), size(ix,1), size(ix,2)), 1)/CRB);
ci = [L.prctile(gb, 2.5), L.prctile(gb, 97.5)];
end

function ci = loc_ci_rmse(err, ix, L)
e2 = err(:).^2;
rb = sqrt(mean(reshape(e2(ix), size(ix,1), size(ix,2)), 1));
ci = [L.prctile(rb, 2.5), L.prctile(rb, 97.5)];
end

function loc_report(tag, S, C, n, hwt)
fprintf('  --- %s (N_MC = %d) ---\n', tag, n);
fprintf('    %-8s %14s %14s %9s %10s %20s\n', 'param', 'RMSE', 'sqrt(CRB)', ...
        'ratio', 'gap [dB]', '95% CI [dB]');
loc_prow('omega', S.RMSE_omega, C.sigma_omega,     S.gap_omega, S.ci_omega);
loc_prow('kappa', S.RMSE_kappa, C.sigma_kappa,     S.gap_kappa, S.ci_kappa);
loc_prow('theta', S.RMSE_theta, C.sigma_theta_deg, S.gap_theta, S.ci_theta);
loc_prow('r [m]', S.RMSE_r,     C.sqrt_Vr,         S.gap_r,     S.ci_r);
fprintf('    joint  mean e''C^-1 e = %.6f (expect 2), gap %+.4f dB, ', ...
        S.joint_mean, S.joint_gap);
fprintf('CI [%+.3f, %+.3f], half-width %.4f %s\n', S.joint_ci(1), S.joint_ci(2), ...
        S.joint_hw_dB, loc_vs(S.joint_hw_dB <= hwt));
fprintf('    capture %.4f', S.capture);
if ~isnan(S.rank_p50)
    fprintf('  RANK p50 %.1f, p99 %.1f, max %d', S.rank_p50, S.rank_p99, S.rank_max);
end
fprintf('   [open marker: %s]\n', loc_yn(S.open_marker == 1));
fprintf('    stop_reason CONVERGED %d, MAXIT %d, STALL %d   nonstationary %.4f\n', ...
        S.n_CONVERGED, S.n_MAXIT, S.n_STALL, S.nonstat_rate);
fprintf('    verdicts OK %d, MAXIT %d, BOUNDARY %d, STALL %d, ILLCOND %d\n', ...
        S.n_OK, S.n_v_MAXIT, S.n_v_BOUNDARY, S.n_v_STALL, S.n_v_ILLCOND);
fprintf('    cert_pass %.4f, boundary %.4f, illcond %.4f, GROSS %.4f\n', ...
        S.cert_pass, S.boundary_rate, S.illcond_rate, S.gross_rate);
fprintf('    n_iter med %.1f, p95 %.1f, max %d   cond(H_s) max %.4g\n', ...
        S.n_iter_med, S.n_iter_p95, S.n_iter_max, S.cond_max);
end

function loc_prow(name, rm, sq, gp, ci)
fprintf('    %-8s %14.6e %14.6e %9.4f %+10.3f   [%+.3f, %+.3f]\n', ...
        name, rm, sq, rm/sq, gp, ci(1), ci(2));
end

function KV = loc_row(KV, SNR, proc, S, C, gam, n, KC, NC, mx, hwt)
KV(end+1,:) = {SNR, proc, n, gam, KC, NC, mx, ...
    C.sigma_omega, C.sigma_kappa, C.sigma_theta_deg, C.sqrt_Vr, C.rho, ...
    S.RMSE_omega, S.RMSE_kappa, S.RMSE_theta, S.RMSE_r, ...
    S.ci_RMSE_r(1), S.ci_RMSE_r(2), ...
    S.gap_omega, S.ci_omega(1), S.ci_omega(2), ...
    S.gap_kappa, S.ci_kappa(1), S.ci_kappa(2), ...
    S.gap_theta, S.ci_theta(1), S.ci_theta(2), ...
    S.gap_r, S.ci_r(1), S.ci_r(2), ...
    S.joint_mean, S.joint_gap, S.joint_ci(1), S.joint_ci(2), S.joint_hw_dB, ...
    double(S.joint_hw_dB <= hwt), ...
    S.capture, S.rank_p50, S.rank_p95, S.rank_p99, S.rank_max, ...
    S.n_CONVERGED, S.n_MAXIT, S.n_STALL, ...
    S.n_OK, S.n_v_MAXIT, S.n_v_BOUNDARY, S.n_v_STALL, S.n_v_ILLCOND, ...
    S.cert_pass, S.nonstat_rate, S.boundary_rate, S.illcond_rate, S.gross_rate, ...
    S.n_iter_med, S.n_iter_p95, S.n_iter_max, S.cond_max, S.open_marker};
end

function T = loc_trials(R, S, SNR, proc, n)
% WIDE per-trial record. A diagnostic conceived after the run must cost
% seconds of post-processing, not a rerun (E4 provenance lesson).
T = table(repmat(SNR, n, 1), repmat({proc}, n, 1), (1:n).', ...
    R.eta(:,1), R.eta(:,2), R.r_hat, R.theta_hat_deg, ...
    S.e_om, S.e_ka, S.e_r, S.e_th, ...
    R.Chat_coarse, R.Chat_final, R.n_iter, R.lambda2, R.g_inf, ...
    R.cond_min, R.cond_max, R.step_ml, R.acc_frac, ...
    double(R.cert_pass), double(R.boundary), double(R.illcond), ...
    double(R.nonstationary), double(R.captured), R.rank, double(S.gross), ...
    R.stop_reason, R.verdict, ...
  'VariableNames', {'SNR_dB','processor','trial','omega_hat','kappa_hat', ...
    'r_hat_m','theta_hat_deg','err_omega','err_kappa','err_r_m', ...
    'err_theta_deg','Chat_coarse','Chat_final','n_iter','lambda2','g_inf', ...
    'cond_Hs_min','cond_Hs_max','step_ml','acc_frac','cert_pass','boundary', ...
    'illcond','nonstationary','captured','rank','gross','stop_reason','verdict'});
end

function loc_flush(RW, KV)
if ~isempty(RW)
    writetable(vertcat(RW{:}), 'ctA2_sweep_trials.csv');
end
if ~isempty(KV)
    vn = {'SNR_dB','processor','N_MC','gamma','K_COARSE','N_CAND','maxit', ...
      'sigma_omega','sigma_kappa','sigma_theta_deg','sqrt_CRB_r_m','rho_CRB', ...
      'RMSE_omega','RMSE_kappa','RMSE_theta_deg','RMSE_r_m', ...
      'RMSE_r_ci_lo','RMSE_r_ci_hi', ...
      'gap_omega_dB','gap_omega_lo','gap_omega_hi', ...
      'gap_kappa_dB','gap_kappa_lo','gap_kappa_hi', ...
      'gap_theta_dB','gap_theta_lo','gap_theta_hi', ...
      'gap_r_dB','gap_r_lo','gap_r_hi', ...
      'joint_mean','joint_gap_dB','joint_lo','joint_hi','joint_halfwidth_dB', ...
      'precision_pass','capture','rank_p50','rank_p95','rank_p99','rank_max', ...
      'n_CONVERGED','n_MAXIT','n_STALL', ...
      'v_OK','v_MAXIT','v_BOUNDARY','v_STALL','v_ILLCOND', ...
      'cert_pass_rate','nonstationary_rate','boundary_rate','illcond_rate', ...
      'gross_rate','n_iter_med','n_iter_p95','n_iter_max','cond_Hs_max', ...
      'open_marker'};
    writetable(cell2table(KV, 'VariableNames', vn), 'ctA2_sweep_summary.csv');
end
end

function r = loc_rel(a, b)
r = abs(a-b)/max(abs(b), realmin);
end

function s = loc_vs(ok)
if ok; s = 'PASS'; else; s = 'FAIL'; end
end

function s = loc_yn(t)
if t; s = 'YES'; else; s = 'no'; end
end
