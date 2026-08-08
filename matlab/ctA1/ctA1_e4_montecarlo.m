% =========================================================================
% ctA1_e4_montecarlo.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-02 (CT-A1), block E4:
% TWO-CELL SANITY MONTE CARLO. Spec v2 Sections 7.2, 8.3 and 11.
%
%   E4-a   r = 5 m, SNR = +10 dB, N_MC = 200.  Attainment sanity, full
%          reporting, controls C-1, C-1b, C-2, C-3, C-4.
%   E4-b   r = 5 m, SNR = -15 dB, N_MC = 200.  CAPTURE ONLY. No RMSE, no
%          CRB, no gap. The Section 5.1 escalation ladder is executed
%          automatically if the capture rate falls below 0.99.
%
% G-E8 was cleared at E3 close (rel Frobenius 7.1887e-09, trace ratio
% 1.00000000), so RMSE-versus-CRB numbers are permitted here.
%
% THERE IS NO GATE ON THE GAP. R3-1's claim discipline states that a
% finite-sample gap is EXPECTED. A gap of 0 to 6 dB with clean controls is
% reported as measured and the estimator is NOT tuned. Only a range gap
% above 6 dB enters the spec Section 11 diagnosis order.
%
% Depends on: ctA1_locals.m, wb_nf_gen_eigvecs.m, wb_nf_music_est.m,
%             wb_nf_music_grad.m (called transitively by the estimator).
% Does NOT depend on ctA1_e2_smoke_v2.m or ctA1_e3_validation.m.
%
% Outputs, written to pwd:
%   ctA1_e4_console.txt      diary
%   ctA1_e4a_trials.csv      per-trial record, E4-a production run
%   ctA1_e4a_summary.csv     key/value summary, E4-a
%   ctA1_e4a_controls.csv    one row per control variant / partition
%   ctA1_e4b_trials.csv      per-trial record, E4-b (capture fields only)
%   ctA1_e4b_summary.csv     key/value summary, E4-b
%
% Requires MATLAB R2025b. Base MATLAB only (no Statistics Toolbox: the
% confidence interval is a nonparametric bootstrap because chi2inv is not
% available). No parallel pool is needed; OPT.npar = 0 throughout.
% 7-bit ASCII. Provenance class P-RUN.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA1_e4_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A1 BLOCK E4 -- TWO-CELL SANITY MONTE CARLO\n');
fprintf('=====================================================================\n\n');

t_all = tic;
L     = ctA1_locals();
G     = struct();          % gate results
KVa   = {};                % E4-a summary key/value accumulator
KVb   = {};                % E4-b summary key/value accumulator
CTL   = {};                % control table rows

%% ========================================================================
%  SETUP -- bit-identical to E3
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

% W is the FIRST random call, exactly as in E3, so the combiner is
% bit-identical and gamma reproduces at 183.1409. The Monte Carlo noise is
% drawn from a SEPARATE explicit stream so this provenance is untouched.
rng(42, 'twister');
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));
[Gw, Tw] = L.whiten(W);

% Production grid (spec v2 Sec. 4)
N_OMEGA = 1536;  N_KAPPA = 288;  K_COARSE = 8;  N_CAND = 200;
om_grid = linspace(-pi, pi, N_OMEGA).';  om_grid = om_grid(2:end-1);
ka_max  = c_chirp/0.5;   ka_min = c_chirp/200;
ka_grid = linspace(ka_min, ka_max, N_KAPPA).';
idx_c   = round(linspace(1, Ks, K_COARSE));

% Spacings from the SPAN, not from one adjacent difference (E3 lesson).
h_om  = (om_grid(end) - om_grid(1))/(numel(om_grid) - 1);
h_ka  = (ka_grid(end) - ka_grid(1))/(numel(ka_grid) - 1);
ml_om = 2*pi/M;
ml_ka = pi/max(mb2);

GRID = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
              'idx_c', idx_c, 'N_CAND', N_CAND);

% Range partials, BOTH NEGATIVE (KB-P1, confirmed empirically at E2 close).
g_om_b = 2*r_b*cot(theta_b)/(-q_scale*sin(theta_b));
g_ka_b = -r_b/kappa_b;

% Angle partial. theta = acos(omega/q) depends on omega ALONE, so the
% single-coordinate map below is the full-Jacobian bound for theta.
g_th_b     = -1/(q_scale*sin(theta_b));           % rad per unit omega
ml_th_deg  = ml_om*abs(g_th_b)*180/pi;            % mainlobe width in degrees

N_MC   = 200;
SNR_a  = 10;   N0_a = p_true/10^(SNR_a/10);
SNR_b  = -15;  N0_b = p_true/10^(SNR_b/10);

% Base estimator options. tangent MUST be true for every number that
% reaches a figure (spec v2 Sec. 9.1); the false branch exists only for
% gate G-E2b and is never selected here.
OPT0 = struct('s0', s0, 'q', q_scale, 'npar', 0, ...
              'batch', N_MC, 'assert_internal', true, ...
              'tangent', true, 'eta_true', [omega_b kappa_b], ...
              'tol_dec', 2e-12, 'tol_ml', 1e-9);
assert(OPT0.tangent, 'OPT.tangent must be true for every E4 run');
assert(OPT0.batch >= N_MC, 'OPT.batch must be >= n_trials (chunking repeats coarse work)');

fprintf('Configuration\n');
fprintf('  M = %d, N_RF = %d, K_s = %d, N_snap = %d, B = %.0f MHz\n', ...
        M, N_RF, Ks, N_snap, B_WB/1e6);
fprintf('  truth: theta_0 = %.1f deg, r_0 = %.1f m\n', theta_b*180/pi, r_b);
fprintf('  grid : %d x %d, K_COARSE = %d, N_CAND = %d\n', ...
        numel(om_grid), numel(ka_grid), K_COARSE, N_CAND);
fprintf('  cells: E4-a %+d dB (N_MC = %d), E4-b %+d dB (N_MC = %d)\n\n', ...
        SNR_a, N_MC, SNR_b, N_MC);

%% ========================================================================
%  G-E4a-1 -- HARNESS REGRESSION, BLOCKING
% =========================================================================
% Evaluated BEFORE any Monte Carlo data exists. A drifted harness must not
% be allowed to produce numbers that look publishable.
fprintf('--- G-E4a-1: harness regression [BLOCKING] -----------------------\n');

CRBa = loc_crb(L, omega_b, kappa_b, p_true, N0_a, al_ES, m_bar, W, ...
               N_snap, q_scale, g_om_b, g_ka_b, g_th_b);

% E3 P-RUN anchors (closure Section 6). These SUPERSEDE the P-CALC
% sqrt(8)-rescaled values for all E4 comparisons.
A_sig_om = 1.091125e-05;
A_sig_ka = 1.915020e-07;
A_sqrtVr = 1.378920e-03;
A25      = 4.87771815003594e-04;      % Ledger A-25

r_om = loc_rel(CRBa.sigma_omega, A_sig_om);
r_ka = loc_rel(CRBa.sigma_kappa, A_sig_ka);
r_Vr = loc_rel(CRBa.sqrt_Vr,     A_sqrtVr);
d_FA1 = 10*log10(CRBa.V_r/(8*A25^2));

fprintf('  sigma_omega  = %.6e   (E3 P-RUN %.6e, rel %.2e)\n', ...
        CRBa.sigma_omega, A_sig_om, r_om);
fprintf('  sigma_kappa  = %.6e   (E3 P-RUN %.6e, rel %.2e)\n', ...
        CRBa.sigma_kappa, A_sig_ka, r_ka);
fprintf('  sqrt(V_r)    = %.6e m (E3 P-RUN %.6e, rel %.2e)\n', ...
        CRBa.sqrt_Vr, A_sqrtVr, r_Vr);
fprintf('  sigma_theta  = %.6e deg  (full-Jacobian, omega-only map)\n', ...
        CRBa.sigma_theta_deg);
fprintf('  F-A1         = %+.5f dB (must be within 0.01; NOT to be tightened)\n', d_FA1);

% Convention check 9.4(3): gamma is deterministic given b_data, p and N0.
b_data_a  = L.bvec(W, Tw, al_ES, m_bar, mb2, omega_b, kappa_b);
gamma_a   = p_true*mean(sum(abs(b_data_a).^2, 1))/N0_a;
gamma_b   = p_true*mean(sum(abs(b_data_a).^2, 1))/N0_b;
fprintf('  gamma(+10 dB) = %.4f  (expect 183.1409)\n', gamma_a);
fprintf('  gamma(-15 dB) = %.4f  (expect 0.5790)\n', gamma_b);

G.E4a_1 = (r_om <= 1e-6) && (r_ka <= 1e-6) && (r_Vr <= 1e-6) && ...
          (abs(d_FA1) <= 0.01) && (loc_rel(gamma_a, 183.1409) <= 1e-3);
fprintf('  G-E4a-1: %s\n\n', loc_vs(G.E4a_1));
if ~G.E4a_1
    fprintf('  BRANCH: harness regression failed. No Monte Carlo data generated. STOP.\n');
    diary off; return;
end

KVa = loc_kv(KVa, 'sigma_omega', CRBa.sigma_omega);
KVa = loc_kv(KVa, 'sigma_kappa', CRBa.sigma_kappa);
KVa = loc_kv(KVa, 'sigma_theta_deg', CRBa.sigma_theta_deg);
KVa = loc_kv(KVa, 'sqrt_CRB_r_m', CRBa.sqrt_Vr);
KVa = loc_kv(KVa, 'F_A1_dB', d_FA1);
KVa = loc_kv(KVa, 'gamma', gamma_a);
KVa = loc_kv(KVa, 'mainlobe_theta_deg', ml_th_deg);

%% ========================================================================
%  E4-a -- DATA GENERATION (ONE stack, reused by every control)
% =========================================================================
% Spec v2 Sec. 9.2 item 2: the estimator's input is the sample
% eigenvectors, not an RNG seed. Generating the stack once makes the
% pairing in C-1, C-1b, C-3 and C-4 exact by construction.
fprintf('--- E4-a: data generation ----------------------------------------\n');
t_gen = tic;
stn_a = RandStream('mt19937ar', 'Seed', 20260807);
Ua    = zeros(N_RF, Ks, N_MC);
npre  = zeros(N_MC, 1);
for it = 1:N_MC
    [Ua(:,:,it), mt] = wb_nf_gen_eigvecs(b_data_a, p_true, N0_a, N_snap, stn_a);
    npre(it) = mt.noise_power_rel_err;
end
fprintf('  stack %d x %d x %d generated in %.2f s\n', N_RF, Ks, N_MC, toc(t_gen));
fprintf('  noise power rel err: mean %+.3e, max abs %.3e (9.4 item 3)\n', ...
        mean(npre), max(abs(npre)));
fprintf('  unit-norm max err  : %.3e\n\n', mt.unit_norm_max_err);
KVa = loc_kv(KVa, 'noise_power_rel_err_mean', mean(npre));

%% ========================================================================
%  E4-a -- PRODUCTION RUN
% =========================================================================
fprintf('--- E4-a: production run -----------------------------------------\n');
t_run = tic;
[eta_a, info_a] = wb_nf_music_est(Ua, W, Tw, al_ES, m_bar, GRID, OPT0);
fprintf('  %d trials in %.2f s (%.3f s per trial)\n\n', ...
        N_MC, toc(t_run), toc(t_run)/N_MC);

% ---- Errors ------------------------------------------------------------
err_om  = eta_a(:,1) - omega_b;
err_ka  = eta_a(:,2) - kappa_b;
err_r   = info_a.r_hat - r_b;
err_th  = info_a.theta_hat_deg - theta_b*180/pi;

% ---- Gross-error flag, declared in the spec before any result was seen --
gross = (abs(err_th) > ml_th_deg/2) | (info_a.r_hat < r_b/2) | (info_a.r_hat > 2*r_b);

% ---- Gaps. EVERY trial enters the primary MSE (spec v2 Sec. 8.3). ------
stn_bo = RandStream('mt19937ar', 'Seed', 7);   % bootstrap only
nboot  = 2000;
[gap_om, ci_om] = loc_gap(err_om,  CRBa.sigma_omega^2,     nboot, stn_bo, L);
[gap_ka, ci_ka] = loc_gap(err_ka,  CRBa.sigma_kappa^2,     nboot, stn_bo, L);
[gap_th, ci_th] = loc_gap(err_th,  CRBa.sigma_theta_deg^2, nboot, stn_bo, L);
[gap_r,  ci_r ] = loc_gap(err_r,   CRBa.V_r,               nboot, stn_bo, L);

fprintf('  RMSE versus matched bound, all %d trials\n', N_MC);
fprintf('  %-8s %14s %14s %9s %10s %18s\n', ...
        'param', 'RMSE', 'sqrt(CRB)', 'ratio', 'gap [dB]', '95% CI [dB]');
loc_row('omega', rms(err_om), CRBa.sigma_omega,     gap_om, ci_om);
loc_row('kappa', rms(err_ka), CRBa.sigma_kappa,     gap_ka, ci_ka);
loc_row('theta', rms(err_th), CRBa.sigma_theta_deg, gap_th, ci_th);
loc_row('r [m]', rms(err_r),  CRBa.sqrt_Vr,         gap_r,  ci_r);
fprintf('\n');
fprintf('  gap_dB = 10 log10(MSE/CRB) = 20 log10(RMSE/sqrt(CRB)).\n');
fprintf('  Bootstrap CI, %d resamples. At N_MC = %d the 95%% interval is\n', nboot, N_MC);
fprintf('  about +/-0.85 dB, so this cell CANNOT resolve the Section 12\n');
fprintf('  efficiency prediction (+0.04 to +0.21 dB, D-17 correction\n');
fprintf('  +0.012 dB at 10 dB). That is expected and is not a finding.\n\n');

% ---- Secondary, clearly labelled: conditional on non-gross -------------
if any(gross)
    fprintf('  SECONDARY (conditional on non-gross, %d trials) -- not primary:\n', ...
            sum(~gross));
    fprintf('    RMSE_r = %.6e m, gap = %+.3f dB\n\n', ...
            rms(err_r(~gross)), 10*log10(mean(err_r(~gross).^2)/CRBa.V_r));
end

% ---- Health ------------------------------------------------------------
frac_nonstat = mean(info_a.nonstationary);
frac_bnd     = mean(info_a.boundary);
frac_ill     = mean(info_a.illcond);
frac_cert    = mean(info_a.cert_pass);
cap_a        = mean(info_a.captured);
gross_rate   = mean(gross);

fprintf('  Health and taxonomy\n');
fprintf('    cert_pass rate      %.4f      NONSTATIONARY  %.4f\n', frac_cert, frac_nonstat);
fprintf('    BOUNDARY count      %d           ILLCOND        %.4f\n', ...
        sum(info_a.boundary), frac_ill);
fprintf('    gross-error rate    %.4f  (FLAG above 0.01; never a FAIL)\n', gross_rate);
fprintf('    capture rate        %.4f      RANK p95 %.1f, max %d\n', ...
        cap_a, L.prctile(info_a.rank(info_a.captured), 95), ...
        max(info_a.rank(info_a.captured)));
fprintf('    n_iter  min %d, median %.1f, max %d\n', ...
        min(info_a.n_iter), median(info_a.n_iter), max(info_a.n_iter));
fprintf('    cond(H_s)  min %.4g, max %.4g\n', ...
        min(info_a.cond_Hs_min), max(info_a.cond_Hs_max));
loc_verdicts(info_a.verdict);
fprintf('\n');

G.E4a_2 = (frac_cert == 1) && (frac_nonstat <= 0.01) && (sum(info_a.boundary) == 0);
G.E4a_4 = (cap_a == 1);

KVa = loc_kv(KVa, 'RMSE_omega',      rms(err_om));
KVa = loc_kv(KVa, 'RMSE_kappa',      rms(err_ka));
KVa = loc_kv(KVa, 'RMSE_theta_deg',  rms(err_th));
KVa = loc_kv(KVa, 'RMSE_r_m',        rms(err_r));
KVa = loc_kv(KVa, 'gap_omega_dB',    gap_om);
KVa = loc_kv(KVa, 'gap_kappa_dB',    gap_ka);
KVa = loc_kv(KVa, 'gap_theta_dB',    gap_th);
KVa = loc_kv(KVa, 'gap_r_dB',        gap_r);
KVa = loc_kv(KVa, 'gap_r_ci_lo_dB',  ci_r(1));
KVa = loc_kv(KVa, 'gap_r_ci_hi_dB',  ci_r(2));
KVa = loc_kv(KVa, 'cert_pass_rate',  frac_cert);
KVa = loc_kv(KVa, 'nonstationary_frac', frac_nonstat);
KVa = loc_kv(KVa, 'boundary_frac',   frac_bnd);
KVa = loc_kv(KVa, 'illcond_frac',    frac_ill);
KVa = loc_kv(KVa, 'gross_rate',      gross_rate);
KVa = loc_kv(KVa, 'capture_rate',    cap_a);

%% ========================================================================
%  CONTROLS
% =========================================================================
% Every control reuses the SAME eigenvector stack Ua. Criteria are the
% pre-specified ones in spec v2 Sec. 7.2: RMS paired displacement <= 0.05
% sigma in each of omega, kappa and r.
fprintf('--- Controls -----------------------------------------------------\n');
SIG = [CRBa.sigma_omega, CRBa.sigma_kappa, CRBa.sqrt_Vr];
tolpass = 0.05;

% ---- C-1: tol_ml sweep. NULL BY CONSTRUCTION at this cell (OPEN-2) -----
fprintf('\n  C-1  tol_ml sweep (expected null: the step branch never fires)\n');
for tv = [1e-6, 1e-8]
    O = OPT0;  O.tol_ml = tv;
    [e_c, i_c] = wb_nf_music_est(Ua, W, Tw, al_ES, m_bar, GRID, O);
    S = loc_paired(e_c, i_c.r_hat, eta_a, info_a.r_hat, SIG);
    CTL = loc_ctlrow(CTL, 'C-1', sprintf('tol_ml=%.0e', tv), tv, '', S, ...
                     10*log10(mean((i_c.r_hat-r_b).^2)/CRBa.V_r) - gap_r, tolpass);
    loc_ctlprint(sprintf('tol_ml = %.0e', tv), S, tolpass);
end

% ---- C-1b: tol_dec ladder, bracketing production ----------------------
fprintf('\n  C-1b tol_dec ladder, bracketing the production rung 2e-12\n');
for tv = [2e-14, 2e-10, 2e-08]
    O = OPT0;  O.tol_dec = tv;
    [e_c, i_c] = wb_nf_music_est(Ua, W, Tw, al_ES, m_bar, GRID, O);
    S = loc_paired(e_c, i_c.r_hat, eta_a, info_a.r_hat, SIG);
    ns = mean(i_c.nonstationary);
    note = '';
    if tv < OPT0.tol_dec && ns > frac_nonstat
        % Pre-specified branch, spec v2 Sec. 7.2: the tight rung is
        % reported as not attainable within maxit, NOT as a floor
        % measurement, and 1e-16 is not attempted.
        note = 'NOT_ATTAINABLE_IN_MAXIT';
        fprintf('    tol_dec = %.0e : NONSTATIONARY %.4f > production %.4f\n', ...
                tv, ns, frac_nonstat);
        fprintf('      -> reported as not attainable within maxit, not as a floor.\n');
    end
    CTL = loc_ctlrow(CTL, 'C-1b', sprintf('tol_dec=%.0e', tv), tv, note, S, ...
                     10*log10(mean((i_c.r_hat-r_b).^2)/CRBa.V_r) - gap_r, tolpass);
    loc_ctlprint(sprintf('tol_dec = %.0e', tv), S, tolpass);
end

% ---- C-2: terminal step distribution, partitioned by stop reason -------
fprintf('\n  C-2  terminal accepted step, partitioned by stop reason\n');
pileup = mean(info_a.step_ml <= 2*OPT0.tol_ml);
usr = unique(info_a.stop_reason);
for is = 1:numel(usr)
    sel = strcmp(info_a.stop_reason, usr{is});
    v   = info_a.step_ml(sel);
    fprintf('    %-14s n = %3d   median %.4e   p95 %.4e  [mainlobes]\n', ...
            usr{is}, sum(sel), median(v), L.prctile(v, 95));
    CTL = loc_ctlrow2(CTL, 'C-2', usr{is}, sum(sel), median(v), ...
                      L.prctile(v, 95), pileup, NaN);
end
fprintf('    pile-up fraction (step_ml <= 2*tol_ml) = %.4f\n', pileup);
G.C2 = (pileup <= 0.01);
KVa  = loc_kv(KVa, 'C2_pileup_frac', pileup);

% ---- C-3: coarse grid doubled in both axes -----------------------------
fprintf('\n  C-3  coarse grid doubled in both axes\n');
og2 = linspace(-pi, pi, 2*N_OMEGA).';  og2 = og2(2:end-1);
kg2 = linspace(ka_min, ka_max, 2*N_KAPPA).';
G3  = struct('om_grid', og2, 'ka_grid', kg2, 'idx_c', idx_c, 'N_CAND', N_CAND);
[e_c3, i_c3] = wb_nf_music_est(Ua, W, Tw, al_ES, m_bar, G3, OPT0);
S3 = loc_paired(e_c3, i_c3.r_hat, eta_a, info_a.r_hat, SIG);
dg3 = 10*log10(mean((i_c3.r_hat-r_b).^2)/CRBa.V_r) - gap_r;
CTL = loc_ctlrow(CTL, 'C-3', 'grid_x2', 2, '', S3, dg3, tolpass);
loc_ctlprint('grid doubled', S3, tolpass);
fprintf('    delta gap_r = %+.4f dB\n', dg3);

% ---- C-4: half-cell-shifted validation lattice -------------------------
fprintf('\n  C-4  half-cell-shifted lattice\n');
G4 = struct('om_grid', om_grid + h_om/2, 'ka_grid', ka_grid + h_ka/2, ...
            'idx_c', idx_c, 'N_CAND', N_CAND);
[e_c4, i_c4] = wb_nf_music_est(Ua, W, Tw, al_ES, m_bar, G4, OPT0);
S4 = loc_paired(e_c4, i_c4.r_hat, eta_a, info_a.r_hat, SIG);
dg4 = 10*log10(mean((i_c4.r_hat-r_b).^2)/CRBa.V_r) - gap_r;

% Grid-memory fraction: how much of the KNOWN half-cell displacement of the
% stage-2 start survives into the final estimate, in mainlobe-scaled
% coordinates. Full forgetting gives ~0. This separates grid memory from
% initialisation dependence, which a displacement alone cannot do.
dcoarse = [(i_c4.eta_coarse(:,1)-info_a.eta_coarse(:,1))/ml_om, ...
           (i_c4.eta_coarse(:,2)-info_a.eta_coarse(:,2))/ml_ka];
dfinal  = [(e_c4(:,1)-eta_a(:,1))/ml_om, (e_c4(:,2)-eta_a(:,2))/ml_ka];
nc = sqrt(sum(dcoarse.^2, 2));
nf = sqrt(sum(dfinal.^2,  2));
memfrac = nf./nc;
memfrac(nc < 1e-12) = NaN;              % the shift moved nothing for that trial
mem_p95 = L.prctile(memfrac(~isnan(memfrac)), 95);
CTL = loc_ctlrow(CTL, 'C-4', 'half_cell_shift', 0.5, '', S4, dg4, tolpass);
CTL{end}.memory_p95 = mem_p95;
loc_ctlprint('half-cell shift', S4, tolpass);
fprintf('    delta gap_r = %+.4f dB\n', dg4);
fprintf('    grid-memory fraction: median %.4e, p95 %.4e (criterion p95 <= 0.01)\n', ...
        median(memfrac(~isnan(memfrac))), mem_p95);
fprintf('    trials with an unmoved coarse start: %d of %d\n', sum(isnan(memfrac)), N_MC);

G.E4a_3 = all(cellfun(@(c) isempty(c.pass) || c.pass == 1, CTL)) && ...
          G.C2 && (mem_p95 <= 0.01);
KVa = loc_kv(KVa, 'C4_memory_p95', mem_p95);
fprintf('\n');

%% ========================================================================
%  E4-b -- CAPTURE ONLY at -15 dB
% =========================================================================
% NO RMSE, NO CRB, NO GAP is computed in this cell. r_hat and theta_hat are
% deliberately excluded from the CSV as well, so the capture-only
% discipline is visible in the artefact and not only in the prose.
fprintf('--- E4-b: capture only, %+d dB ------------------------------------\n', SNR_b);
stn_b = RandStream('mt19937ar', 'Seed', 20260807 + 1);
Ub    = zeros(N_RF, Ks, N_MC);
for it = 1:N_MC
    Ub(:,:,it) = wb_nf_gen_eigvecs(b_data_a, p_true, N0_b, N_snap, stn_b);
end

% Section 5.1 escalation ladder, pre-specified. Never below K_COARSE = 8,
% never jumping to 64. Raising N_CAND cannot recover a basin the candidate
% set does not contain, so K_COARSE is what escalates on a capture failure.
KC_ladder = [8 16 24];
cap_b = NaN(size(KC_ladder));
for ik = 1:numel(KC_ladder)
    idc  = round(linspace(1, Ks, KC_ladder(ik)));
    Gb   = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
                  'idx_c', idc, 'N_CAND', N_CAND);
    [~, info_b] = wb_nf_music_est(Ub, W, Tw, al_ES, m_bar, Gb, OPT0);
    cap_b(ik) = mean(info_b.captured);
    fprintf('  K_COARSE = %2d : capture %.4f\n', KC_ladder(ik), cap_b(ik));
    if cap_b(ik) >= 0.99
        break;
    end
    if ik < numel(KC_ladder)
        fprintf('    below 0.99 -> escalating (spec v2 Sec. 5.1)\n');
    end
end
KC_final = KC_ladder(ik);
G.E4b_1  = (cap_b(ik) >= 0.99);

rk = info_b.rank(info_b.captured);
fprintf('\n  Final configuration K_COARSE = %d\n', KC_final);
fprintf('    capture rate     %.4f\n', cap_b(ik));
if ~isempty(rk)
    fprintf('    RANK  p50 %.1f, p95 %.1f, p99 %.1f, max %d\n', ...
            median(rk), L.prctile(rk,95), L.prctile(rk,99), max(rk));
    if L.prctile(rk,99) > 50
        fprintf('    p99 RANK > 50 -> Sec. 5.1 says raise N_CAND to 1000 (stage 2 is cheap).\n');
    end
end
fprintf('    cert_pass %.4f, NONSTATIONARY %.4f, BOUNDARY %d\n', ...
        mean(info_b.cert_pass), mean(info_b.nonstationary), sum(info_b.boundary));
loc_verdicts(info_b.verdict);

if KC_final ~= K_COARSE
    fprintf('\n  ESCALATION FIRED. CT-A2 sweeps -20:5:10 dB under ONE configuration,\n');
    fprintf('  so K_COARSE = %d becomes the production setting for T-03, and E4-a\n', KC_final);
    fprintf('  must be RERUN at that configuration before T-02 closes (about 11 s).\n');
end
fprintf('\n');

KVb = loc_kv(KVb, 'SNR_dB',        SNR_b);
KVb = loc_kv(KVb, 'gamma',         gamma_b);
KVb = loc_kv(KVb, 'K_COARSE_final', KC_final);
KVb = loc_kv(KVb, 'capture_rate',  cap_b(ik));
KVb = loc_kv(KVb, 'cert_pass_rate', mean(info_b.cert_pass));
KVb = loc_kv(KVb, 'nonstationary_frac', mean(info_b.nonstationary));
KVb = loc_kv(KVb, 'boundary_frac', mean(info_b.boundary));
if ~isempty(rk)
    KVb = loc_kv(KVb, 'rank_p50', median(rk));
    KVb = loc_kv(KVb, 'rank_p95', L.prctile(rk,95));
    KVb = loc_kv(KVb, 'rank_p99', L.prctile(rk,99));
    KVb = loc_kv(KVb, 'rank_max', max(rk));
end

%% ========================================================================
%  GATE TABLE
% =========================================================================
fprintf('--- Validity gates -----------------------------------------------\n');
fprintf('  G-E4a-1  harness regression        %s\n', loc_vs(G.E4a_1));
fprintf('  G-E4a-2  health and taxonomy       %s\n', loc_vs(G.E4a_2));
fprintf('  G-E4a-3  controls                  %s\n', loc_vs(G.E4a_3));
fprintf('  G-E4a-4  capture at +10 dB         %s\n', loc_vs(G.E4a_4));
fprintf('  G-E4b-1  capture at -15 dB         %s\n', loc_vs(G.E4b_1));
fprintf('\n  Gap is NOT gated. Measured range gap %+.3f dB', gap_r);
if gap_r > 6
    fprintf(' -- ABOVE 6 dB.\n');
    fprintf('  ENTER the spec v2 Sec. 11 diagnosis order in sequence. G-E8 is\n');
    fprintf('  discharged, so step 1 is already answered; begin at step 2 (C-3,\n');
    fprintf('  C-4), then C-1/C-1b, then capture, then the efficiency prediction.\n');
    fprintf('  Do NOT skip to the implementation and do NOT tune the estimator.\n');
else
    fprintf(' -- within the 0 to 6 dB band.\n');
    fprintf('  Reported as measured. The estimator is not tuned (R3-1 claim\n');
    fprintf('  discipline). Permitted claim: the bound has the correct scale and\n');
    fprintf('  SNR dependence and is not vacuous. Forbidden: attainment,\n');
    fprintf('  efficiency, tightness.\n');
end
gn = fieldnames(G);
for ig = 1:numel(gn)
    KVa = loc_kv(KVa, ['gate_' gn{ig}], double(G.(gn{ig})));
end
fprintf('\n');

%% ========================================================================
%  CSV OUTPUT
% =========================================================================
Ta = table((1:N_MC).', eta_a(:,1), eta_a(:,2), info_a.r_hat, ...
           info_a.theta_hat_deg, err_om, err_ka, err_r, err_th, ...
           err_om/CRBa.sigma_omega, err_ka/CRBa.sigma_kappa, ...
           err_r/CRBa.sqrt_Vr, info_a.Chat_coarse, info_a.Chat_final, ...
           info_a.n_iter, info_a.lambda2, info_a.g_inf, ...
           info_a.cond_Hs_min, info_a.cond_Hs_max, info_a.step_ml, ...
           info_a.acc_frac, double(info_a.cert_pass), ...
           double(info_a.boundary), double(info_a.illcond), ...
           double(info_a.nonstationary), double(info_a.captured), ...
           info_a.rank, double(gross), info_a.stop_reason, info_a.verdict, ...
    'VariableNames', {'trial','omega_hat','kappa_hat','r_hat_m', ...
      'theta_hat_deg','err_omega','err_kappa','err_r_m','err_theta_deg', ...
      'err_omega_sig','err_kappa_sig','err_r_sig','Chat_coarse', ...
      'Chat_final','n_iter','lambda2','g_inf','cond_Hs_min','cond_Hs_max', ...
      'step_ml','acc_frac','cert_pass','boundary','illcond', ...
      'nonstationary','captured','rank','gross','stop_reason','verdict'});
writetable(Ta, 'ctA1_e4a_trials.csv');

Tb = table((1:N_MC).', double(info_b.captured), info_b.rank, ...
           info_b.n_iter, info_b.lambda2, info_b.cond_Hs_max, ...
           info_b.step_ml, double(info_b.cert_pass), ...
           double(info_b.boundary), double(info_b.illcond), ...
           double(info_b.nonstationary), info_b.stop_reason, info_b.verdict, ...
    'VariableNames', {'trial','captured','rank','n_iter','lambda2', ...
      'cond_Hs_max','step_ml','cert_pass','boundary','illcond', ...
      'nonstationary','stop_reason','verdict'});
writetable(Tb, 'ctA1_e4b_trials.csv');

writetable(cell2table(KVa, 'VariableNames', {'key','value'}), ...
           'ctA1_e4a_summary.csv');
writetable(cell2table(KVb, 'VariableNames', {'key','value'}), ...
           'ctA1_e4b_summary.csv');

nC = numel(CTL);
Tc = table(cell(nC,1), cell(nC,1), zeros(nC,1), cell(nC,1), ...
           NaN(nC,1), NaN(nC,1), NaN(nC,1), NaN(nC,1), NaN(nC,1), NaN(nC,1), ...
           NaN(nC,1), NaN(nC,1), NaN(nC,1), NaN(nC,1), NaN(nC,1), NaN(nC,1), ...
    'VariableNames', {'control','variant','setting','note', ...
      'rms_d_omega_sig','rms_d_kappa_sig','rms_d_r_sig', ...
      'p95_d_omega_sig','p95_d_kappa_sig','p95_d_r_sig', ...
      'max_d_r_sig','delta_gap_r_dB','step_med_ml','step_p95_ml', ...
      'memory_p95','pass'});
for ic = 1:nC
    c = CTL{ic};
    Tc.control{ic} = c.control;  Tc.variant{ic} = c.variant;
    Tc.setting(ic) = c.setting;  Tc.note{ic}    = c.note;
    Tc.rms_d_omega_sig(ic) = c.rms(1);  Tc.rms_d_kappa_sig(ic) = c.rms(2);
    Tc.rms_d_r_sig(ic)     = c.rms(3);
    Tc.p95_d_omega_sig(ic) = c.p95(1);  Tc.p95_d_kappa_sig(ic) = c.p95(2);
    Tc.p95_d_r_sig(ic)     = c.p95(3);
    Tc.max_d_r_sig(ic)     = c.mx(3);
    Tc.delta_gap_r_dB(ic)  = c.dgap;
    Tc.step_med_ml(ic)     = c.step_med;
    Tc.step_p95_ml(ic)     = c.step_p95;
    Tc.memory_p95(ic)      = c.memory_p95;
    if ~isempty(c.pass); Tc.pass(ic) = c.pass; end
end
writetable(Tc, 'ctA1_e4a_controls.csv');

fprintf('CSV written: ctA1_e4a_trials.csv, ctA1_e4a_summary.csv,\n');
fprintf('             ctA1_e4a_controls.csv, ctA1_e4b_trials.csv,\n');
fprintf('             ctA1_e4b_summary.csv\n');
fprintf('\nTotal runtime %.1f s.\n', toc(t_all));
fprintf('=====================================================================\n');
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function C = loc_crb(L, om0, ka0, p, N0, al, m_bar, W, N_snap, q, g_om, g_ka, g_th)
% Comparator bounds, RECOMPUTED IN-SCRIPT (spec v2 Sec. 1, binding
% consequence 2). No stored CRB value is used anywhere.
J   = L.fim_wb(om0, ka0, p, N0, al, 1, 1, m_bar, W, N_snap, 0);
Cr  = L.Cinv_raw(J, diag([q, ka0, p, N0]));
C   = struct();
C.J = J;
C.sigma_omega = sqrt(Cr(1,1));
C.sigma_kappa = sqrt(Cr(2,2));
% theta = acos(omega/q) depends on omega ALONE, so this single-coordinate
% map IS the full-Jacobian bound for theta.
C.sigma_theta_deg = abs(g_th)*(180/pi)*sqrt(Cr(1,1));
C.V_r     = L.Vr_full(J, g_om, g_ka, q, ka0, p, N0);
C.sqrt_Vr = sqrt(C.V_r);
end

function [g, ci] = loc_gap(err, CRB, nboot, st, L)
% gap_dB = 10 log10(MSE/CRB), with a nonparametric bootstrap percentile
% interval. Base MATLAB: chi2inv is Statistics Toolbox.
e2 = err(:).^2;
n  = numel(e2);
g  = 10*log10(mean(e2)/CRB);
ix = randi(st, n, n, nboot);
gb = 10*log10(mean(reshape(e2(ix), n, nboot), 1)/CRB);
ci = [L.prctile(gb, 2.5), L.prctile(gb, 97.5)];
end

function S = loc_paired(eta_c, r_c, eta_p, r_p, SIG)
% Paired per-trial displacement in units of the in-script P-RUN standard
% deviations. Two RMSE values can agree while masking a systematic
% sub-sigma displacement, which is why the comparison is paired.
D = [(eta_c(:,1)-eta_p(:,1))/SIG(1), ...
     (eta_c(:,2)-eta_p(:,2))/SIG(2), ...
     (r_c-r_p)/SIG(3)];
S = struct();
S.rms = sqrt(mean(D.^2, 1));
S.med = median(abs(D), 1);
S.p95 = zeros(1,3);
for j = 1:3
    v = sort(abs(D(:,j)));
    S.p95(j) = v(max(1, round(0.95*numel(v))));
end
S.mx = max(abs(D), [], 1);
end

function loc_ctlprint(tag, S, tolpass)
ok = all(S.rms <= tolpass);
fprintf('    %-18s rms [om ka r] = [%.3e %.3e %.3e] sigma   %s\n', ...
        tag, S.rms(1), S.rms(2), S.rms(3), loc_vs(ok));
end

function CTL = loc_ctlrow(CTL, id, variant, setting, note, S, dgap, tolpass)
c = struct('control', id, 'variant', variant, 'setting', setting, ...
           'note', note, 'rms', S.rms, 'p95', S.p95, 'mx', S.mx, ...
           'dgap', dgap, 'step_med', NaN, 'step_p95', NaN, ...
           'memory_p95', NaN, 'pass', double(all(S.rms <= tolpass)));
CTL{end+1} = c;
end

function CTL = loc_ctlrow2(CTL, id, partition, n, med, p95, pileup, dgap)
% C-2 rows: distributional, not a displacement. The displacement columns
% stay NaN so the two shapes never get averaged together by accident.
c = struct('control', id, 'variant', partition, 'setting', n, ...
           'note', sprintf('pileup=%.4f', pileup), ...
           'rms', [NaN NaN NaN], 'p95', [NaN NaN NaN], 'mx', [NaN NaN NaN], ...
           'dgap', dgap, 'step_med', med, 'step_p95', p95, ...
           'memory_p95', NaN, 'pass', []);
CTL{end+1} = c;
end

function loc_row(name, rm, sq, gp, ci)
fprintf('  %-8s %14.6e %14.6e %9.4f %+10.3f   [%+.3f, %+.3f]\n', ...
        name, rm, sq, rm/sq, gp, ci(1), ci(2));
end

function loc_verdicts(v)
u = unique(v);
fprintf('    verdicts:');
for i = 1:numel(u)
    fprintf('  %s = %d', u{i}, sum(strcmp(v, u{i})));
end
fprintf('\n');
end

function KV = loc_kv(KV, key, val)
KV(end+1, :) = {key, val};
end

function r = loc_rel(a, b)
r = abs(a-b)/max(abs(b), realmin);
end

function s = loc_vs(ok)
if ok; s = 'PASS'; else; s = 'FAIL'; end
end
