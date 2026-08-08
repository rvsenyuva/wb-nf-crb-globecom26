% =========================================================================
% ctA2_pf1cd.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-03 (CT-A2), STAGE 0.
% Two measurements requested before the Sol consultation. NEITHER changes
% any configuration and NEITHER modifies the frozen estimator: both are
% diagnostics run against the SAME eigenvector stack as PF-1 v2, so every
% comparison below is exactly paired with the numbers already recorded.
%
% -------------------------------------------------------------------------
% PF-1c -- LOCAL-MINIMUM EXISTENCE TEST. Adjudicates the CG-1 disagreement.
% -------------------------------------------------------------------------
% Spec v2 Sec. 5.1 records a disputed mechanism. The consultant's position:
% at low SNR the true basin may CEASE TO BE a local minimum of the
% K_COARSE-subcarrier detection surface. The author's counter-position: the
% truth basin spans roughly 6 omega cells by 8 kappa cells, about 48 grid
% cells, and a basin that size contains at least one 8-neighbourhood local
% minimum under any plausible realisation.
%
% PF-1 v2 measured capture 0.51 at K_COARSE = 8 and 0.67 at N_CAND = 1000,
% rising to 0.88 and 0.91 at K_COARSE 16 and 24. But CAPTURE IS SCORED ON
% RETAINED CANDIDATES, so a capture failure is EITHER
%     (i)  no local minimum exists within +/-3 cells of the truth, OR
%     (ii) one exists but ranks below N_CAND in the stage-1 ordering.
% Those are the two positions, and the capture measurement cannot separate
% them. This test separates them directly.
%
% METHOD. The stage-1 cost row builder loc_qrow and the 8-neighbourhood test
% loc_localmin are replicated VERBATIM from wb_nf_music_est.m, including the
% pinned TwT = Tw.' plain transpose (spec v2 Sec. 9.4 item 1) and the <=
% plateau convention, but evaluated only on a 9 x 9 INDEX WINDOW centred on
% the truth's nearest grid cell. The capture window is |candI - i0| <= 3 and
% |candJ - j0| <= 3, i.e. the inner 7 x 7; an 8-neighbourhood test on that
% needs exactly one cell of border. 81 grid points per trial instead of
% 1534 x 288 = 441,792, and identical arithmetic.
%
% BLOCKING SELF-CHECK. A trial the estimator marks CAPTURED has a retained
% candidate inside the window, and every retained candidate is by
% construction a local minimum. Therefore
%       CAPTURED = 1  ==>  EXISTS = 1
% NECESSARILY. If the replication is wrong the implication breaks and this
% script stops. The test cannot silently return a wrong CG-1 verdict.
%
% READING THE RESULT, per trial:
%   EXISTS = 0                 the basin is NOT a local minimum of the
%                              K_COARSE-subcarrier surface. CONSULTANT'S
%                              MECHANISM CONFIRMED.
%   EXISTS = 1, CAPTURED = 0   the basin IS a local minimum but ranks below
%                              N_CAND. AUTHOR'S EXISTENCE ARGUMENT HOLDS;
%                              the failure is retention, not detection.
%   EXISTS = 1, CAPTURED = 1   found and retained.
%
% -------------------------------------------------------------------------
% PF-1d -- maxit SUFFICIENCY. Settles whether maxit = 200 is enough.
% -------------------------------------------------------------------------
% PF-1 v2 adopted maxit = 200 under OPEN-3 but 44 percent of matched trials
% and 73 percent of mismatched trials still terminated on the budget. The
% cross-tabulation showed those are concentrated on trials whose detection
% had already failed, and that the 50 -> 200 paired displacement was a
% median of 0.005 (omega) and 0.009 (kappa) mainlobes with an IDENTICAL
% gross-error rate. That is consistent with slow Gauss-Newton contraction
% rather than a wandering iterate, exactly as Ledger D-17's note predicts
% ("costs iterations, not accuracy ... do not go looking in the optimiser").
%
% This test measures the 200 -> 400 paired displacement on the same stack.
% If it is an order below the 50 -> 200 displacement, convergence is
% established and the residual MAXIT fraction is a stopping-rule artefact at
% a machine-tight tol_dec, not a budget failure. If it is comparable, the
% -20 dB estimate is budget-dependent and must be disclosed as such.
% Displacements are in MAINLOBES: bound-free, no sigma, no CRB.
%
% -------------------------------------------------------------------------
% NO RMSE, NO CRB, NO GAP is computed anywhere. Estimate columns remain
% excluded from the per-trial CSV (E4-b precedent); the gross-error flag is
% a failure rate declared in spec v2 Sec. 8.3 and needs no bound.
%
% Depends on (ALL FROZEN, none modified): ctA1_locals.m,
%   wb_nf_gen_eigvecs.m, wb_nf_music_est.m, wb_nf_music_grad.m.
%
% Outputs, written to pwd:
%   ctA2_pf1cd_console.txt    diary
%   ctA2_pf1c_exists.csv      per-trial existence / capture record
%   ctA2_pf1d_trials.csv      per-trial health record for the maxit rungs
%   ctA2_pf1cd_summary.csv    key/value summary
%
% MATLAB R2025b. Base MATLAB only. 7-bit ASCII. Provenance class P-RUN.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA2_pf1cd_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A2 STAGE 0 -- PF-1c (existence) and PF-1d (maxit sufficiency)\n');
fprintf('  DIAGNOSTICS ONLY. No configuration is changed. No RMSE, CRB or gap.\n');
fprintf('=====================================================================\n\n');

t_all = tic;
L  = ctA1_locals();
KV = {};

%% ========================================================================
%  SETUP -- bit-identical to PF-1 v2, same seed, same stack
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

rng(42, 'twister');                       % W is the FIRST random call
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));
[Gw, Tw] = L.whiten(W);                                        %#ok<ASGLU>

om_grid = linspace(-pi, pi, 1536).';  om_grid = om_grid(2:end-1);
ka_max  = c_chirp/0.5;   ka_min = c_chirp/200;
ka_grid = linspace(ka_min, ka_max, 288).';

ml_om = 2*pi/M;
ml_ka = pi/max(mb2);
g_th_b    = -1/(q_scale*sin(theta_b));
ml_th_deg = ml_om*abs(g_th_b)*180/pi;

N_MC     = 100;
SNR_p    = -20;
N0_p     = p_true/10^(SNR_p/10);
SEED_PF1 = 20260901;                      % SAME stack as PF-1 v2

OPT0 = struct('s0', s0, 'q', q_scale, 'npar', 6, ...
              'batch', N_MC, 'assert_internal', true, ...
              'tangent', true, 'eta_true', [omega_b kappa_b], ...
              'tol_dec', 2e-12, 'tol_ml', 1e-9, 'maxit', 200);
assert(OPT0.tangent, 'OPT.tangent must be true');

% Truth's nearest grid cell. The window test needs 4 cells of margin.
[~, i0] = min(abs(om_grid - omega_b));
[~, j0] = min(abs(ka_grid - kappa_b));
assert(i0 > 4 && i0 <= numel(om_grid)-4, 'omega truth index too close to the grid edge');
assert(j0 > 4 && j0 <= numel(ka_grid)-4, 'kappa truth index too close to the grid edge');

fprintf('Configuration\n');
fprintf('  M = %d, N_RF = %d, K_s = %d, N_snap = %d, B = %.0f MHz\n', ...
        M, N_RF, Ks, N_snap, B_WB/1e6);
fprintf('  cell : %+d dB, N_MC = %d, seed %d (same stack as PF-1 v2)\n', ...
        SNR_p, N_MC, SEED_PF1);
fprintf('  truth grid cell: i0 = %d of %d (omega), j0 = %d of %d (kappa)\n\n', ...
        i0, numel(om_grid), j0, numel(ka_grid));

%% ========================================================================
%  DATA GENERATION -- reproduces the PF-1 v2 stack exactly
% =========================================================================
fprintf('--- Data generation ----------------------------------------------\n');
b_data = L.bvec(W, Tw, al_ES, m_bar, mb2, omega_b, kappa_b);
gamma_p = p_true*mean(sum(abs(b_data).^2, 1))/N0_p;
assert(abs(gamma_p - 0.1831409)/0.1831409 <= 1e-3, ...
       'harness drift: gamma does not reproduce the PF-1 v2 value');

stn = RandStream('mt19937ar', 'Seed', SEED_PF1);
U   = zeros(N_RF, Ks, N_MC);
for it = 1:N_MC
    U(:,:,it) = wb_nf_gen_eigvecs(b_data, p_true, N0_p, N_snap, stn);
end
fprintf('  gamma = %.7f (reproduces PF-1 v2)\n', gamma_p);
fprintf('  stack %d x %d x %d regenerated; every comparison below is paired\n', ...
        N_RF, Ks, N_MC);
fprintf('  with the PF-1 v2 numbers by construction.\n\n');

%% ========================================================================
%  PF-1c -- EXISTENCE TEST
% =========================================================================
fprintf('=====================================================================\n');
fprintf('  PF-1c -- LOCAL-MINIMUM EXISTENCE WITHIN +/-3 CELLS OF THE TRUTH\n');
fprintf('=====================================================================\n');
fprintf('Replicates loc_qrow and loc_localmin verbatim (including TwT = Tw.''\n');
fprintf('and the <= plateau convention) on a 9 x 9 window. Existence is\n');
fprintf('INDEPENDENT of N_CAND: it asks whether the basin is a local minimum\n');
fprintf('at all, not whether it survives retention.\n\n');

PROC = {'matched', 'mismatched'};
AMOD = {al_ES,     1};
KC_LIST = [8 16 24];

EX  = cell(2, numel(KC_LIST));    % existence flags
CAP = cell(2, 2);                 % capture at KC=8 for NC = 200 and 1000
NC_LIST = [200 1000];

% ---- Capture at K_COARSE = 8, for both N_CAND, both processors ----------
% maxit is irrelevant here: capture is a stage-1/2 property. The refinement
% still runs because the frozen estimator is not modified.
fprintf('--- Capture reference runs (K_COARSE = 8) ------------------------\n');
for ip = 1:2
    for in = 1:2
        GR = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
                    'idx_c', round(linspace(1, Ks, 8)), 'N_CAND', NC_LIST(in));
        O = OPT0;  O.maxit = 50;      % capture does not depend on maxit
        [~, info] = wb_nf_music_est(U, W, Tw, AMOD{ip}, m_bar, GR, O);
        CAP{ip,in} = info.captured(:);
        fprintf('  %-11s N_CAND = %4d : capture %.4f\n', ...
                PROC{ip}, NC_LIST(in), mean(CAP{ip,in}));
    end
end
fprintf('\n');

% ---- Existence, all K_COARSE, both processors --------------------------
fprintf('--- Existence test -----------------------------------------------\n');
for ip = 1:2
    for ic = 1:numel(KC_LIST)
        idx_c = round(linspace(1, Ks, KC_LIST(ic)));
        EX{ip,ic} = loc_exists(U, W, Tw, AMOD{ip}, m_bar, mb2, ...
                               om_grid, ka_grid, idx_c, i0, j0);
        fprintf('  %-11s K_COARSE = %2d : EXISTS %.4f\n', ...
                PROC{ip}, KC_LIST(ic), mean(EX{ip,ic}));
    end
end
fprintf('\n');

% ---- BLOCKING SELF-CHECK ------------------------------------------------
% CAPTURED = 1 implies EXISTS = 1 necessarily. A violation means the
% replication is wrong and the CG-1 verdict below would be meaningless.
fprintf('--- Blocking self-check ------------------------------------------\n');
selfok = true;
for ip = 1:2
    for in = 1:2
        bad = sum(CAP{ip,in} & ~EX{ip,1});
        fprintf('  %-11s N_CAND %4d : CAPTURED & ~EXISTS = %d (must be 0)\n', ...
                PROC{ip}, NC_LIST(in), bad);
        if bad > 0; selfok = false; end
    end
end
if ~selfok
    fprintf('\n  SELF-CHECK FAILED. The window replication does not reproduce the\n');
    fprintf('  frozen stage-1 local-minimum test. The CG-1 verdict is NOT valid\n');
    fprintf('  and nothing below may be used. STOP.\n');
    writetable(cell2table(KV, 'VariableNames', {'key','value'}), ...
               'ctA2_pf1cd_summary.csv');
    diary off; return;
end
fprintf('  SELF-CHECK PASSED. The existence test reproduces the frozen\n');
fprintf('  stage-1 local-minimum criterion.\n\n');

% ---- CG-1 adjudication --------------------------------------------------
fprintf('--- CG-1 adjudication (K_COARSE = 8) -----------------------------\n');
fprintf('  %-11s %8s %8s %8s %10s %10s %10s\n', 'processor', 'EXISTS', ...
        'CAP200', 'CAP1000', 'ex0', 'ex1cap0', 'ex1cap1');
for ip = 1:2
    ex = EX{ip,1};  c2 = CAP{ip,1};  c1k = CAP{ip,2};
    n_ex0     = sum(~ex);
    n_ex1cap0 = sum(ex & ~c1k);
    n_ex1cap1 = sum(ex &  c1k);
    fprintf('  %-11s %8.4f %8.4f %8.4f %10d %10d %10d\n', PROC{ip}, ...
            mean(ex), mean(c2), mean(c1k), n_ex0, n_ex1cap0, n_ex1cap1);
    KV = loc_kv(KV, [PROC{ip} '_KC8_exists'],     mean(ex));
    KV = loc_kv(KV, [PROC{ip} '_KC8_n_ex0'],      n_ex0);
    KV = loc_kv(KV, [PROC{ip} '_KC8_n_ex1cap0'],  n_ex1cap0);
    KV = loc_kv(KV, [PROC{ip} '_KC8_n_ex1cap1'],  n_ex1cap1);
end
fprintf('\n  ex0     : basin is NOT a local minimum -> consultant''s mechanism\n');
fprintf('  ex1cap0 : basin IS a local minimum, ranks below N_CAND = 1000\n');
fprintf('            -> author''s existence argument holds; failure is retention\n');
fprintf('  Counts are against N_CAND = 1000, the more generous retention.\n\n');

exm = mean(EX{1,1});
if exm < 0.60
    fprintf('  READING: existence fails in %.0f percent of trials at K_COARSE = 8.\n', 100*(1-exm));
    fprintf('  The 8-subcarrier surface does not merely bury the true basin, it\n');
    fprintf('  does not present one. Consultant''s mechanism is SUPPORTED.\n');
elseif exm > 0.95
    fprintf('  READING: the basin is essentially always a local minimum at\n');
    fprintf('  K_COARSE = 8. The capture failure is RETENTION, not detection.\n');
    fprintf('  Author''s existence argument is SUPPORTED; the consultant''s\n');
    fprintf('  mechanism is not the operative one.\n');
else
    fprintf('  READING: mixed. Both mechanisms operate. Neither position is\n');
    fprintf('  cleanly vindicated; report both counts.\n');
end
fprintf('  Existence trend with K_COARSE (matched): ');
fprintf('%d -> %.4f   ', [KC_LIST; cellfun(@mean, EX(1,:))]);
fprintf('\n\n');

% ---- Existence CSV ------------------------------------------------------
Tex = table();
for ip = 1:2
    for ic = 1:numel(KC_LIST)
        Tex = [Tex; table(repmat(PROC(ip), N_MC, 1), ...
                repmat(KC_LIST(ic), N_MC, 1), (1:N_MC).', ...
                double(EX{ip,ic}), double(CAP{ip,1}), double(CAP{ip,2}), ...
            'VariableNames', {'processor','K_COARSE','trial','exists', ...
              'captured_NC200','captured_NC1000'})];    %#ok<AGROW>
    end
end
writetable(Tex, 'ctA2_pf1c_exists.csv');

%% ========================================================================
%  PF-1d -- maxit SUFFICIENCY
% =========================================================================
fprintf('=====================================================================\n');
fprintf('  PF-1d -- maxit SUFFICIENCY, 200 vs 400 (K_COARSE = 8, N_CAND = 200)\n');
fprintf('=====================================================================\n');
fprintf('Reference from PF-1 v2, paired displacement 50 -> 200 in mainlobes:\n');
fprintf('  matched     omega med 4.6238e-03, p95 3.6876e-02\n');
fprintf('              kappa med 9.1085e-03, p95 9.9857e-02\n');
fprintf('  mismatched  omega med 1.2809e-02, p95 8.1134e-02\n');
fprintf('              kappa med 2.1794e-02, p95 1.4040e-01\n\n');

MB = [200 400];
RW = {};
for ip = 1:2
    fprintf('--- Processor: %s ---------------------------------------\n', PROC{ip});
    E = cell(1,2);  Gr = cell(1,2);
    for ib = 1:2
        GR = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
                    'idx_c', round(linspace(1, Ks, 8)), 'N_CAND', 200);
        O = OPT0;  O.maxit = MB(ib);
        t_run = tic;
        [eta, info] = wb_nf_music_est(U, W, Tw, AMOD{ip}, m_bar, GR, O);
        t_el = toc(t_run);
        E{ib} = eta;
        Gr{ib} = (abs(info.theta_hat_deg - theta_b*180/pi) > ml_th_deg/2) | ...
                 (info.r_hat < r_b/2) | (info.r_hat > 2*r_b);

        fprintf('  maxit %3d  (%.1f s)  CONVERGED %d, MAXIT %d, cert_pass %.4f\n', ...
                MB(ib), t_el, sum(strcmp(info.stop_reason,'CONVERGED')), ...
                sum(strcmp(info.stop_reason,'MAXIT')), mean(info.cert_pass));
        fprintf('             n_iter med %.1f, max %d   lambda2 med %.4e, p95 %.4e\n', ...
                median(info.n_iter), max(info.n_iter), ...
                median(info.lambda2), L.prctile(info.lambda2, 95));
        fprintf('             gross rate %.4f\n', mean(Gr{ib}));

        RW{end+1} = table(repmat(PROC(ip), N_MC, 1), repmat(MB(ib), N_MC, 1), ...
              (1:N_MC).', double(info.captured(:)), info.n_iter(:), ...
              info.lambda2(:), info.g_inf(:), info.step_ml(:), ...
              double(info.cert_pass(:)), double(info.boundary(:)), ...
              double(info.nonstationary(:)), double(Gr{ib}(:)), ...
              info.stop_reason(:), info.verdict(:), ...
            'VariableNames', {'processor','maxit','trial','captured', ...
              'n_iter','lambda2','g_inf','step_ml','cert_pass','boundary', ...
              'nonstationary','gross','stop_reason','verdict'});   %#ok<SAGROW>
    end

    dom = abs(E{2}(:,1) - E{1}(:,1))/ml_om;
    dka = abs(E{2}(:,2) - E{1}(:,2))/ml_ka;
    fprintf('  PAIRED terminal displacement, maxit 200 -> 400, in mainlobes\n');
    fprintf('    omega : median %.4e, p95 %.4e, max %.4e\n', ...
            median(dom), L.prctile(dom,95), max(dom));
    fprintf('    kappa : median %.4e, p95 %.4e, max %.4e\n', ...
            median(dka), L.prctile(dka,95), max(dka));
    fprintf('    trials moving more than 0.5 mainlobe : %d of %d\n', ...
            sum(dom > 0.5 | dka > 0.5), N_MC);
    fprintf('    gross-error rate identical across budgets : %s (%.4f vs %.4f)\n', ...
            loc_yn(isequal(Gr{1}, Gr{2})), mean(Gr{1}), mean(Gr{2}));
    fprintf('    gross CLASSIFICATION bit-identical per trial : %s\n\n', ...
            loc_yn(isequal(Gr{1}, Gr{2})));

    KV = loc_kv(KV, [PROC{ip} '_d200to400_om_med_ml'], median(dom));
    KV = loc_kv(KV, [PROC{ip} '_d200to400_om_p95_ml'], L.prctile(dom,95));
    KV = loc_kv(KV, [PROC{ip} '_d200to400_ka_med_ml'], median(dka));
    KV = loc_kv(KV, [PROC{ip} '_d200to400_ka_p95_ml'], L.prctile(dka,95));
    KV = loc_kv(KV, [PROC{ip} '_d200to400_nmove'], sum(dom > 0.5 | dka > 0.5));
    KV = loc_kv(KV, [PROC{ip} '_gross_identical_200_400'], double(isequal(Gr{1}, Gr{2})));
end
writetable(vertcat(RW{:}), 'ctA2_pf1d_trials.csv');

% ---- Verdict on the budget ---------------------------------------------
r_om = KV{find(strcmp(KV(:,1),'matched_d200to400_om_p95_ml')),2} / 3.6876e-02;
r_ka = KV{find(strcmp(KV(:,1),'matched_d200to400_ka_p95_ml')),2} / 9.9857e-02;
fprintf('--- Budget verdict (matched, p95 ratio against the 50 -> 200 step) --\n');
fprintf('  omega p95 ratio %.4f, kappa p95 ratio %.4f\n', r_om, r_ka);
if max(r_om, r_ka) < 0.10
    fprintf('  The 200 -> 400 displacement is more than an order below the\n');
    fprintf('  50 -> 200 displacement. Convergence is established; the residual\n');
    fprintf('  MAXIT fraction is a stopping-rule artefact at a machine-tight\n');
    fprintf('  tol_dec, NOT a budget failure. maxit = 200 is SUFFICIENT.\n');
elseif max(r_om, r_ka) < 0.50
    fprintf('  The displacement shrinks but not by an order. maxit = 200 is\n');
    fprintf('  ADEQUATE but the residual dependence must be disclosed.\n');
else
    fprintf('  The displacement does not shrink materially. The -20 dB estimate\n');
    fprintf('  is BUDGET-DEPENDENT and must be disclosed as such, or the point\n');
    fprintf('  reported as a breakdown region rather than as a measurement.\n');
end
fprintf('\n');

writetable(cell2table(KV, 'VariableNames', {'key','value'}), ...
           'ctA2_pf1cd_summary.csv');
fprintf('CSV written: ctA2_pf1c_exists.csv, ctA2_pf1d_trials.csv,\n');
fprintf('             ctA2_pf1cd_summary.csv\n');
fprintf('Total runtime %.1f s.\n', toc(t_all));
fprintf('=====================================================================\n');
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function ex = loc_exists(U, W, Tw, alpha_model, m_bar, mb2, ...
                         om_grid, ka_grid, idx_c, i0, j0)
%LOC_EXISTS  Does an 8-neighbourhood local minimum of the stage-1 surface
%   lie within +/-3 grid cells of the truth, independent of N_CAND?
%
%   The cost row builder below is loc_qrow from wb_nf_music_est.m,
%   VERBATIM apart from restricting the omega axis to a window. The pinned
%   TwT = Tw.' plain transpose (spec v2 Sec. 9.4 item 1) is reproduced
%   exactly: replacing it with ' silently breaks the whitening while
%   leaving every structural check intact.

nt = size(U, 3);
Nr = size(U, 1);
KC = numel(idx_c);

if isscalar(alpha_model); alpha_model = repmat(alpha_model, size(U,2), 1); end
alpha_model = alpha_model(:);
al_c = alpha_model(idx_c);
[al_u, ~, map_c] = unique(al_c);

Wc  = conj(W);
TwT = Tw.';                       % PINNED plain transpose. Do not "fix".

iw = (i0-4):(i0+4);               % 9 omega cells: inner 7 plus one border
jw = (j0-4):(j0+4);               % 9 kappa cells

Ew = cell(numel(al_u), 1);
for iu = 1:numel(al_u)
    Ew{iu} = exp(1j*al_u(iu)*(om_grid(iw)*m_bar.'));      % 9 x M
end

Ucj = cell(KC, 1);
for j = 1:KC
    Ucj{j} = conj(reshape(U(:,idx_c(j),:), Nr, nt));      % N_RF x nt
end

Q = zeros(9, 9, nt);              % (omega window, kappa window, trial)
for a = 1:9
    Qr = zeros(9, nt);
    for jj = 1:KC
        ch = exp(-1j*al_c(jj)*ka_grid(jw(a))*mb2);        % M x 1
        X  = Ew{map_c(jj)} * (Wc .* ch);                  % 9 x N_RF
        B  = X * TwT;                                     % PINNED .'
        nb = sum(abs(B).^2, 2);
        CC = B * Ucj{jj};                                 % 9 x nt
        Qr = Qr + (1 - abs(CC).^2 ./ nb);
    end
    Q(:,a,:) = reshape(Qr/KC, 9, 1, nt);
end

% 8-neighbourhood test on the inner 7 x 7, <= plateau convention, matching
% loc_localmin. The truth cell is interior by assertion, so the replicate
% padding at the grid edges is never reached.
ex = false(nt, 1);
for t = 1:nt
    Qt = Q(:,:,t);
    found = false;
    for p = 2:8
        for a = 2:8
            v  = Qt(p,a);
            nb = Qt(p-1:p+1, a-1:a+1);
            nb(2,2) = Inf;                                % exclude self
            if all(v <= nb(:))
                found = true;  break;
            end
        end
        if found; break; end
    end
    ex(t) = found;
end
end

function KV = loc_kv(KV, key, val)
KV(end+1, :) = {key, val};
end

function s = loc_yn(t)
if t; s = 'YES'; else; s = 'no'; end
end
