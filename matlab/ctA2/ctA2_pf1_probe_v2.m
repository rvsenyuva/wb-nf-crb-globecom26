% =========================================================================
% ctA2_pf1_probe_v2.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-03 (CT-A2), STAGE 0 item PF-1:
% RECONNAISSANCE AT -20 dB.  SUPERSEDES ctA2_pf1_probe.m.
%
% WHY v2 EXISTS
%   (1) v1 crashed at the struct accumulator: S(nrun) was pre-populated with
%       three fields and then assigned a struct with a different field set
%       ("Subscripted assignment between dissimilar structures"). The
%       accumulator is now a CELL array, which is immune to field-order and
%       field-set mismatch.
%   (2) The crash destroyed both CSVs because they were written only at the
%       end. Every CSV is now rewritten after EVERY run, so a failure at
%       rung n preserves rungs 1..n-1. This is the E4 provenance lesson
%       generalised: a diagnostic must not be lost to an unrelated fault.
%   (3) v1's matched baseline measured, at K_COARSE = 8, N_CAND = 200,
%       maxit = 50:
%             capture 0.5100        RANK p50 25, p99 182.9, max 183
%             MAXIT 100/100         cert_pass 0.0200
%             gross rate 0.4100     n_iter min = median = max = 50
%       against E4-b at -15 dB: capture 1.0000, RANK max 1, CONVERGED,
%       cert_pass 1.0000. Two consequences drive the v2 design:
%
%       (a) RANK p99 = 182.9 nearly SATURATES N_CAND = 200. Capture is
%           defined on RETAINED candidates, so 0.51 is partly an N_CAND
%           artefact rather than a pure detection failure. Spec v2 Sec. 5.1's
%           "CAPTURED but p99 RANK > 50 -> raise N_CAND to 1000" branch fires
%           decisively, and stage 2 costs N_CAND x K_s x M x N_RF, i.e. it
%           does not touch the dominant stage-1 build. The detection ladder
%           is therefore reordered: N_CAND FIRST, K_COARSE only afterwards.
%           v1 had this backwards and would have multiplied the dominant
%           sweep cost before trying the cheap fix.
%
%       (b) cert_pass = 0.02 means the terminal certificate -- which uses
%           ONLY the objective and is immune to any gradient error -- fails
%           in 98 percent of trials. That is not "stopped just short of a
%           fixed point"; it is consistent with an iterate wandering on a
%           noise-dominated surface. OPEN-3's response (maxit -> 200) assumes
%           the former. v2 MEASURES which it is before the sweep adopts a
%           budget, because if the latter holds then the -20 dB estimate is a
%           function of maxit and maxit becomes a de facto tuning parameter
%           regardless of intent.
%
%   The mechanism is visible in v1's own output and is NOT a harness fault:
%   the population whitened eigenvalue ratio is 1 + gamma = 1.1831 and the
%   measured sample median was 1.1318, exactly where finite N_snap = 64 at
%   c = N_RF/N_snap = 0.25 places it. gamma matched its anchor to 2.6e-07.
%   The spike is genuinely this weak at -20 dB.
%
% PURPOSE, UNCHANGED. A HEALTH PROBE, not a measurement. NO RMSE, NO CRB,
% NO GAP is computed anywhere. Estimate columns are excluded from the
% per-trial CSV (E4-b precedent). The two exceptions are both bound-free:
% the gross-error flag (spec v2 Sec. 8.3, declared before any result was
% seen) and the paired terminal displacement below, which is expressed in
% MAINLOBES and therefore needs no sigma and no CRB.
%
% WHAT IT RUNS
%   Cell: SNR = -20 dB, r = 5 m, theta = 40 deg, N_MC = 100.
%
%   STAGE A -- budget experiment. K_COARSE = 8, N_CAND = 200, both
%     processors, maxit in {50, 200}. Reports the paired terminal
%     displacement between the two budgets in mainlobes, plus lambda2 and
%     g_inf distributions. This distinguishes "budget exhausted just short
%     of a fixed point" (displacement small, lambda2 collapses at 200) from
%     "no fixed point being approached" (displacement large, lambda2 flat).
%     Capture is a stage-1/2 property and is INDEPENDENT of maxit, so the
%     budget experiment says nothing about detection and is not asked to.
%
%   STAGE B -- detection ladder, at the budget Stage A selects. Matched
%     processor, in cost order, stopping at capture >= 0.99:
%       rung 1  K_COARSE =  8, N_CAND =  200    (baseline)
%       rung 2  K_COARSE =  8, N_CAND = 1000    (cheap: stage 2 only)
%       rung 3  K_COARSE = 16, N_CAND = 1000    (stage 1 x2)
%       rung 4  K_COARSE = 24, N_CAND = 1000    (stage 1 x3)
%
%   STAGE C -- one confirmation run of the MISMATCHED processor at whatever
%     configuration Stage B adopts. Trigger (c) already has its matched /
%     mismatched pair at the baseline rung from Stage A.
%
% PRE-SPECIFIED BRANCHES (unchanged from v1 except for the ladder order)
%   OPEN-3, evaluated on stop_reason and the nonstationary flag, NEVER on
%   the verdict string (precedence BOUNDARY > STALL > MAXIT > ILLCOND > OK
%   would hide a MAXIT termination behind a boundary landing):
%     any MAXIT or nonstationary            -> maxit = 200, all SNR, uniform
%     n_iter p95 > 40 with none binding     -> maxit = 200 anyway
%     n_iter p95 <= 40, none binding        -> keep maxit = 50
%   Raising maxit is a COMPUTE BUDGET, not tuning under R3-1. Per-point
%   adjustment WOULD be tuning and is excluded.
%
%   D3, detection. The Sec. 5.1 ladder is a DIAGNOSTIC at this cell, not an
%   automatic escalation: its trigger is written at -15 dB and was
%   discharged there by E4-b at K_COARSE = 8. A rung is adopted into
%   production ONLY if it restores capture to >= 0.99 at -20 dB. If capture
%   stays short at the top of the ladder, the BASELINE configuration is
%   retained and -20 dB is recorded as the measured operational threshold
%   (spec v2 Sec. 12.3). The configuration is never tuned to chase a point
%   that spec v2 Secs. 4 and 5 predict is below threshold by design.
%
%   D4 / Sol triggers. BOUNDARY is EXCLUDED from all three: it is the box
%   performing its designed function (spec v2 Sec. 4).
%     (a) STALL + ILLCOND verdict fraction above 0.05 in any run
%     (b) capture below 0.99 after the full ladder
%     (c) mismatched capture more than 0.10 below matched at the same rung
%     (d) NEW: MAXIT survives maxit = 200. The starter prompt scopes the
%         consultation to misbehaviour the maxit branch does NOT cover;
%         persistence at 200 is exactly that, and it is the measurement
%         bearing on the CG-1 fragmented-basin disagreement (spec v2
%         Sec. 5.1).
%
% Depends on (ALL FROZEN, none modified): ctA1_locals.m,
%   wb_nf_gen_eigvecs.m, wb_nf_music_est.m, wb_nf_music_grad.m.
%
% Outputs, written to pwd and REWRITTEN AFTER EVERY RUN:
%   ctA2_pf1_v2_console.txt   diary
%   ctA2_pf1_v2_trials.csv    per-trial health record, one row per
%                             (stage, processor, K_COARSE, N_CAND, maxit)
%   ctA2_pf1_v2_summary.csv   key/value summary and branch outcomes
%
% MATLAB R2025b. Base MATLAB only (no Statistics Toolbox). 7-bit ASCII.
% Provenance class P-RUN.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA2_pf1_v2_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A2 STAGE 0, PF-1 v2 -- RECONNAISSANCE AT -20 dB\n');
fprintf('  HEALTH PROBE ONLY. No RMSE, no CRB, no gap.\n');
fprintf('=====================================================================\n\n');

t_all = tic;
L   = ctA1_locals();
KV  = {};        % summary key/value accumulator
SC  = {};        % per-run summary structs (CELL: immune to field mismatch)
RW  = {};        % per-trial tables

%% ========================================================================
%  SETUP -- bit-identical to E4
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

% W is the FIRST random call, exactly as in E3, E4 and v1.
rng(42, 'twister');
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));
[Gw, Tw] = L.whiten(W);                                        %#ok<ASGLU>

% Production grid (spec v2 Sec. 4)
N_OMEGA = 1536;  N_KAPPA = 288;
om_grid = linspace(-pi, pi, N_OMEGA).';  om_grid = om_grid(2:end-1);
ka_max  = c_chirp/0.5;   ka_min = c_chirp/200;
ka_grid = linspace(ka_min, ka_max, N_KAPPA).';

KC_BASE = 8;   NC_BASE = 200;   NC_HIGH = 1000;

% Mainlobe widths. Used for the gross-error flag (spec v2 Sec. 8.3) and for
% the paired terminal displacement. Both are bound-free: no sigma, no CRB.
ml_om     = 2*pi/M;
ml_ka     = pi/max(mb2);
g_th_b    = -1/(q_scale*sin(theta_b));          % rad per unit omega
ml_th_deg = ml_om*abs(g_th_b)*180/pi;

N_MC   = 100;
SNR_p  = -20;
N0_p   = p_true/10^(SNR_p/10);
MAXIT_LO   = 50;      % production value inherited from spec v2 Sec. 7.1
MAXIT_HI   = 200;     % OPEN-3's pre-specified response
SEED_PF1   = 20260901;

OPT0 = struct('s0', s0, 'q', q_scale, 'npar', 6, ...
              'batch', N_MC, 'assert_internal', true, ...
              'tangent', true, 'eta_true', [omega_b kappa_b], ...
              'tol_dec', 2e-12, 'tol_ml', 1e-9, 'maxit', MAXIT_LO);
assert(OPT0.tangent, 'OPT.tangent must be true for every number that reaches a figure');
assert(OPT0.batch >= N_MC, 'OPT.batch must be >= N_MC (chunking repeats coarse work)');

fprintf('Configuration\n');
fprintf('  M = %d, N_RF = %d, K_s = %d, N_snap = %d, B = %.0f MHz\n', ...
        M, N_RF, Ks, N_snap, B_WB/1e6);
fprintf('  truth: theta_0 = %.1f deg, r_0 = %.1f m\n', theta_b*180/pi, r_b);
fprintf('  grid : %d x %d, baseline K_COARSE = %d, N_CAND = %d\n', ...
        numel(om_grid), numel(ka_grid), KC_BASE, NC_BASE);
fprintf('  cell : %+d dB, N_MC = %d, budgets tested: %d and %d\n', ...
        SNR_p, N_MC, MAXIT_LO, MAXIT_HI);
fprintf('  seed : %d (RandStream mt19937ar, separate from the combiner)\n', SEED_PF1);
fprintf('  mainlobes: omega %.6e, kappa %.6e\n\n', ml_om, ml_ka);

%% ========================================================================
%  HARNESS ASSERTION -- cheap, no CRB
% =========================================================================
fprintf('--- Harness assertion [BLOCKING] ---------------------------------\n');
b_data  = L.bvec(W, Tw, al_ES, m_bar, mb2, omega_b, kappa_b);
gamma_p = p_true*mean(sum(abs(b_data).^2, 1))/N0_p;
gamma_x = 183.1409*10^((SNR_p - 10)/10);
mp_heur = sqrt(N_RF/N_snap);

fprintf('  gamma(%+d dB) = %.7f   (expect %.7f, rel %.2e)\n', ...
        SNR_p, gamma_p, gamma_x, loc_rel(gamma_p, gamma_x));
fprintf('  D-09 spike-separation heuristic sqrt(N_RF/N_snap) = %.4f\n', mp_heur);
fprintf('  population whitened eigenvalue ratio 1 + gamma    = %.4f\n', 1 + gamma_p);
if gamma_p < mp_heur
    fprintf('  NOTE: gamma is BELOW the heuristic. Degradation at this cell is\n');
    fprintf('  the operational threshold (spec v2 Sec. 12.3), not a defect.\n');
end

harness_ok = loc_rel(gamma_p, gamma_x) <= 1e-3;
fprintf('  harness: %s\n\n', loc_vs(harness_ok));
if ~harness_ok
    fprintf('  BRANCH: harness drifted. No probe data generated. STOP.\n');
    diary off; return;
end
KV = loc_kv(KV, 'gamma_m20dB',   gamma_p);
KV = loc_kv(KV, 'mp_heuristic',  mp_heur);
KV = loc_kv(KV, 'pop_eig_ratio', 1 + gamma_p);

%% ========================================================================
%  DATA GENERATION -- ONE stack, shared by every run
% =========================================================================
% Spec v2 Sec. 9.2 item 2. Generating once makes every comparison below --
% budget, ladder, matched/mismatched -- exactly paired by construction.
fprintf('--- Data generation ----------------------------------------------\n');
t_gen = tic;
stn   = RandStream('mt19937ar', 'Seed', SEED_PF1);
U     = zeros(N_RF, Ks, N_MC);
npre  = zeros(N_MC, 1);
egr   = zeros(N_MC, 1);
for it = 1:N_MC
    [U(:,:,it), mt] = wb_nf_gen_eigvecs(b_data, p_true, N0_p, N_snap, stn);
    npre(it) = mt.noise_power_rel_err;
    egr(it)  = median(mt.eiggap_ratio);
end
fprintf('  stack %d x %d x %d generated in %.2f s\n', N_RF, Ks, N_MC, toc(t_gen));
fprintf('  noise power rel err : mean %+.3e, max abs %.3e (conv. 9.4 item 3)\n', ...
        mean(npre), max(abs(npre)));
fprintf('  unit-norm max err   : %.3e\n', mt.unit_norm_max_err);
fprintf('  sample eigengap ratio ev1/ev2: median %.4f, min %.4f, max %.4f\n', ...
        median(egr), min(egr), max(egr));
fprintf('  (population value %.4f -- the sample median sitting just below it\n', 1 + gamma_p);
fprintf('   is the expected finite-N_snap behaviour at c = %.2f, not a fault)\n\n', ...
        N_RF/N_snap);
KV = loc_kv(KV, 'noise_power_rel_err_mean', mean(npre));
KV = loc_kv(KV, 'eiggap_ratio_median',      median(egr));

%% ========================================================================
%  STAGE A -- BUDGET EXPERIMENT
% =========================================================================
% Everything below runs inside a try block so that a fault at any rung
% still leaves the CSVs holding every completed rung.
PROC = {'matched', 'mismatched'};
AMOD = {al_ES,     1};        % alpha_model; the scalar 1 is expanded by est

ETA = cell(2,2);              % ETA{ip, ib} terminal estimates, for pairing
MAXIT_SWEEP = MAXIT_LO;
KC_SWEEP    = KC_BASE;
NC_SWEEP    = NC_BASE;

try

fprintf('=====================================================================\n');
fprintf('  STAGE A -- BUDGET EXPERIMENT (K_COARSE = %d, N_CAND = %d)\n', ...
        KC_BASE, NC_BASE);
fprintf('=====================================================================\n');
fprintf('Capture is a stage-1/2 property and is INDEPENDENT of maxit. Stage A\n');
fprintf('says nothing about detection; Stage B does that.\n\n');

MB = [MAXIT_LO, MAXIT_HI];
for ip = 1:2
    fprintf('--- Processor: %s ---------------------------------------\n', PROC{ip});
    if ip == 2
        fprintf('  alpha_model = 1: all subcarriers share ONE manifold, so the\n');
        fprintf('  stage-1 build collapses. Capture is scored against the TRUE\n');
        fprintf('  eta; Ledger C-10/C-11 put the pseudo-true displacement at the\n');
        fprintf('  7.62e-05 dB level for this symmetric K_s = 64 allocation, so\n');
        fprintf('  truth and pseudo-true coincide for the purpose of capture.\n');
    end
    for ib = 1:2
        [s, T, eta] = loc_run(U, W, Tw, AMOD{ip}, m_bar, om_grid, ka_grid, ...
                              Ks, KC_BASE, NC_BASE, MB(ib), OPT0, ...
                              theta_b, r_b, ml_th_deg, N_MC, L, ...
                              'A', PROC{ip});
        ETA{ip, ib} = eta;
        SC{end+1} = s;   RW{end+1} = T;                     %#ok<SAGROW>
        loc_flush(RW, KV);
    end

    % ---- Paired terminal displacement, maxit 50 -> 200 ------------------
    % Expressed in MAINLOBES. Bound-free by construction: no sigma is
    % formed, no CRB is touched. This is the diagnostic that separates
    % "stopped just short" from "wandering".
    dom = abs(ETA{ip,2}(:,1) - ETA{ip,1}(:,1))/ml_om;
    dka = abs(ETA{ip,2}(:,2) - ETA{ip,1}(:,2))/ml_ka;
    fprintf('  PAIRED terminal displacement, maxit %d -> %d, in mainlobes\n', ...
            MAXIT_LO, MAXIT_HI);
    fprintf('    omega : median %.4e, p95 %.4e, max %.4e\n', ...
            median(dom), L.prctile(dom,95), max(dom));
    fprintf('    kappa : median %.4e, p95 %.4e, max %.4e\n', ...
            median(dka), L.prctile(dka,95), max(dka));
    fprintf('    trials moving more than 0.5 mainlobe: %d of %d\n\n', ...
            sum(dom > 0.5 | dka > 0.5), N_MC);
    KV = loc_kv(KV, [PROC{ip} '_pairdisp_om_p95_ml'], L.prctile(dom,95));
    KV = loc_kv(KV, [PROC{ip} '_pairdisp_ka_p95_ml'], L.prctile(dka,95));
    KV = loc_kv(KV, [PROC{ip} '_pairdisp_nmove'], sum(dom > 0.5 | dka > 0.5));
end

% ---- OPEN-3 decision ----------------------------------------------------
n_maxit_lo = loc_get(SC,'n_maxit');   n_maxit_lo = sum(n_maxit_lo(1:2:end));
n_maxit_hi = loc_get(SC,'n_maxit');   n_maxit_hi = sum(n_maxit_hi(2:2:end));
p95_lo     = max(loc_get(SC,'n_iter_p95'));

fprintf('--- OPEN-3 decision ----------------------------------------------\n');
fprintf('  MAXIT terminations at maxit = %3d : %d of %d\n', MAXIT_LO, n_maxit_lo, 2*N_MC);
fprintf('  MAXIT terminations at maxit = %3d : %d of %d\n', MAXIT_HI, n_maxit_hi, 2*N_MC);
if n_maxit_hi > 0
    MAXIT_SWEEP = MAXIT_HI;
    fprintf('  BRANCH: MAXIT SURVIVES the raised budget. maxit = %d is adopted\n', MAXIT_HI);
    fprintf('  for the sweep, but the budget is NOT the binding constraint and\n');
    fprintf('  raising it further is not indicated. Sol trigger (d) fires below.\n');
elseif n_maxit_lo > 0
    MAXIT_SWEEP = MAXIT_HI;
    fprintf('  BRANCH: the budget bound at %d and is cleared at %d. Set\n', MAXIT_LO, MAXIT_HI);
    fprintf('  maxit = %d UNIFORMLY across all SNR and both processors.\n', MAXIT_HI);
elseif p95_lo > 40
    MAXIT_SWEEP = MAXIT_HI;
    fprintf('  BRANCH: nothing binds but p95 = %.1f exceeds 40. Margin too thin\n', p95_lo);
    fprintf('  to risk a sweep rerun. Set maxit = %d UNIFORMLY.\n', MAXIT_HI);
else
    MAXIT_SWEEP = MAXIT_LO;
    fprintf('  BRANCH: p95 = %.1f, nothing binds. Keep maxit = %d.\n', p95_lo, MAXIT_LO);
end
fprintf('  -> maxit for the sweep: %d\n\n', MAXIT_SWEEP);

%% ========================================================================
%  STAGE B -- DETECTION LADDER, matched processor
% =========================================================================
% Cost order, NOT spec order. Stage 2 costs N_CAND x K_s x M x N_RF and
% leaves the dominant stage-1 build untouched, so N_CAND is tried first.
% K_COARSE multiplies stage 1 directly and is tried only if N_CAND fails.
fprintf('=====================================================================\n');
fprintf('  STAGE B -- DETECTION LADDER (matched, maxit = %d)\n', MAXIT_SWEEP);
fprintf('=====================================================================\n');
fprintf('Ordered by COST, not by spec sequence: N_CAND is a stage-2 parameter\n');
fprintf('and does not touch the dominant stage-1 build; K_COARSE multiplies\n');
fprintf('stage 1 directly. v1 had this order reversed.\n\n');

LADDER = [KC_BASE NC_BASE; KC_BASE NC_HIGH; 16 NC_HIGH; 24 NC_HIGH];
cap_lad = NaN(size(LADDER,1), 1);
il_stop = 1;

for il = 1:size(LADDER,1)
    KC = LADDER(il,1);  NC = LADDER(il,2);
    [s, T, ~] = loc_run(U, W, Tw, AMOD{1}, m_bar, om_grid, ka_grid, ...
                        Ks, KC, NC, MAXIT_SWEEP, OPT0, ...
                        theta_b, r_b, ml_th_deg, N_MC, L, 'B', 'matched');
    SC{end+1} = s;   RW{end+1} = T;                          %#ok<SAGROW>
    loc_flush(RW, KV);
    cap_lad(il) = s.capture;
    il_stop = il;
    if s.capture >= 0.99
        fprintf('    capture restored at K_COARSE = %d, N_CAND = %d.\n\n', KC, NC);
        break;
    end
    if il < size(LADDER,1)
        fprintf('    below 0.99 -> next rung (DIAGNOSTIC, not yet adopted)\n\n');
    else
        fprintf('    below 0.99 at the top of the ladder.\n\n');
    end
end

fprintf('--- D3 decision --------------------------------------------------\n');
for il = 1:il_stop
    fprintf('  K_COARSE = %2d, N_CAND = %4d : capture %.4f\n', ...
            LADDER(il,1), LADDER(il,2), cap_lad(il));
end
if cap_lad(il_stop) >= 0.99
    KC_SWEEP = LADDER(il_stop,1);
    NC_SWEEP = LADDER(il_stop,2);
    fprintf('  BRANCH: rung adopted. K_COARSE = %d, N_CAND = %d.\n', KC_SWEEP, NC_SWEEP);
    if KC_SWEEP > KC_BASE
        fprintf('  COST: stage 1 is 1534 x 288 x K_COARSE and dominates the run,\n');
        fprintf('  so this multiplies the dominant sweep cost by %.1fx.\n', KC_SWEEP/KC_BASE);
    else
        fprintf('  COST: stage-2 only. The dominant stage-1 build is untouched.\n');
    end
else
    KC_SWEEP = KC_BASE;
    NC_SWEEP = NC_BASE;
    fprintf('  BRANCH: capture short at every rung. BASELINE RETAINED\n');
    fprintf('  (K_COARSE = %d, N_CAND = %d) and -20 dB is recorded as the\n', KC_BASE, NC_BASE);
    fprintf('  MEASURED operational threshold, spec v2 Sec. 12.3. The\n');
    fprintf('  configuration is NOT tuned to chase a point that spec v2 Secs. 4\n');
    fprintf('  and 5 predict is below threshold by design.\n');
end
fprintf('  -> K_COARSE %d, N_CAND %d\n\n', KC_SWEEP, NC_SWEEP);

%% ========================================================================
%  STAGE C -- MISMATCHED CONFIRMATION at the adopted configuration
% =========================================================================
if ~(KC_SWEEP == KC_BASE && NC_SWEEP == NC_BASE && MAXIT_SWEEP == MAXIT_LO)
    fprintf('=====================================================================\n');
    fprintf('  STAGE C -- MISMATCHED CONFIRMATION (K_COARSE %d, N_CAND %d, maxit %d)\n', ...
            KC_SWEEP, NC_SWEEP, MAXIT_SWEEP);
    fprintf('=====================================================================\n');
    [s, T, ~] = loc_run(U, W, Tw, AMOD{2}, m_bar, om_grid, ka_grid, ...
                        Ks, KC_SWEEP, NC_SWEEP, MAXIT_SWEEP, OPT0, ...
                        theta_b, r_b, ml_th_deg, N_MC, L, 'C', 'mismatched');
    SC{end+1} = s;   RW{end+1} = T;                          %#ok<SAGROW>
    loc_flush(RW, KV);
    fprintf('\n');
end

catch ME
    fprintf('\n*** RUN FAULTED: %s\n', ME.message);
    fprintf('*** %d completed run(s) have been written to CSV and are usable.\n', numel(RW));
    loc_flush(RW, KV);
    diary off;
    rethrow(ME);
end

%% ========================================================================
%  SOL TRIGGERS
% =========================================================================
% BOUNDARY is EXCLUDED from every trigger: it is the box performing its
% designed function at the sweep's lowest point (spec v2 Sec. 4).
cap_all = loc_get(SC, 'capture');
si      = loc_get(SC, 'frac_stall_ill');
mx_hi   = loc_get(SC, 'n_maxit');
mit     = loc_get(SC, 'maxit');

trg_a = any(si > 0.05);
trg_b = cap_lad(il_stop) < 0.99;
trg_c = false;
im = 1;  ix = 3;                 % Stage A, maxit = MAXIT_LO, both processors
if numel(SC) >= 3 && cap_all(im) - cap_all(ix) > 0.10; trg_c = true; end
trg_d = any(mx_hi(mit == MAXIT_HI) > 0);

fprintf('=====================================================================\n');
fprintf('  SECOND-OPINION (Sol) TRIGGERS -- BOUNDARY excluded by construction\n');
fprintf('=====================================================================\n');
fprintf('  (a) STALL+ILLCOND fraction > 0.05 in any run : %s (worst %.4f)\n', ...
        loc_yn(trg_a), max(si));
fprintf('  (b) capture < 0.99 after the full ladder     : %s (best %.4f)\n', ...
        loc_yn(trg_b), max(cap_lad(1:il_stop)));
fprintf('  (c) mismatched capture > 0.10 below matched  : %s\n', loc_yn(trg_c));
fprintf('  (d) MAXIT survives maxit = %d                : %s\n', MAXIT_HI, loc_yn(trg_d));
if trg_a || trg_b || trg_c || trg_d
    fprintf('\n  TRIGGERED. CONSULT SOL BEFORE CHANGING ANYTHING. The CG-1 record\n');
    fprintf('  holds an unresolved disagreement about the low-SNR failure\n');
    fprintf('  mechanism (the fragmented-basin argument, disputed in spec v2\n');
    fprintf('  Sec. 5.1), and a -20 dB breakdown is the measurement that bears\n');
    fprintf('  on it. Adjudicate adversarially rather than absorbing it.\n');
else
    fprintf('\n  None fired. Proceed to the production sweep design.\n');
end
fprintf('\n');

%% ========================================================================
%  SUMMARY AND CSV
% =========================================================================
KV = loc_kv(KV, 'N_MC',           N_MC);
KV = loc_kv(KV, 'SNR_dB',         SNR_p);
KV = loc_kv(KV, 'maxit_sweep',    MAXIT_SWEEP);
KV = loc_kv(KV, 'K_COARSE_sweep', KC_SWEEP);
KV = loc_kv(KV, 'N_CAND_sweep',   NC_SWEEP);
KV = loc_kv(KV, 'sol_trigger_a',  double(trg_a));
KV = loc_kv(KV, 'sol_trigger_b',  double(trg_b));
KV = loc_kv(KV, 'sol_trigger_c',  double(trg_c));
KV = loc_kv(KV, 'sol_trigger_d',  double(trg_d));
for ir = 1:numel(SC)
    s   = SC{ir};
    tag = sprintf('%s_%s_KC%d_NC%d_mx%d_', s.stage, s.proc, s.KC, s.NC, s.maxit);
    f = {'capture','cert','n_maxit','n_nonstat','n_iter_p95','n_iter_max', ...
         'n_bnd','frac_ill','frac_stall_ill','gross_rate','step_med', ...
         'lam2_med','lam2_p95','ginf_med','rank_p99','t_el'};
    for jf = 1:numel(f)
        KV = loc_kv(KV, [tag f{jf}], s.(f{jf}));
    end
end
loc_flush(RW, KV);

fprintf('CSV written: ctA2_pf1_v2_trials.csv, ctA2_pf1_v2_summary.csv\n');
fprintf('Total runtime %.1f s.\n', toc(t_all));
fprintf('=====================================================================\n');
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function [s, T, eta] = loc_run(U, W, Tw, amod, m_bar, om_grid, ka_grid, ...
                               Ks, KC, NC, maxit, OPT0, theta_b, r_b, ...
                               ml_th_deg, N_MC, L, stage, proc)
% One estimator run plus its health record. NOTHING here forms an RMSE, a
% bound or a gap.
GR = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
            'idx_c', round(linspace(1, Ks, KC)), 'N_CAND', NC);
OPT = OPT0;  OPT.maxit = maxit;

t_run = tic;
[eta, info] = wb_nf_music_est(U, W, Tw, amod, m_bar, GR, OPT);
t_el = toc(t_run);

% Gross-error flag, spec v2 Sec. 8.3, declared before any result was seen.
% A failure RATE, not an accuracy measure; needs no bound.
gross = (abs(info.theta_hat_deg - theta_b*180/pi) > ml_th_deg/2) | ...
        (info.r_hat < r_b/2) | (info.r_hat > 2*r_b);

sr = info.stop_reason;  vd = info.verdict;
s = struct();
s.stage = stage;  s.proc = proc;  s.KC = KC;  s.NC = NC;
s.maxit = maxit;  s.t_el = t_el;
s.capture   = mean(info.captured);
s.cert      = mean(info.cert_pass);
s.n_maxit   = sum(strcmp(sr, 'MAXIT'));
s.n_stall   = sum(strcmp(sr, 'STALL'));
s.n_conv    = sum(strcmp(sr, 'CONVERGED'));
s.n_nonstat = sum(info.nonstationary);
s.n_bnd     = sum(info.boundary);
s.frac_ill  = mean(info.illcond);
s.frac_stall_ill = mean(strcmp(vd,'STALL') | strcmp(vd,'ILLCOND'));
s.gross_rate = mean(gross);
s.n_iter_p95 = L.prctile(info.n_iter, 95);
s.n_iter_max = max(info.n_iter);
s.step_med   = median(info.step_ml);
s.step_p95   = L.prctile(info.step_ml, 95);
s.lam2_med   = median(info.lambda2);
s.lam2_p95   = L.prctile(info.lambda2, 95);
s.ginf_med   = median(info.g_inf);

rk = info.rank(info.captured);
if isempty(rk)
    s.rank_p99 = NaN;
else
    s.rank_p99 = L.prctile(rk, 99);
end

fprintf('  [%s] K_COARSE %2d, N_CAND %4d, maxit %3d  (%d trials, %.1f s, %.3f s/trial)\n', ...
        stage, KC, NC, maxit, N_MC, t_el, t_el/N_MC);
fprintf('    capture %.4f', s.capture);
if ~isempty(rk)
    fprintf('   RANK p50 %.1f, p95 %.1f, p99 %.1f, max %d  (of N_CAND %d)', ...
            median(rk), L.prctile(rk,95), s.rank_p99, max(rk), NC);
end
fprintf('\n');
fprintf('    n_iter  min %d, median %.1f, p95 %.1f, max %d   (budget %d)\n', ...
        min(info.n_iter), median(info.n_iter), s.n_iter_p95, s.n_iter_max, maxit);
fprintf('    stop_reason:  CONVERGED %d, MAXIT %d, STALL %d\n', ...
        s.n_conv, s.n_maxit, s.n_stall);
loc_verdicts(vd);
fprintf('    cert_pass %.4f, nonstationary %d, BOUNDARY %d, ILLCOND %.4f\n', ...
        s.cert, s.n_nonstat, s.n_bnd, s.frac_ill);
fprintf('    lambda2 median %.4e, p95 %.4e   g_inf median %.4e\n', ...
        s.lam2_med, s.lam2_p95, s.ginf_med);
fprintf('    step_ml median %.4e, p95 %.4e   gross rate %.4f\n', ...
        s.step_med, s.step_p95, s.gross_rate);
fprintf('    cond(H_s) min %.4g, max %.4g\n', ...
        min(info.cond_Hs_min), max(info.cond_Hs_max));

T = table(repmat({stage}, N_MC, 1), repmat({proc}, N_MC, 1), ...
          repmat(KC, N_MC, 1), repmat(NC, N_MC, 1), repmat(maxit, N_MC, 1), ...
          (1:N_MC).', double(info.captured(:)), info.rank(:), info.n_iter(:), ...
          info.lambda2(:), info.g_inf(:), ...
          info.cond_Hs_min(:), info.cond_Hs_max(:), ...
          info.step_ml(:), info.acc_frac(:), ...
          double(info.cert_pass(:)), double(info.boundary(:)), ...
          double(info.illcond(:)), double(info.nonstationary(:)), ...
          double(gross(:)), info.Chat_coarse(:), info.Chat_final(:), ...
          info.stop_reason(:), info.verdict(:), ...
    'VariableNames', {'stage','processor','K_COARSE','N_CAND','maxit', ...
      'trial','captured','rank','n_iter','lambda2','g_inf', ...
      'cond_Hs_min','cond_Hs_max','step_ml','acc_frac','cert_pass', ...
      'boundary','illcond','nonstationary','gross','Chat_coarse', ...
      'Chat_final','stop_reason','verdict'});
% Estimate columns omega_hat, kappa_hat, r_hat, theta_hat are DELIBERATELY
% ABSENT (E4-b precedent): this is a health probe and the artefact shows it.
% Chat_coarse and Chat_final are objective values, not estimates.
end

function loc_flush(RW, KV)
% Rewrite both CSVs after every run so a fault at rung n preserves 1..n-1.
if ~isempty(RW)
    writetable(vertcat(RW{:}), 'ctA2_pf1_v2_trials.csv');
end
if ~isempty(KV)
    writetable(cell2table(KV, 'VariableNames', {'key','value'}), ...
               'ctA2_pf1_v2_summary.csv');
end
end

function v = loc_get(SC, f)
v = cellfun(@(x) x.(f), SC);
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

function s = loc_yn(t)
if t; s = 'YES'; else; s = 'no'; end
end
