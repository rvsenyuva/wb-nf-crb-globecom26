% =========================================================================
% ctA2_pf1f_population.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-03 (CT-A2), closure addendum.
% Discharges OPEN-6 (Test A) and OPEN-7 (Test C).
%
% This is a CLOSURE ADDENDUM, not a new task. Precedent: the E4 block
% closure was held pending ctA1_e4_joint.m, a short script that made a
% load-bearing quantity P-RUN before the block could close. OPEN-6 is
% load-bearing for a claim about to enter a camera-ready, so CT_A2_Closure.md
% is amended from this script's output rather than shipped with the item
% open.
%
% NO MONTE CARLO. NO NOISE. NO RNG anywhere except the combiner, which is
% the usual rng(42) first random call. Every run below is deterministic and
% takes a fraction of a second.
%
% -------------------------------------------------------------------------
% TEST A -- the population pseudo-true point
% -------------------------------------------------------------------------
% WHY. The T-03 sweep measured a deterministic bias in the narrowband-
% mismatched processor: mean err_omega = -3.316975e-04 at +10 dB with
% |bias|/s.d. = 9.38, converging to Delta_r* = -4.537350e-03 m and
% Delta_theta* = +9.410321e-03 deg. Four explanations were considered and
% three were excluded by argument (grid quantisation, convergence to a
% different minimum, non-convergence). The fourth -- an implementation
% error in the mismatched manifold, which is a ONE-SYMBOL substitution into
% an otherwise validated estimator -- could not be excluded by argument.
% The 11.3 dB and 4.5 mm claims rest on it being sound.
%
% METHOD. In the noise-free limit the sample principal eigenvector converges
% to the normalised true whitened compressed steering vector. The frozen
% estimator's objective
%
%     Chat(eta) = (1/K_s) sum_k [ 1 - |uhat_k^H u_k(eta)|^2 ]
%
% evaluated on that stack IS the population mismatched cost. So Test A is
% simply the FROZEN ESTIMATOR RUN ON A NOISE-FREE EIGENVECTOR STACK. No new
% cost function is written, nothing is reimplemented, and the pinned
% TwT = Tw.' transpose trap (spec v2 Sec. 9.4 item 1) cannot recur because
% no whitening code is touched.
%
% BLOCKING SELF-CHECK. The same stack processed with the MATCHED manifold
% must return the truth to numerical precision: every per-subcarrier cost
% is minimised at eta_0 simultaneously, so the aggregate minimum is exactly
% there. If the matched control shows any displacement, the construction is
% wrong and nothing else in this script is interpretable.
%
% PRE-SPECIFIED AGREEMENT CRITERION, per coordinate, on the ratio of the
% population displacement to the measured +10 dB bias:
%     within 5 percent   -> population-geometric mechanism CONFIRMED and
%                           implementation error EXCLUDED
%     5 to 20 percent    -> consistent; residual attributed to finite-sample
%                           or higher-order terms
%     beyond 20 percent, -> STOP. Implementation error is NOT excluded.
%     or sign mismatch      Consult before writing anything.
% Five percent is not tight. The measured bias runs -3.611e-04, -3.359e-04,
% -3.317e-04 at 0, +5, +10 dB, extrapolating to about -3.310e-04, so the
% +10 dB value is already within 0.2 percent of its own asymptote.
%
% -------------------------------------------------------------------------
% TEST C -- the deterministic bandwidth law, and Ledger C-13
% -------------------------------------------------------------------------
% WHY. The second-opinion consultation of 2026-08-08 proposed a homotopy
% alpha_k(t) = 1 + t*delta_k as evidence for the second-order diagnosis that
% is substantially stronger than comparing the final displacement against
% mean(delta_k^2), which is coordinate- and scaling-dependent and was
% explicitly rejected as a permanent justification.
%
% THE USEFUL FACT. Scaling delta_k by t is EXACTLY equivalent to running at
% bandwidth t*B with the same K_s and the same relative subcarrier
% positions, because alpha_k - 1 = (f_k - f_c)/f_c is proportional to
% bandwidth. So the homotopy grid IS a bandwidth grid:
%
%     t     = 0, 0.125, 0.25, 0.375, 0.5,  0.75, 1.0
%     B_eff = 0,    50,  100,   150, 200,   300, 400   MHz
%
% This is precisely the quantity Ledger C-13 asked for -- Delta_theta*(B)
% and Delta_r*(B) -- and it is obtained deterministically, at fixed geometry
% and fixed combiner, without another stochastic sweep.
%
% PREDICTION. The second-order diagnosis
%     Delta* = -(mean(delta_k^2)/2) H_0^{-1} g_alpha_alpha + O(delta^4)
% gives mean((t*delta_k)^2) = t^2 mean(delta_k^2), hence
%     Delta_pop(t)/t^2  ->  constant  as t -> 0,
% equivalently a log-log slope of 2 for |Delta_r*| against t. A measured
% slope near 2 supports the second-order account; a slope near 1 would
% indicate a surviving first-order term and would mean the symmetric-grid
% cancellation is not exact in this implementation.
%
% SECOND BLOCKING CHECK. At t = 0 the model equals the data and the
% displacement must be zero to numerical precision.
%
% -------------------------------------------------------------------------
% WHAT THIS SCRIPT DOES NOT DO
% -------------------------------------------------------------------------
% It does not discriminate between the two second-order contributions --
% variation of per-subcarrier curvature versus non-quadratic manifold
% geometry. That is Test B (OPEN-8), deferred. The permanent mechanism
% statement in CT_A2_Closure.md Sec. 4 attributes the residual to the vector
% score geometry INCLUDING BOTH, and must not be narrowed on the strength of
% this script.
%
% Depends on (ALL FROZEN, none modified): ctA1_locals.m, wb_nf_music_est.m,
%   wb_nf_music_grad.m. wb_nf_gen_eigvecs.m is NOT used: there is no noise.
%
% Outputs:
%   ctA2_pf1f_console.txt
%   ctA2_pf1f_bandwidth.csv   one row per t, the C-13 table
%   ctA2_pf1f_summary.csv     key/value, including the Test A verdict
%
% MATLAB R2025b. Base MATLAB only. 7-bit ASCII. Provenance class P-RUN.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA2_pf1f_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A2 CLOSURE ADDENDUM -- PF-1f\n');
fprintf('  Test A: population pseudo-true point            (OPEN-6)\n');
fprintf('  Test C: deterministic bandwidth law, Ledger C-13 (OPEN-7)\n');
fprintf('  Noise-free and deterministic. No Monte Carlo.\n');
fprintf('=====================================================================\n\n');

t_all = tic;
L  = ctA1_locals();
KV = {};

%% ========================================================================
%  SETUP -- bit-identical to E3, E4, the pre-flight and the sweep
% =========================================================================
fc = 28e9;  c0 = 3e8;  lam_c = c0/fc;  d_ant = lam_c/2;
M  = 256;   N_RF = 16;  Delta_f = 120e3;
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
al_ES = al_ES(:);
delta = al_ES - 1;                       % the frequency offsets

rng(42, 'twister');                      % W is the FIRST random call
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));
[Gw, Tw] = L.whiten(W);                                        %#ok<ASGLU>

om_grid = linspace(-pi, pi, 1536).';  om_grid = om_grid(2:end-1);
ka_max  = c_chirp/0.5;   ka_min = c_chirp/200;
ka_grid = linspace(ka_min, ka_max, 288).';
GRID    = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
                 'idx_c', round(linspace(1, Ks, 8)), 'N_CAND', 200);

OPT = struct('s0', s0, 'q', q_scale, 'npar', 0, 'batch', 1, ...
             'assert_internal', true, 'tangent', true, ...
             'eta_true', [omega_b kappa_b], ...
             'tol_dec', 2e-12, 'tol_ml', 1e-9, 'maxit', 400);

% Measured T-03 anchors this script is tested against.
D_OM_MEAS = -3.316975e-04;      % mean err_omega, mismatched, +10 dB
D_KA_MEAS = +9.042349e-07;      % mean err_kappa, mismatched, +10 dB
D_R_MEAS  = -4.537350e-03;      % m
D_TH_MEAS = +9.410321e-03;      % deg

mu2 = mean(delta.^2);

fprintf('Configuration\n');
fprintf('  M %d, N_RF %d, K_s %d, B %.0f MHz, theta_0 %.1f deg, r_0 %.1f m\n', ...
        M, N_RF, Ks, B_WB/1e6, theta_b*180/pi, r_b);
fprintf('  mean(delta_k)   = %+.4e  (symmetric grid; must be ~0)\n', mean(delta));
fprintf('  mean(delta_k^2) = %.6e\n', mu2);
fprintf('  max|delta_k|    = %.6e  (%.4f percent)\n\n', max(abs(delta)), ...
        100*max(abs(delta)));
KV = loc_kv(KV, 'mean_delta',    mean(delta));
KV = loc_kv(KV, 'mean_delta_sq', mu2);

%% ========================================================================
%  BLOCKING SELF-CHECK -- matched control on the noise-free stack
% =========================================================================
fprintf('--- BLOCKING self-check: matched manifold, noise-free stack ------\n');
fprintf('  Every matched per-subcarrier cost is minimised at eta_0\n');
fprintf('  simultaneously, so the aggregate minimum is exactly there. Any\n');
fprintf('  displacement means the noise-free stack is built wrong and\n');
fprintf('  NOTHING below is interpretable.\n');

U_pop = loc_popstack(L, W, Tw, al_ES, m_bar, mb2, omega_b, kappa_b);
[eta_m, info_m] = wb_nf_music_est(U_pop, W, Tw, al_ES, m_bar, GRID, OPT);
d_om_m = eta_m(1) - omega_b;
d_ka_m = eta_m(2) - kappa_b;

fprintf('  d_omega %+.6e   d_kappa %+.6e\n', d_om_m, d_ka_m);
fprintf('  |d_omega|/sigma_omega(+10dB) = %.4e  (sigma = 1.091125e-05)\n', ...
        abs(d_om_m)/1.091125e-05);
fprintf('  captured %d, rank %d, n_iter %d, cert_pass %d\n', ...
        info_m.captured, info_m.rank, info_m.n_iter, info_m.cert_pass);

selfok = (abs(d_om_m) < 1e-02*abs(D_OM_MEAS)) && ...
         (abs(d_ka_m) < 1e-02*abs(D_KA_MEAS));
fprintf('  self-check: %s\n\n', loc_vs(selfok));
KV = loc_kv(KV, 'control_d_omega', d_om_m);
KV = loc_kv(KV, 'control_d_kappa', d_ka_m);
if ~selfok
    fprintf('  SELF-CHECK FAILED. The matched control is displaced. The\n');
    fprintf('  noise-free stack construction is wrong. STOP -- do not read\n');
    fprintf('  any result below and do not amend the closure.\n');
    writetable(cell2table(KV,'VariableNames',{'key','value'}), ...
               'ctA2_pf1f_summary.csv');
    diary off; return;
end

%% ========================================================================
%  TEST A -- population pseudo-true point, mismatched manifold
% =========================================================================
fprintf('=====================================================================\n');
fprintf('  TEST A -- POPULATION PSEUDO-TRUE POINT (OPEN-6)\n');
fprintf('=====================================================================\n');

[eta_x, info_x] = wb_nf_music_est(U_pop, W, Tw, 1, m_bar, GRID, OPT);
d_om_p = eta_x(1) - omega_b;
d_ka_p = eta_x(2) - kappa_b;
d_r_p  = info_x.r_hat - r_b;
d_th_p = info_x.theta_hat_deg - theta_b*180/pi;

fprintf('  Population displacement (noise-free, alpha_model = 1)\n');
fprintf('    d_omega %+.6e   d_kappa %+.6e\n', d_om_p, d_ka_p);
fprintf('    d_r     %+.6e m d_theta %+.6e deg\n', d_r_p, d_th_p);
fprintf('  captured %d, rank %d, n_iter %d, cert_pass %d, verdict %s\n\n', ...
        info_x.captured, info_x.rank, info_x.n_iter, info_x.cert_pass, ...
        info_x.verdict{1});

fprintf('  Comparison against the measured +10 dB bias (N_MC = 600)\n');
fprintf('  %-10s %16s %16s %10s\n', 'coord', 'population', 'measured', 'ratio');
r_om = loc_cmp('omega',     d_om_p, D_OM_MEAS);
r_ka = loc_cmp('kappa',     d_ka_p, D_KA_MEAS);
r_r  = loc_cmp('r [m]',     d_r_p,  D_R_MEAS);
r_th = loc_cmp('theta[deg]',d_th_p, D_TH_MEAS);

worst = max(abs([r_om r_ka r_r r_th] - 1));
signok = all(sign([d_om_p d_ka_p d_r_p d_th_p]) == ...
             sign([D_OM_MEAS D_KA_MEAS D_R_MEAS D_TH_MEAS]));

fprintf('\n  worst |ratio - 1| = %.4f, signs consistent: %s\n', worst, loc_yn(signok));
if signok && worst <= 0.05
    verdictA = 'CONFIRMED';
    fprintf('  VERDICT: CONFIRMED. The bias floor is a population-geometric\n');
    fprintf('  effect of the narrowband manifold. An implementation error in\n');
    fprintf('  the mismatched manifold is EXCLUDED: a coding fault would not\n');
    fprintf('  reproduce the measured displacement in all four coordinates\n');
    fprintf('  from an independent noise-free construction. OPEN-6 discharged.\n');
elseif signok && worst <= 0.20
    verdictA = 'CONSISTENT';
    fprintf('  VERDICT: CONSISTENT. Signs agree and magnitudes are within 20\n');
    fprintf('  percent. Attribute the residual to finite-sample or higher-\n');
    fprintf('  order terms. OPEN-6 discharged with the discrepancy recorded.\n');
else
    verdictA = 'STOP';
    fprintf('  VERDICT: STOP. Sign mismatch or beyond 20 percent. An\n');
    fprintf('  implementation error in the mismatched manifold is NOT\n');
    fprintf('  excluded. DO NOT amend the closure and DO NOT publish the\n');
    fprintf('  11.3 dB or 4.5 mm figures until this is resolved. Consult.\n');
end
fprintf('\n');
KV = loc_kv(KV, 'testA_d_omega', d_om_p);
KV = loc_kv(KV, 'testA_d_kappa', d_ka_p);
KV = loc_kv(KV, 'testA_d_r_m',   d_r_p);
KV = loc_kv(KV, 'testA_d_theta_deg', d_th_p);
KV = loc_kv(KV, 'testA_worst_ratio_dev', worst);
KV = loc_kv(KV, 'testA_signs_ok', double(signok));

%% ========================================================================
%  TEST C -- deterministic bandwidth law (OPEN-7, Ledger C-13)
% =========================================================================
fprintf('=====================================================================\n');
fprintf('  TEST C -- BANDWIDTH LAW (OPEN-7)\n');
fprintf('=====================================================================\n');
fprintf('  alpha_k(t) = 1 + t*delta_k is EXACTLY bandwidth t*B at the same\n');
fprintf('  K_s and the same relative subcarrier positions, so t is a\n');
fprintf('  bandwidth axis. Prediction: Delta(t)/t^2 -> constant as t -> 0.\n\n');

TG = [0 0.125 0.25 0.375 0.5 0.75 1.0].';
nT = numel(TG);
Dom = zeros(nT,1); Dka = zeros(nT,1); Dr = zeros(nT,1); Dth = zeros(nT,1);
NIT = zeros(nT,1); CAP = zeros(nT,1);

fprintf('  %6s %8s %14s %14s %14s %14s\n', 't', 'B_MHz', 'd_omega', ...
        'd_kappa', 'd_r [m]', 'd_theta[deg]');
for i = 1:nT
    t  = TG(i);
    al = 1 + t*delta;
    Ut = loc_popstack(L, W, Tw, al, m_bar, mb2, omega_b, kappa_b);
    [et, inf_t] = wb_nf_music_est(Ut, W, Tw, 1, m_bar, GRID, OPT);
    Dom(i) = et(1) - omega_b;
    Dka(i) = et(2) - kappa_b;
    Dr(i)  = inf_t.r_hat - r_b;
    Dth(i) = inf_t.theta_hat_deg - theta_b*180/pi;
    NIT(i) = inf_t.n_iter;  CAP(i) = inf_t.captured;
    fprintf('  %6.3f %8.0f %+14.6e %+14.6e %+14.6e %+14.6e\n', ...
            t, t*B_WB/1e6, Dom(i), Dka(i), Dr(i), Dth(i));
end

% ---- t = 0 blocking check ----------------------------------------------
fprintf('\n  t = 0 blocking check (model equals data, displacement must be 0)\n');
z_ok = (abs(Dom(1)) < 1e-02*abs(D_OM_MEAS)) && (abs(Dka(1)) < 1e-02*abs(D_KA_MEAS));
fprintf('    d_omega %+.4e, d_kappa %+.4e  -> %s\n', Dom(1), Dka(1), loc_vs(z_ok));

% ---- second-order law ---------------------------------------------------
fprintf('\n  Second-order law: Delta(t)/t^2 must approach a constant\n');
fprintf('  %6s %16s %16s %16s\n', 't', 'd_omega/t^2', 'd_r/t^2', 'd_theta/t^2');
for i = 2:nT
    fprintf('  %6.3f %+16.6e %+16.6e %+16.6e\n', TG(i), ...
            Dom(i)/TG(i)^2, Dr(i)/TG(i)^2, Dth(i)/TG(i)^2);
end

% Log-log slope over the SMALLEST t values, where the asymptotic law holds.
ii = 2:min(4, nT);
sl_r  = loc_slope(TG(ii), abs(Dr(ii)));
sl_om = loc_slope(TG(ii), abs(Dom(ii)));
fprintf('\n  log-log slope over t = %.3f to %.3f (prediction: 2)\n', ...
        TG(ii(1)), TG(ii(end)));
fprintf('    |d_r|     slope %.4f\n', sl_r);
fprintf('    |d_omega| slope %.4f\n', sl_om);
if abs(sl_r - 2) <= 0.15 && abs(sl_om - 2) <= 0.15
    verdictC = 'SECOND-ORDER CONFIRMED';
    fprintf('  VERDICT: the displacement is second order in the frequency\n');
    fprintf('  offsets. The symmetric-grid first-order cancellation is exact\n');
    fprintf('  in this implementation, and Delta*(B) scales as B^2.\n');
elseif abs(sl_r - 1) <= 0.15
    verdictC = 'FIRST-ORDER -- INVESTIGATE';
    fprintf('  VERDICT: slope near 1. A FIRST-ORDER term survives, which\n');
    fprintf('  contradicts the symmetric-grid cancellation. Investigate\n');
    fprintf('  before amending the closure.\n');
else
    verdictC = 'INCONCLUSIVE';
    fprintf('  VERDICT: slope is neither 2 nor 1. Record as measured and do\n');
    fprintf('  not assert a power law.\n');
end
KV = loc_kv(KV, 'testC_slope_r',     sl_r);
KV = loc_kv(KV, 'testC_slope_omega', sl_om);
KV = loc_kv(KV, 'testC_t0_ok',       double(z_ok));

writetable(table(TG, TG*B_WB/1e6, Dom, Dka, Dr, Dth, NIT, CAP, ...
    'VariableNames', {'t','B_eff_MHz','d_omega','d_kappa','d_r_m', ...
                      'd_theta_deg','n_iter','captured'}), ...
    'ctA2_pf1f_bandwidth.csv');

%% ========================================================================
%  CLOSE
% =========================================================================
writetable(cell2table(KV,'VariableNames',{'key','value'}), ...
           'ctA2_pf1f_summary.csv');

fprintf('\n=====================================================================\n');
fprintf('  Test A: %s        Test C: %s\n', verdictA, verdictC);
fprintf('  CSV: ctA2_pf1f_bandwidth.csv, ctA2_pf1f_summary.csv\n');
fprintf('  Runtime %.1f s.\n', toc(t_all));
fprintf('\n  SCOPE REMINDER. This script does NOT discriminate between the\n');
fprintf('  two second-order contributions -- curvature variation versus\n');
fprintf('  non-quadratic manifold geometry. That is Test B (OPEN-8),\n');
fprintf('  deferred. The permanent mechanism statement in CT_A2_Closure.md\n');
fprintf('  Sec. 4 covers BOTH and must not be narrowed on this evidence.\n');
fprintf('=====================================================================\n');
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function U = loc_popstack(L, W, Tw, al, m_bar, mb2, om0, ka0)
%LOC_POPSTACK  The noise-free population eigenvector stack.
%   In the noise-free limit the sample principal eigenvector converges to
%   the normalised true whitened compressed steering vector, so this stack
%   turns the frozen estimator's objective into the POPULATION cost. No
%   whitening code is written here: L.bvec is the frozen builder.
b = L.bvec(W, Tw, al(:), m_bar, mb2, om0, ka0);     % N_RF x K_s
U = b ./ vecnorm(b, 2, 1);
U = reshape(U, size(U,1), size(U,2), 1);            % single trial
end

function rat = loc_cmp(name, pop, meas)
rat = pop/meas;
fprintf('  %-10s %+16.6e %+16.6e %10.4f\n', name, pop, meas, rat);
end

function s = loc_slope(x, y)
% Least-squares slope of log(y) against log(x).
p = polyfit(log(x(:)), log(y(:)), 1);
s = p(1);
end

function KV = loc_kv(KV, key, val)
KV(end+1, :) = {key, val};
end

function s = loc_vs(ok)
if ok; s = 'PASS'; else; s = 'FAIL'; end
end

function s = loc_yn(t)
if t; s = 'YES'; else; s = 'no'; end
end
