% =========================================================================
% ctA2_pf1e_crosstabs.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-03 (CT-A2), STAGE 0 item
% PF-1e: POST-PROCESSING ONLY. No Monte Carlo, no estimator call, no
% configuration change. Runs in about two seconds.
%
% WHY THIS EXISTS. The second-opinion consultation (Sol, 2026-08-07)
% requested three cross-tabulations that were first computed Claude-side to
% inform the adjudication. Those values were P-CALC and may not enter the
% closure record or the manuscript. The E4 provenance convention applies:
%
%   "When an analysis performed to UNDERSTAND a result turns out to be
%    needed to STATE it, the analysis must be re-executed author-side
%    before it enters any record. The cheap route is almost always
%    post-processing of an existing CSV rather than a rerun."
%
% This script is that re-execution. It reads ctA2_pf1c_exists.csv and
% ctA2_pf1d_trials.csv and recomputes everything from them.
%
% WHAT IT PRODUCES
%   1. CG-1 decomposition of capture failures at K_COARSE = 8, both
%      processors, with a Wilson 95 percent interval on the no-existence
%      share. Sol's correction: 26 versus 23 is a three-trial difference in
%      a sample of 49 and does NOT establish that absence dominates for the
%      matched processor. The interval is the instrument that says so.
%   2. Existence transition tables E8 -> E16 and E16 -> E24, with the two
%      decisive conditionals P(repair) = P(E_hi = 1 | E_lo = 0) and
%      P(loss) = P(E_hi = 0 | E_lo = 1). These separate genuine repair of
%      missing minima from a merely favourable marginal rate.
%   3. Paired matched-versus-mismatched tables for EXISTS and CAPTURED on
%      the identical trials, with McNemar's statistic. The pairing is what
%      makes a modest count difference decisive.
%   4. The MAXIT x captured x cert_pass x gross x boundary table at
%      maxit = 400, which identifies WHICH of the four candidate
%      explanations applies to the residual non-converged trials.
%
% ON THE ITERATION-BUDGET TAIL CHECK. Sol asked for a further diagnostic on
% the four residual MAXIT trials, on the correct observation that four
% trials is exactly 4 percent and could all hide beyond p95. That concern is
% already discharged by data in hand: PF-1d reported the MAXIMUM 200 -> 400
% paired displacement over all 100 matched trials as 8.3597e-03 mainlobes
% in omega and 2.9841e-02 in kappa. A maximum over the superset bounds every
% member of any subset, so no continuation to 800 iterations is warranted.
% Item 4 below supplies the remaining half of the request.
%
% Base MATLAB only. The Wilson interval and McNemar p-value are computed in
% closed form (z = 1.959964; for one degree of freedom the two-sided
% p-value is erfc(sqrt(chi2/2))), because norminv and chi2cdf live in the
% Statistics Toolbox.
%
% Inputs, expected in pwd:
%   ctA2_pf1c_exists.csv, ctA2_pf1d_trials.csv
% Outputs, written to pwd:
%   ctA2_pf1e_console.txt, ctA2_pf1e_crosstabs.csv
%
% MATLAB R2025b. 7-bit ASCII. Provenance class P-RUN.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA2_pf1e_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A2 STAGE 0, PF-1e -- CROSS-TABULATIONS (post-processing only)\n');
fprintf('  Re-executes author-side the analyses requested at the Sol\n');
fprintf('  consultation, so the CG-1 record closes as P-RUN.\n');
fprintf('=====================================================================\n\n');

assert(exist('ctA2_pf1c_exists.csv','file') == 2, ...
       'ctA2_pf1c_exists.csv not found in pwd');
assert(exist('ctA2_pf1d_trials.csv','file') == 2, ...
       'ctA2_pf1d_trials.csv not found in pwd');

E = readtable('ctA2_pf1c_exists.csv');
D = readtable('ctA2_pf1d_trials.csv');
E.processor = string(E.processor);
D.processor = string(D.processor);

PROC = ["matched", "mismatched"];
KV   = {};

%% ========================================================================
%  1. CG-1 DECOMPOSITION AT K_COARSE = 8
% =========================================================================
fprintf('--- 1. CG-1 decomposition of capture failures, K_COARSE = 8 ------\n');
fprintf('  A capture failure is EITHER no qualifying local minimum within\n');
fprintf('  +/-3 cells of the truth, OR one exists and ranks below N_CAND.\n');
fprintf('  These are the two positions recorded as disputed at CG-1.\n\n');

fprintf('  %-11s %6s %8s %8s %8s %8s\n', 'processor', 'fail', 'no-min', ...
        'rk<=1e3', 'rk>1e3', 'noMinFr');
for ip = 1:2
    m  = E(E.processor == PROC(ip) & E.K_COARSE == 8, :);
    ex = logical(m.exists);  c2 = logical(m.captured_NC200);
    c1k = logical(m.captured_NC1000);

    fail    = ~c2;
    n_fail  = sum(fail);
    n_nomin = sum(fail & ~ex);
    n_r1k   = sum(fail &  ex &  c1k);     % exists, recovered by N_CAND=1000
    n_rhi   = sum(fail &  ex & ~c1k);     % exists, ranks beyond 1000
    assert(n_nomin + n_r1k + n_rhi == n_fail, 'decomposition does not close');

    [lo, hi] = loc_wilson(n_nomin, n_fail);
    fprintf('  %-11s %6d %8d %8d %8d %8.4f  Wilson95 [%.3f, %.3f]\n', ...
            PROC(ip), n_fail, n_nomin, n_r1k, n_rhi, n_nomin/n_fail, lo, hi);

    tag = char(PROC(ip));
    KV = loc_kv(KV, [tag '_KC8_n_capfail'],    n_fail);
    KV = loc_kv(KV, [tag '_KC8_n_no_localmin'], n_nomin);
    KV = loc_kv(KV, [tag '_KC8_n_rank_le1000'], n_r1k);
    KV = loc_kv(KV, [tag '_KC8_n_rank_gt1000'], n_rhi);
    KV = loc_kv(KV, [tag '_KC8_nomin_share'],   n_nomin/n_fail);
    KV = loc_kv(KV, [tag '_KC8_nomin_wilson_lo'], lo);
    KV = loc_kv(KV, [tag '_KC8_nomin_wilson_hi'], hi);
end
fprintf('\n  READING. If the Wilson interval contains 0.5 the observed\n');
fprintf('  majority is not established and the honest statement is that BOTH\n');
fprintf('  mechanisms operate, with absence the slightly larger OBSERVED\n');
fprintf('  component. If it excludes 0.5, absence dominates.\n\n');

%% ========================================================================
%  2. EXISTENCE TRANSITIONS WITH K_COARSE
% =========================================================================
fprintf('--- 2. Existence transitions -------------------------------------\n');
fprintf('  P(repair) = P(E_hi = 1 | E_lo = 0): missing minima CREATED by the\n');
fprintf('              richer detection surface.\n');
fprintf('  P(loss)   = P(E_hi = 0 | E_lo = 1): minima DESTROYED by it.\n');
fprintf('  A large P(repair) with a small P(loss) is genuine repair. Similar\n');
fprintf('  values in both directions would indicate only a marginal-rate\n');
fprintf('  shift on a noise-driven surface.\n\n');

PAIRS = [8 16; 16 24];
fprintf('  %-11s %-10s %6s %6s %6s %6s %10s %10s\n', 'processor', 'pair', ...
        'n00', 'n01', 'n10', 'n11', 'P(repair)', 'P(loss)');
for ip = 1:2
    for ipr = 1:size(PAIRS,1)
        klo = PAIRS(ipr,1);  khi = PAIRS(ipr,2);
        a = logical(E.exists(E.processor == PROC(ip) & E.K_COARSE == klo));
        b = logical(E.exists(E.processor == PROC(ip) & E.K_COARSE == khi));
        n00 = sum(~a & ~b);  n01 = sum(~a &  b);
        n10 = sum( a & ~b);  n11 = sum( a &  b);
        p_rep = n01/max(n00+n01, 1);
        p_los = n10/max(n10+n11, 1);
        fprintf('  %-11s %2d->%-6d %6d %6d %6d %6d %10.3f %10.3f\n', ...
                PROC(ip), klo, khi, n00, n01, n10, n11, p_rep, p_los);
        tag = sprintf('%s_E%d_to_E%d_', char(PROC(ip)), klo, khi);
        KV = loc_kv(KV, [tag 'n00'], n00);   KV = loc_kv(KV, [tag 'n01'], n01);
        KV = loc_kv(KV, [tag 'n10'], n10);   KV = loc_kv(KV, [tag 'n11'], n11);
        KV = loc_kv(KV, [tag 'p_repair'], p_rep);
        KV = loc_kv(KV, [tag 'p_loss'],   p_los);
    end
end
fprintf('\n  NOTE. A nonzero P(loss) means the effect is NOT monotone per\n');
fprintf('  trial: the local-minimum structure is noise-driven, so "more\n');
fprintf('  detection subcarriers create basins" is a statement about RATES,\n');
fprintf('  not about individual realisations. Record it that way.\n\n');

%% ========================================================================
%  3. PAIRED MATCHED VERSUS MISMATCHED
% =========================================================================
fprintf('--- 3. Paired matched vs mismatched, identical trials ------------\n');
fprintf('  Both processors see the SAME eigenvector stack, so a paired table\n');
fprintf('  isolates the effect of the assumed manifold. McNemar uses only the\n');
fprintf('  discordant cells, which is what makes a modest count difference\n');
fprintf('  decisive. Two-sided p from erfc(sqrt(chi2/2)), one d.o.f.\n\n');

fprintf('  %-16s %6s %6s %6s %6s %10s %12s\n', 'quantity', 'M0X0', 'M0X1', ...
        'M1X0', 'M1X1', 'chi2', 'p');
FLD = {'exists', 'captured_NC200'};
LAB = {'EXISTS', 'CAPTURED(200)'};
for ifl = 1:2
    a = logical(E.(FLD{ifl})(E.processor == PROC(1) & E.K_COARSE == 8));
    b = logical(E.(FLD{ifl})(E.processor == PROC(2) & E.K_COARSE == 8));
    n00 = sum(~a & ~b);  n01 = sum(~a &  b);
    n10 = sum( a & ~b);  n11 = sum( a &  b);
    [chi2, pv] = loc_mcnemar(n10, n01);
    fprintf('  %-16s %6d %6d %6d %6d %10.4f %12.2e\n', ...
            LAB{ifl}, n00, n01, n10, n11, chi2, pv);
    tag = ['paired_' FLD{ifl} '_'];
    KV = loc_kv(KV, [tag 'n_M1X0'], n10);
    KV = loc_kv(KV, [tag 'n_M0X1'], n01);
    KV = loc_kv(KV, [tag 'mcnemar_chi2'], chi2);
    KV = loc_kv(KV, [tag 'mcnemar_p'], pv);
end
fprintf('\n  M1X0 counts trials where the matched processor succeeds and the\n');
fprintf('  mismatched one fails; M0X1 is the reverse. A large asymmetry is\n');
fprintf('  the paired evidence for degraded threshold-region robustness.\n');
fprintf('  It does NOT establish a threshold SHIFT of any particular size:\n');
fprintf('  that requires resolving the transition, which the sweep grid does.\n\n');

%% ========================================================================
%  4. RESIDUAL NON-CONVERGENCE AT maxit = 400
% =========================================================================
fprintf('--- 4. MAXIT trials at maxit = 400 -------------------------------\n');
fprintf('  Four candidate explanations were put forward: nearly stationary\n');
fprintf('  but narrowly missing the formal rule; still moving materially;\n');
fprintf('  stalled at a boundary or projected step; or converging inside an\n');
fprintf('  already-wrong basin. The columns below discriminate among them.\n');
fprintf('  "Still moving" is excluded independently by the PF-1d maximum\n');
fprintf('  displacement, 8.3597e-03 (omega) and 2.9841e-02 (kappa) mainlobes\n');
fprintf('  over ALL trials, which bounds every subset.\n\n');

fprintf('  %-11s %6s %8s %10s %8s %10s %14s\n', 'processor', 'nMAXIT', ...
        'captured', 'cert_pass', 'gross', 'boundary', 'lambda2 max');
for ip = 1:2
    d = D(D.processor == PROC(ip) & D.maxit == 400, :);
    mi = d(string(d.stop_reason) == "MAXIT", :);
    n = height(mi);
    if n == 0
        fprintf('  %-11s %6d   (none)\n', PROC(ip), 0);
        continue;
    end
    fprintf('  %-11s %6d %8d %10d %8d %10d %14.4e\n', PROC(ip), n, ...
            sum(mi.captured), sum(mi.cert_pass), sum(mi.gross), ...
            sum(mi.boundary), max(mi.lambda2));
    tag = ['maxit400_' char(PROC(ip)) '_'];
    KV = loc_kv(KV, [tag 'n_MAXIT'],      n);
    KV = loc_kv(KV, [tag 'n_captured'],   sum(mi.captured));
    KV = loc_kv(KV, [tag 'n_cert_pass'],  sum(mi.cert_pass));
    KV = loc_kv(KV, [tag 'n_gross'],      sum(mi.gross));
    KV = loc_kv(KV, [tag 'n_boundary'],   sum(mi.boundary));
    KV = loc_kv(KV, [tag 'lambda2_max'],  max(mi.lambda2));
    KV = loc_kv(KV, [tag 'rate'],         n/height(d));
    [lo, hi] = loc_wilson(n, height(d));
    KV = loc_kv(KV, [tag 'rate_wilson_lo'], lo);
    KV = loc_kv(KV, [tag 'rate_wilson_hi'], hi);
    fprintf('               MAXIT rate %.4f, Wilson95 [%.4f, %.4f]\n', ...
            n/height(d), lo, hi);
end
fprintf('\n  REPORTING RULE, binding. These trials are NONSTATIONARY by the\n');
fprintf('  definition in the stopping rule. Neither a small Newton decrement\n');
fprintf('  nor a passing model-free certificate overrides that. Their outputs\n');
fprintf('  REMAIN in the primary all-trial MSE, but the estimator must never\n');
fprintf('  be described as having converged in all trials.\n\n');

%% ========================================================================
%  CSV
% =========================================================================
writetable(cell2table(KV, 'VariableNames', {'key','value'}), ...
           'ctA2_pf1e_crosstabs.csv');
fprintf('CSV written: ctA2_pf1e_crosstabs.csv\n');
fprintf('All values above are P-RUN and may enter the closure record.\n');
fprintf('=====================================================================\n');
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function [lo, hi] = loc_wilson(k, n)
% Wilson score interval, 95 percent. Closed form; norminv is Statistics
% Toolbox. Preferred over the normal approximation because n is small and
% p can sit near an endpoint.
z = 1.959963984540054;
if n == 0; lo = NaN; hi = NaN; return; end
p  = k/n;
d  = 1 + z^2/n;
c  = (p + z^2/(2*n))/d;
h  = (z/d)*sqrt(p*(1-p)/n + z^2/(4*n^2));
lo = max(0, c - h);
hi = min(1, c + h);
end

function [chi2, pv] = loc_mcnemar(b, c)
% McNemar without continuity correction, plus the two-sided p-value for one
% degree of freedom: p = erfc(sqrt(chi2/2)). erfc is base MATLAB.
if (b + c) == 0
    chi2 = 0;  pv = 1;  return;
end
chi2 = (b - c)^2/(b + c);
pv   = erfc(sqrt(chi2/2));
end

function KV = loc_kv(KV, key, val)
KV(end+1, :) = {key, val};
end
