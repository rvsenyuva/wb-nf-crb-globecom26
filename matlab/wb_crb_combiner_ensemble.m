% =========================================================================
% wb_crb_combiner_ensemble.m
% =========================================================================
% T-12d Part 2 -- COMBINER-ENSEMBLE FALSIFICATION OF THE D-INVARIANCE
% MODEL, plus Part 2b.4 (the uncompressed W = I anchor).
%
% PURPOSE
%
% T-12c established, at 4.2e-15 dB, that
%
%     Delta_PC(K_s) = 10*log10[ K_s * w(rho_k) / w(rho_0) ],
%     w(rho) = rho^2/(1+rho)
%
% is an identity for the repeated-centre construction, and proposed that
% the measured geometric residual Delta_GD is convention-dependent only
% because the repeated-centre reference is evaluated at q_c while the
% wideband ensemble has a different q_k spectrum. Correcting for that,
%
%     contribution = 10*log10( E_k[w(t*q_k)] / w(t*q_c) ),
%     D            = Delta_GD - contribution
%
% collapsed a 0.5309 dB spread across twelve rows to 0.0304 dB.
%
% Every one of those twelve rows used ONE combiner (seed 42), ONE
% bandwidth (400 MHz) and ONE operating point. D was extracted from the
% very data it now explains, and the mechanism was proposed AFTER the
% data were seen. This script is the first genuine falsification test.
%
% DESIGN POINTS (author-approved 2026-08-20 as E1-E10, before writing)
%
%   E1. Two scripts. This one covers Part 2 and 2b.4. A separate script
%       covers 2b.1 (J_dir / J_rad isolation) and 2b.2 (normalised
%       information matrix C_J), which need new d log q_k / dx derivative
%       machinery. Splitting keeps a bug there from contaminating the
%       ensemble. Part 2b.3 is already closed by
%       wb_crb_headline_certify.m Section 6B.
%
%   E2. Draws: N_DRAW = 50, seeds = [42, 10001:10049], constructed with
%       RandStream('mt19937ar','Seed',seed) and rand(s,M,N_RF) as the
%       FIRST consumer -- copied verbatim from stageA_s0_audit.m L290-291,
%       NOT from the rng() idiom, so the draws are a strict subset of
%       Stage A's 385-draw ensemble and reproduce it bit-for-bit.
%
%   E3. Conditions: B in {100,400,800} MHz (K = 833, 3333, 6667) x
%       K_s in {512, K} x convention in {standard, fixed_energy} = 12 per
%       draw, each evaluated on BOTH inverse paths (pipeline pinv 1e-6 and
%       full backslash). Bandwidths 100/800 rather than the starter
%       prompt's suggested 200/800, because Stage A ran 100/400/800 and
%       choosing 200 would forfeit a 385-draw external reference and a
%       seed-42 anchor at that bandwidth. Author-approved deviation.
%
%   E4. Per-subcarrier FIM reuse. round(linspace(1,K,512)) is a subset of
%       1:K, so under the STANDARD convention (p_k = p, independent of
%       K_s) all K per-subcarrier FIMs are built once and both K_s
%       conditions sum from the same array, guaranteeing bit-identical
%       summands. Under FIXED ENERGY p_k = p/K_s depends on K_s, so the
%       two conditions are built separately. No reuse is possible there
%       and none is attempted.
%
%   E5. GATE E1 -- Stage A reproduction, HARD ERROR. For all 50 draws at
%       all 3 bandwidths, at K_s = 512 standard convention, this script's
%       Delta_GD must reproduce stageA_A2_ensemble.csv column G_pub_dB on
%       the pipeline path and G_exact_dB on the full-inverse path. 300
%       comparisons at 1e-9 dB. Note the definitional identity that makes
%       this valid: Stage A's Jdd = loc_fim_wb(..., ones(size(al)), ...)
%       is K_s identical alpha = 1 copies at full power, i.e. exactly the
%       repeated-centre construction under the standard convention, so
%       G_pub = Total_dB - Delta_PC^std = Delta_GD.
%
%   E6. GATE E2 -- T-12c reproduction, HARD ERROR. Draw 1 (seed 42) at
%       B = 400 MHz must reproduce the four T-12c D values and q_c.
%
%   E7. GATE E3 -- P-A identity, REPORTED not halting, per the sprint
%       convention that only Gate 0 halts.
%
%   E8. Part 2b.4 promoted from optional to required. At W = I_M with
%       N_RF = M, Q = I so q_k = a_k^H a_k = M EXACTLY for every k. Hence
%       CV(q_k) = 0 and contribution = 0 identically, so D = Delta_GD with
%       no correction to subtract. GATE E4 asserts |contribution| < 1e-12
%       as an algebraic check. This is the cleanest available test of
%       whether D is a compression-induced or a geometric quantity.
%
%   E9. P-C's regression runs PER CONDITION across draws. A pooled fit is
%       also reported but is labelled as inflated: between-condition
%       variance in `contribution` would manufacture a high R^2 that is
%       not a test of anything.
%
%  E10. 7-bit ASCII. Verbatim helper reuse. No KB uploads.
%
% PRE-REGISTERED PREDICTIONS (recorded in writing before the run)
%
%   P-A. The Delta_PC closed form holds per draw at < 1e-9 dB with that
%        draw's own measured rho_0 and full inverses. Both consultants
%        confirm this is an IDENTITY, so a failure means the code is
%        wrong, not the model.
%
%   P-B. NOT SCORED. Stage A already measured Delta_GD over 385 draws at
%        these three bandwidths (B=400: mean +0.1567, sd 0.7667, positive
%        in 54.29%). Our 50 draws are a SUBSET of that ensemble, so
%        reproducing those moments is arithmetic, not evidence. The
%        values are printed for context and explicitly not counted as a
%        confirmation.
%
%   P-C. Regressing Delta_GD^(m) = beta_0 + beta_1*contribution^(m) over
%        draws within a condition, beta_1 is not distinguishable from +1
%        and beta_0 estimates D. Report slope with bootstrap CI, R^2, and
%        a bootstrap CI for Var(D)/Var(Delta_GD). Content check: if D
%        were constant across combiners then sd(contribution) must itself
%        be about 0.77 dB at B = 400 MHz, which is a large spread for a
%        term equal to -0.659 dB at seed 42. Genuinely open.
%
%   P-D. The SIGNED contribution correlates POSITIVELY with Delta_GD,
%        slope +1. Sign convention verified directly in
%        wb_crb_qk_export.m L400/L414 before writing this script:
%        contr = 10*log10(Ew/wc) and D = Delta_GD - contr, so
%        Delta_GD = D + contribution. v1 of the starter prompt had this
%        backwards; v2 corrected it and the code agrees with v2.
%
%   P-E. Within-combiner paired prediction,
%        Delta_GD(j,a) - Delta_GD(j,b) ~= contribution(j,a) -
%        contribution(j,b), which cancels the unknown D_j WITHOUT fitting
%        it. Each axis has its OWN expected residual and must be scored
%        against that, not against zero (seed-42 values):
%           convention axis, K_s=512   : 0.008318 dB
%           convention axis, K_s=3333  : 0.010346 dB
%           K_s axis, standard         : 0.002166 dB
%           K_s axis, fixed energy     : 0.004194 dB
%           bandwidth axis             : OPEN -- this is the test
%
%   P-F. Held-out. Estimate D_j from ONE condition (B=400, K_s=512,
%        standard) and predict all eleven others for that combiner with
%        NO refitting. Benchmark: T-12c's in-sample spread was 0.0304 dB
%        at one combiner and one bandwidth.
%
%   P-G. Bandwidth discriminator. Working on the linear gain
%        g = 10^(D/10) - 1, with g(400) = 0.36707 from D = 1.35752:
%           H-const (D a geometry constant): D(100)=1.358, D(800)=1.358
%           H-disp  (g scales as B^2, Flash): D(100)=0.099, D(800)=3.924
%        Flash's own W = I formula evaluates to 7.386e-05 dB, not the
%        3e-04 dB it states, so H-disp is being TESTED, not adopted.
%        Section 2b.4 tests the same question from the other side: if
%        Delta_GD(W=I) is near zero then D is compression-induced; if
%        near 1.36 dB it is geometric.
%
% FIREWALL (binding, lesson P35)
%
% "Geometric diversity" is retired as a named quantity and the withdrawn
% Proposition 2 stays withdrawn. If this script confirms P-C, the correct
% statement is that the instability which led to Proposition 2's
% withdrawal is explained by the reference's q-normalisation. That is an
% explanation of a withdrawn claim. It is NOT a reason to reinstate the
% proposition, to reuse the name, to introduce an ensemble-matched
% reference as a headline quantity in the Paper C revision, or to add
% anything to globecom2026_main.tex, which is submitted and closed.
%
% INPUT
%
%   stageA_A2_ensemble.csv, located by searching, in order:
%     <scriptdir>/../csv/stageA/   (the repo convention, post-Part-3)
%     <scriptdir>/                 (where it sits today)
%     pwd
%   Resolved via mfilename('fullpath') following the ctA2_ctA_figure.m
%   precedent recorded in the repository README, so that the Part 3 CSV
%   relocation does not break this script and no path constant needs
%   editing afterwards.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b, 6 workers).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12d Part 2 and Part 2b.4.
% =========================================================================

clear; close all; clc;

%% ========================================================================
%  SECTION 0: CONFIGURATION AND REFERENCE CONSTANTS
% =========================================================================

N_DRAW   = 50;
SEEDS    = [42, 10001:(10000 + N_DRAW - 1)];
B_LIST   = [100, 400, 800] * 1e6;
CONV_LAB = {'standard', 'fixed_energy'};
N_BOOT   = 2000;
BOOT_ALPHA = 0.05;

TOL_PIPE = 1e-6;          % pipeline relative SVD tolerance

GATE_E1_DB = 1e-9;        % Stage A reproduction, HARD
GATE_E2_DB = 1e-9;        % T-12c reproduction, HARD
GATE_E3_DB = 1e-9;        % P-A identity, REPORTED
GATE_E4    = 1e-12;       % W = I contribution identity, HARD

% ---- T-12c reference values (committed CSV, full precision) ------------
REF_QC          = 21.3620597909852;
REF_D_STD_512   = 1.35968818378171;
REF_D_FE_512    = 1.35137062928173;
REF_D_STD_3333  = 1.35752186782175;
REF_D_FE_3333   = 1.34717618269033;

% ---- Stage A ensemble moments, n = 385 (context for P-B, not a gate) ---
REF_SA_MEAN = [0.0275042226509683, 0.156727350247267, 0.178586010499566];
REF_SA_SD   = [0.108228889541791,  0.766733200780446, 0.972759492653302];
REF_SA_FPOS = [0.54025974025974,   0.542857142857143, 0.54025974025974];

% ---- P-G hypothesis predictions ----------------------------------------
PG_D400      = 1.35752186782175;
PG_g400      = 10^(PG_D400/10) - 1;

fprintf('=============================================================\n');
fprintf('  T-12d PART 2 -- COMBINER-ENSEMBLE FALSIFICATION\n');
fprintf('=============================================================\n\n');

%% ========================================================================
%  SECTION 1: PARAMETERS (verbatim from the sibling scripts)
% =========================================================================

fc      = 28e9;
c0      = 3e8;
lam_c   = c0 / fc;
d_ant   = lam_c / 2;
M       = 256;
N_RF    = 16;
Delta_f = 120e3;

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
jac_r = (r_true^2 / c_chirp)^2;

w_fun = @(rho) rho.^2 ./ (1 + rho);

nB     = numel(B_LIST);
K_LIST = zeros(1, nB);
for ib = 1:nB
    K_LIST(ib) = max(1, round(B_LIST(ib) / Delta_f));
end

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m\n', theta_true_deg, r_true);
fprintf('  p=%.4f, N0=%.4f (SNR=%d dB), N=%d snapshots\n', ...
        p_true, N0_true, SNR_dB, N_snap);
fprintf('  Draws: %d, seeds [%d, %d..%d]\n', ...
        N_DRAW, SEEDS(1), SEEDS(2), SEEDS(end));
for ib = 1:nB
    fprintf('  B = %3.0f MHz -> K = %5d, K_s in {512, %d}\n', ...
            B_LIST(ib)/1e6, K_LIST(ib), K_LIST(ib));
end
fprintf('\n');

%% ========================================================================
%  SECTION 2: LOCATE THE STAGE A ENSEMBLE CSV
% =========================================================================

sa_path = loc_find_input('stageA_A2_ensemble.csv', ...
                         {fullfile('..','csv','stageA'), '.'});
fprintf('  Stage A reference: %s\n\n', sa_path);
SA = readtable(sa_path);
sa_need = {'seed', 'B_MHz', 'G_exact_dB', 'G_pub_dB'};
if ~all(ismember(sa_need, SA.Properties.VariableNames))
    error('wb_crb_combiner_ensemble:sa_columns', ...
        'stageA_A2_ensemble.csv is missing required columns. Have: %s', ...
        strjoin(SA.Properties.VariableNames, ', '));
end

%% ========================================================================
%  SECTION 3: THE ENSEMBLE
% =========================================================================
% Per-draw record: one row per condition, 12 conditions per draw.
% Column layout is fixed by COLNAMES below and must not be reordered.

COLNAMES = {'draw','seed','B_MHz','K','K_s','conv_id', ...
    'q_c','q_bar','q_std','q_cv','q_min','q_max','rho_0','rho_k','t', ...
    'E_w','w_qc','contribution_dB', ...
    'sqrtCRB_nb_m','sqrtCRB_rep_m','sqrtCRB_wb_m', ...
    'Total_pinv_dB','Total_full_dB', ...
    'Delta_PC_pinv_dB','Delta_PC_full_dB','Delta_PC_law_dB', ...
    'Delta_GD_pinv_dB','Delta_GD_full_dB', ...
    'D_pinv_dB','D_full_dB', ...
    'n_retained_nb','n_retained_rep','n_retained_wb'};
NCOL = numel(COLNAMES);
NCOND = nB * 2 * 2;

fprintf('=============================================================\n');
fprintf('  SECTION 3: ENSEMBLE (%d draws x %d conditions)\n', N_DRAW, NCOND);
fprintf('=============================================================\n\n');

ROW = cell(N_DRAW, 1);
t_start = tic;

parfor n = 1:N_DRAW
    sd = SEEDS(n);
    s  = RandStream('mt19937ar', 'Seed', sd);
    Wn = (1/sqrt(M)) * exp(1j * 2 * pi * rand(s, M, N_RF));

    rec = zeros(NCOND, NCOL);
    ic  = 0;

    Qn  = Wn' * Wn;
    a_c = exp(1j*omega_true*m_bar - 1j*kappa_true*m_bar.^2);
    b_c = Wn' * a_c;
    q_c = real(b_c' * (Qn \ b_c));
    rho_0 = p_true * q_c / N0_true;

    % Narrowband anchor: one build per draw, shared by every condition.
    J_nb = loc_fim(omega_true, kappa_true, p_true, N0_true, 1.0, ...
                   m_bar, Wn, N_snap);
    [CRB_nb_p, nret_nb] = loc_crb_pinv(J_nb, jac_r, TOL_PIPE);
    CRB_nb_f = loc_crb_full(J_nb, jac_r);

    for ib = 1:nB
        B_here = B_LIST(ib);
        K_here = K_LIST(ib);

        k_v  = (0:K_here-1).';
        f_v  = fc + (k_v - (K_here-1)/2) * Delta_f;
        al_v = f_v / fc;
        idx512 = round(linspace(1, K_here, 512)).';

        % ---- STANDARD convention: build all K FIMs once (E4) ----------
        Jk = zeros(4, 4, K_here);
        for k = 1:K_here
            Jk(:,:,k) = loc_fim(omega_true, kappa_true, p_true, ...
                                N0_true, al_v(k), m_bar, Wn, N_snap);
        end
        Jwb_std_K   = sum(Jk, 3);
        Jwb_std_512 = sum(Jk(:,:,idx512), 3);

        for iks = 1:2
            if iks == 1
                K_s = 512;  idx = idx512;  Jwb_std = Jwb_std_512;
            else
                K_s = K_here;  idx = (1:K_here).';  Jwb_std = Jwb_std_K;
            end
            al_sub = al_v(idx);

            % q_k on this grid: no FIM work, q depends only on Wn and a_k.
            q_k = zeros(K_s, 1);
            for kk = 1:K_s
                a_k = exp(1j*al_sub(kk)*omega_true*m_bar ...
                        - 1j*al_sub(kk)*kappa_true*m_bar.^2);
                b_k = Wn' * a_k;
                q_k(kk) = real(b_k' * (Qn \ b_k));
            end

            for icv = 1:2
                if icv == 1
                    p_k = p_true;          Jwb = Jwb_std;
                else
                    p_k = p_true / K_s;
                    Jwb = zeros(4);
                    for kk = 1:K_s
                        Jwb = Jwb + loc_fim(omega_true, kappa_true, ...
                            p_k, N0_true, al_sub(kk), m_bar, Wn, N_snap);
                    end
                end

                J_rep = K_s * loc_fim(omega_true, kappa_true, p_k, ...
                                      N0_true, 1.0, m_bar, Wn, N_snap);

                [CRB_rep_p, nret_rep] = loc_crb_pinv(J_rep, jac_r, TOL_PIPE);
                CRB_rep_f = loc_crb_full(J_rep, jac_r);
                [CRB_wb_p, nret_wb]  = loc_crb_pinv(Jwb, jac_r, TOL_PIPE);
                CRB_wb_f  = loc_crb_full(Jwb, jac_r);

                Tot_p = 10*log10(CRB_nb_p / CRB_wb_p);
                Tot_f = 10*log10(CRB_nb_f / CRB_wb_f);
                PC_p  = 10*log10(CRB_nb_p / CRB_rep_p);
                PC_f  = 10*log10(CRB_nb_f / CRB_rep_f);

                rho_k = p_k * q_c / N0_true;
                PC_law = 10*log10(K_s * w_fun(rho_k) / w_fun(rho_0));

                t_here = p_k / N0_true;
                E_w    = mean(w_fun(t_here * q_k));
                w_qc   = w_fun(t_here * q_c);
                contr  = 10*log10(E_w / w_qc);

                GD_p = Tot_p - PC_p;
                GD_f = Tot_f - PC_f;

                ic = ic + 1;
                rec(ic, :) = [n, sd, B_here/1e6, K_here, K_s, icv, ...
                    q_c, mean(q_k), std(q_k), std(q_k)/mean(q_k), ...
                    min(q_k), max(q_k), rho_0, rho_k, t_here, ...
                    E_w, w_qc, contr, ...
                    sqrt(CRB_nb_f), sqrt(CRB_rep_f), sqrt(CRB_wb_f), ...
                    Tot_p, Tot_f, PC_p, PC_f, PC_law, ...
                    GD_p, GD_f, GD_p - contr, GD_f - contr, ...
                    nret_nb, nret_rep, nret_wb];
            end
        end
    end
    ROW{n} = rec;
end

E = vertcat(ROW{:});
fprintf('  Ensemble complete in %.1f s (%d rows).\n\n', toc(t_start), size(E,1));

col = @(nm) E(:, strcmp(COLNAMES, nm));

%% ========================================================================
%  SECTION 4: GATE E1 -- STAGE A REPRODUCTION (HARD ERROR)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 4: GATE E1 -- STAGE A REPRODUCTION (HARD ERROR)\n');
fprintf('=============================================================\n\n');

sel_sa = (col('K_s') == 512) & (col('conv_id') == 1);
E_sa   = E(sel_sa, :);
n_cmp  = 0;  max_p = 0;  max_f = 0;

for ii = 1:size(E_sa, 1)
    sd_i = E_sa(ii, strcmp(COLNAMES,'seed'));
    B_i  = E_sa(ii, strcmp(COLNAMES,'B_MHz'));
    hit  = (SA.seed == sd_i) & (SA.B_MHz == B_i);
    if sum(hit) ~= 1
        error('wb_crb_combiner_ensemble:sa_lookup', ...
            'Stage A row not unique for seed %d, B = %g MHz (found %d).', ...
            sd_i, B_i, sum(hit));
    end
    dp = abs(E_sa(ii, strcmp(COLNAMES,'Delta_GD_pinv_dB')) - SA.G_pub_dB(hit));
    df = abs(E_sa(ii, strcmp(COLNAMES,'Delta_GD_full_dB')) - SA.G_exact_dB(hit));
    max_p = max(max_p, dp);  max_f = max(max_f, df);  n_cmp = n_cmp + 2;
end

fprintf('  %d comparisons (%d draws x %d bandwidths x 2 inverse paths)\n', ...
        n_cmp, N_DRAW, nB);
fprintf('  max |Delta_GD_pinv - G_pub_dB|   = %.3e dB\n', max_p);
fprintf('  max |Delta_GD_full - G_exact_dB| = %.3e dB\n', max_f);
fprintf('  tolerance                        = %.1e dB\n\n', GATE_E1_DB);

if max(max_p, max_f) > GATE_E1_DB
    error('wb_crb_combiner_ensemble:gateE1', ...
        ['GATE E1 FAILED (max %.3e dB). The combiner construction, the ' ...
         'subcarrier grid or an inverse path differs from Stage A. ' ...
         'Nothing downstream is comparable. STOP.'], max(max_p, max_f));
end
fprintf('  GATE E1 PASSED. The ensemble is a strict subset of Stage A''s\n');
fprintf('  385-draw study and reproduces it on both inverse paths.\n\n');

%% ========================================================================
%  SECTION 5: GATE E2 -- T-12c REPRODUCTION (HARD ERROR)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 5: GATE E2 -- T-12c REPRODUCTION (HARD ERROR)\n');
fprintf('=============================================================\n\n');

d1 = (col('draw') == 1) & (col('B_MHz') == 400);
ref_lab = {'D_std(512)', 'D_fe(512)', 'D_std(3333)', 'D_fe(3333)'};
ref_val = [REF_D_STD_512, REF_D_FE_512, REF_D_STD_3333, REF_D_FE_3333];
ref_sel = [512 1; 512 2; 3333 1; 3333 2];
got_val = zeros(4,1);

for ii = 1:4
    m = d1 & (col('K_s') == ref_sel(ii,1)) & (col('conv_id') == ref_sel(ii,2));
    got_val(ii) = E(m, strcmp(COLNAMES,'D_pinv_dB'));
end
qc_got = E(find(d1,1), strcmp(COLNAMES,'q_c'));

fprintf('  quantity      | this run          | T-12c             | diff\n');
fprintf('  --------------+-------------------+-------------------+---------\n');
for ii = 1:4
    fprintf('  %-13s | %17.14f | %17.14f | %.2e\n', ...
        ref_lab{ii}, got_val(ii), ref_val(ii), abs(got_val(ii)-ref_val(ii)));
end
fprintf('  %-13s | %17.13f | %17.13f | %.2e\n\n', 'q_c', qc_got, REF_QC, ...
        abs(qc_got - REF_QC));

e2_max = max([abs(got_val(:) - ref_val(:)); abs(qc_got - REF_QC)]);
if e2_max > GATE_E2_DB
    error('wb_crb_combiner_ensemble:gateE2', ...
        'GATE E2 FAILED (max %.3e). Draw 1 does not reproduce T-12c. STOP.', ...
        e2_max);
end
fprintf('  GATE E2 PASSED (max %.3e).\n\n', e2_max);

%% ========================================================================
%  SECTION 6: GATE E3 / P-A -- THE Delta_PC IDENTITY (REPORTED)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 6: P-A -- Delta_PC CLOSED FORM (GATE E3, REPORTED)\n');
fprintf('=============================================================\n\n');

pa_full = abs(col('Delta_PC_full_dB') - col('Delta_PC_law_dB'));
pa_pipe = abs(col('Delta_PC_pinv_dB') - col('Delta_PC_law_dB'));
fprintf('  max |Delta_PC_full - closed form| = %.3e dB   (tol %.1e)\n', ...
        max(pa_full), GATE_E3_DB);
fprintf('  max |Delta_PC_pinv - closed form| = %.3e dB   (context only)\n', ...
        max(pa_pipe));
pa_pass = max(pa_full) < GATE_E3_DB;
fprintf('\n  P-A: %s\n\n', loc_yn(pa_pass));
if ~pa_pass
    fprintf('  ***** P-A is an IDENTITY. A failure means the code is wrong,\n');
    fprintf('  ***** not the model. Do not interpret anything below until\n');
    fprintf('  ***** this is resolved. Continuing so diagnostics are visible.\n\n');
end

%% ========================================================================
%  SECTION 7: P-B CONTEXT (NOT SCORED)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 7: P-B -- Delta_GD SCATTER (CONTEXT, NOT SCORED)\n');
fprintf('=============================================================\n\n');
fprintf('  These 50 draws are a SUBSET of Stage A''s 385. Agreement is\n');
fprintf('  arithmetic, not evidence, and is not counted as a confirmation.\n\n');
fprintf('  B [MHz] | n=50 mean | n=385 mean | n=50 sd | n=385 sd | n=50 f+ | n=385 f+\n');
fprintf('  --------+-----------+------------+---------+----------+---------+---------\n');
for ib = 1:nB
    m = (col('B_MHz') == B_LIST(ib)/1e6) & (col('K_s') == 512) & ...
        (col('conv_id') == 1);
    g = col('Delta_GD_pinv_dB'); g = g(m);
    fprintf('  %7.0f | %+9.4f | %+10.4f | %7.4f | %8.4f | %7.3f | %7.3f\n', ...
        B_LIST(ib)/1e6, mean(g), REF_SA_MEAN(ib), std(g), REF_SA_SD(ib), ...
        mean(g > 0), REF_SA_FPOS(ib));
end
fprintf('\n');

%% ========================================================================
%  SECTION 8: P-C / P-D -- REGRESSION PER CONDITION
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 8: P-C / P-D -- REGRESSION, PER CONDITION\n');
fprintf('=============================================================\n\n');
fprintf('  Model: Delta_GD = beta_0 + beta_1 * contribution + eps,\n');
fprintf('  over the %d draws WITHIN each condition. H0: beta_1 = +1.\n', N_DRAW);
fprintf('  beta_0 estimates D. CIs are %d-resample percentile bootstraps\n', N_BOOT);
fprintf('  over draws (no Statistics Toolbox required).\n\n');

reg = zeros(NCOND, 12);
ir  = 0;
fprintf('  B    K_s   conv       | beta_1  [ CI ]            | R^2    | beta_0  | sd(D)/sd(GD) [ CI ]\n');
fprintf('  ---------------------+---------------------------+--------+---------+--------------------\n');
for ib = 1:nB
    for iks = 1:2
        K_s_here = 512;
        if iks == 2, K_s_here = K_LIST(ib); end
        for icv = 1:2
            m = (col('B_MHz') == B_LIST(ib)/1e6) & (col('K_s') == K_s_here) ...
                & (col('conv_id') == icv);
            x = col('contribution_dB'); x = x(m);
            y = col('Delta_GD_full_dB'); y = y(m);
            dd = col('D_full_dB'); dd = dd(m);

            [b0, b1, R2] = loc_ols(x, y);
            [b1_lo, b1_hi, vr_lo, vr_hi] = loc_boot(x, y, N_BOOT, BOOT_ALPHA);
            vr = var(dd) / var(y);

            ir = ir + 1;
            reg(ir,:) = [B_LIST(ib)/1e6, K_s_here, icv, b0, b1, ...
                         b1_lo, b1_hi, R2, vr, vr_lo, vr_hi, mean(dd)];
            fprintf('  %4.0f %5d %-10s | %+7.4f [%+7.4f,%+7.4f] | %6.4f | %+7.4f | %8.5f [%7.5f,%7.5f]\n', ...
                B_LIST(ib)/1e6, K_s_here, CONV_LAB{icv}, b1, b1_lo, b1_hi, ...
                R2, b0, sqrt(vr), sqrt(max(vr_lo,0)), sqrt(max(vr_hi,0)));
        end
    end
end

b1_all = reg(:,5);
pc_pass = all(reg(:,6) <= 1 & reg(:,7) >= 1);
fprintf('\n  P-C: beta_1 CI covers +1 in %d of %d conditions -> %s\n', ...
        sum(reg(:,6) <= 1 & reg(:,7) >= 1), NCOND, loc_yn(pc_pass));
fprintf('  P-D: slope sign positive in %d of %d conditions -> %s\n\n', ...
        sum(b1_all > 0), NCOND, loc_yn(all(b1_all > 0)));

% Pooled fit, labelled as inflated.
xp = col('contribution_dB');  yp = col('Delta_GD_full_dB');
[b0p, b1p, R2p] = loc_ols(xp, yp);
fprintf('  Pooled across all %d conditions: beta_1 = %+.4f, beta_0 = %+.4f,\n', ...
        NCOND, b1p, b0p);
fprintf('  R^2 = %.4f. INFLATED by between-condition variance in\n', R2p);
fprintf('  contribution; reported for completeness, not as a test.\n\n');

%% ========================================================================
%  SECTION 9: P-E -- WITHIN-COMBINER PAIRED PREDICTION
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 9: P-E -- PAIRED PREDICTION (D_j CANCELS, NO FIT)\n');
fprintf('=============================================================\n\n');
fprintf('  residual = [Delta_GD(a)-Delta_GD(b)] - [contr(a)-contr(b)].\n');
fprintf('  Each axis is scored against its OWN seed-42 expected value,\n');
fprintf('  NOT against zero. Only the bandwidth axis is an open test.\n\n');

pair_lab = {}; pair_exp = []; pair_res = {};

% Convention axis, at each B and each K_s.
for ib = 1:nB
    for iks = 1:2
        K_s_here = 512;  if iks == 2, K_s_here = K_LIST(ib); end
        ra = loc_pick(E, COLNAMES, B_LIST(ib)/1e6, K_s_here, 1, 'D_full_dB');
        rb = loc_pick(E, COLNAMES, B_LIST(ib)/1e6, K_s_here, 2, 'D_full_dB');
        pair_lab{end+1} = sprintf('conv  B=%3.0f K_s=%5d', ...
            B_LIST(ib)/1e6, K_s_here);                          %#ok<SAGROW>
        if B_LIST(ib) == 400e6 && K_s_here == 512
            pair_exp(end+1) = REF_D_STD_512 - REF_D_FE_512;     %#ok<SAGROW>
        elseif B_LIST(ib) == 400e6
            pair_exp(end+1) = REF_D_STD_3333 - REF_D_FE_3333;   %#ok<SAGROW>
        else
            pair_exp(end+1) = NaN;                              %#ok<SAGROW>
        end
        pair_res{end+1} = ra - rb;                              %#ok<SAGROW>
    end
end

% K_s axis, at each B and each convention.
for ib = 1:nB
    for icv = 1:2
        ra = loc_pick(E, COLNAMES, B_LIST(ib)/1e6, 512, icv, 'D_full_dB');
        rb = loc_pick(E, COLNAMES, B_LIST(ib)/1e6, K_LIST(ib), icv, 'D_full_dB');
        pair_lab{end+1} = sprintf('K_s   B=%3.0f %s', ...
            B_LIST(ib)/1e6, CONV_LAB{icv});                     %#ok<SAGROW>
        if B_LIST(ib) == 400e6 && icv == 1
            pair_exp(end+1) = REF_D_STD_512 - REF_D_STD_3333;   %#ok<SAGROW>
        elseif B_LIST(ib) == 400e6
            pair_exp(end+1) = REF_D_FE_512 - REF_D_FE_3333;     %#ok<SAGROW>
        else
            pair_exp(end+1) = NaN;                              %#ok<SAGROW>
        end
        pair_res{end+1} = ra - rb;                              %#ok<SAGROW>
    end
end

% Bandwidth axis, at K_s = 512 (the only K_s common to all three B).
for icv = 1:2
    for ib = [1 3]
        ra = loc_pick(E, COLNAMES, B_LIST(ib)/1e6, 512, icv, 'D_full_dB');
        rb = loc_pick(E, COLNAMES, 400, 512, icv, 'D_full_dB');
        pair_lab{end+1} = sprintf('BW    %3.0f vs 400 %s', ...
            B_LIST(ib)/1e6, CONV_LAB{icv});                     %#ok<SAGROW>
        pair_exp(end+1) = NaN;                                  %#ok<SAGROW>
        pair_res{end+1} = ra - rb;                              %#ok<SAGROW>
    end
end

fprintf('  pairing                    | expected | mean     | sd       | max|res|\n');
fprintf('  ---------------------------+----------+----------+----------+---------\n');
for ii = 1:numel(pair_lab)
    rr = pair_res{ii};
    if isnan(pair_exp(ii))
        estr = '    OPEN';
    else
        estr = sprintf('%+8.6f', pair_exp(ii));
    end
    fprintf('  %-26s | %s | %+8.5f | %8.5f | %8.5f\n', ...
        pair_lab{ii}, estr, mean(rr), std(rr), max(abs(rr)));
end
fprintf('\n');

%% ========================================================================
%  SECTION 10: P-F -- HELD-OUT PREDICTION, NO REFITTING
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 10: P-F -- HELD-OUT PREDICTION\n');
fprintf('=============================================================\n\n');
fprintf('  D_j estimated from ONE condition (B=400, K_s=512, standard).\n');
fprintf('  Every other condition predicted with NO refitting. Reported\n');
fprintf('  error is Delta_GD_measured - (D_j + contribution), which is\n');
fprintf('  identically D(cond) - D_j. Benchmark: T-12c''s in-sample\n');
fprintf('  spread was 0.0304 dB, one combiner, one bandwidth.\n\n');

D_anchor = loc_pick(E, COLNAMES, 400, 512, 1, 'D_full_dB');
ho = zeros(NCOND, 7);  ih = 0;
fprintf('  B    K_s   conv       | mean err | sd err   | max|err| | rms err\n');
fprintf('  ---------------------+----------+----------+----------+---------\n');
for ib = 1:nB
    for iks = 1:2
        K_s_here = 512;  if iks == 2, K_s_here = K_LIST(ib); end
        for icv = 1:2
            Dc = loc_pick(E, COLNAMES, B_LIST(ib)/1e6, K_s_here, icv, 'D_full_dB');
            er = Dc - D_anchor;
            ih = ih + 1;
            ho(ih,:) = [B_LIST(ib)/1e6, K_s_here, icv, mean(er), std(er), ...
                        max(abs(er)), sqrt(mean(er.^2))];
            fprintf('  %4.0f %5d %-10s | %+8.5f | %8.5f | %8.5f | %8.5f\n', ...
                B_LIST(ib)/1e6, K_s_here, CONV_LAB{icv}, ...
                mean(er), std(er), max(abs(er)), sqrt(mean(er.^2)));
        end
    end
end
fprintf('\n');

%% ========================================================================
%  SECTION 11: P-G -- BANDWIDTH DISCRIMINATOR
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 11: P-G -- BANDWIDTH DISCRIMINATOR\n');
fprintf('=============================================================\n\n');

pg_const = PG_D400 * ones(1, nB);
pg_disp  = zeros(1, nB);
for ib = 1:nB
    g_here = PG_g400 * (B_LIST(ib)/400e6)^2;
    pg_disp(ib) = 10*log10(1 + g_here);
end

fprintf('  D measured at K_s = 512, full inverses, mean over %d draws.\n\n', N_DRAW);
fprintf('  B [MHz] | D standard | D fixed-en | H-const | H-disp (B^2)\n');
fprintf('  --------+------------+------------+---------+-------------\n');
for ib = 1:nB
    d_s = mean(loc_pick(E, COLNAMES, B_LIST(ib)/1e6, 512, 1, 'D_full_dB'));
    d_f = mean(loc_pick(E, COLNAMES, B_LIST(ib)/1e6, 512, 2, 'D_full_dB'));
    fprintf('  %7.0f | %+10.5f | %+10.5f | %+7.3f | %+11.3f\n', ...
        B_LIST(ib)/1e6, d_s, d_f, pg_const(ib), pg_disp(ib));
end
fprintf('\n  Neither hypothesis is adopted in advance. H-disp derives from\n');
fprintf('  Flash''s aperture-dispersion claim, whose own W = I formula was\n');
fprintf('  found to evaluate to 7.386e-05 dB rather than the 3e-04 dB it\n');
fprintf('  stated, so it is being tested, not assumed.\n\n');

%% ========================================================================
%  SECTION 12: PART 2b.4 -- THE UNCOMPRESSED W = I ANCHOR
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 12: PART 2b.4 -- W = I ANCHOR (GATE E4)\n');
fprintf('=============================================================\n\n');
fprintf('  With W = I_M and N_RF = M = %d, Q = I so q_k = a_k^H a_k = M\n', M);
fprintf('  EXACTLY at every subcarrier. Hence CV(q_k) = 0, contribution\n');
fprintf('  vanishes identically, and D = Delta_GD with nothing to\n');
fprintf('  subtract. If D is compression-induced it collapses toward 0;\n');
fprintf('  if it is geometric it stays near %.2f dB.\n\n', PG_D400);

WI = eye(M);
QI = WI' * WI;
a_cI = exp(1j*omega_true*m_bar - 1j*kappa_true*m_bar.^2);
b_cI = WI' * a_cI;
q_cI = real(b_cI' * (QI \ b_cI));
fprintf('  q_c (W = I) = %.10f, M = %d, |q_c - M| = %.3e\n\n', ...
        q_cI, M, abs(q_cI - M));

J_nbI = loc_fim(omega_true, kappa_true, p_true, N0_true, 1.0, ...
                m_bar, WI, N_snap);
CRB_nbI = loc_crb_full(J_nbI, jac_r);

wi = zeros(nB*2, 7);  iw = 0;
fprintf('  B [MHz] conv       | contribution | Delta_GD   | D          | max|q_k-M|\n');
fprintf('  -------------------+--------------+------------+------------+-----------\n');
for ib = 1:nB
    K_here = K_LIST(ib);
    k_v  = (0:K_here-1).';
    al_v = (fc + (k_v - (K_here-1)/2) * Delta_f) / fc;
    idx  = round(linspace(1, K_here, 512)).';
    al_sub = al_v(idx);
    K_s = 512;

    q_kI = zeros(K_s, 1);
    for kk = 1:K_s
        a_k = exp(1j*al_sub(kk)*omega_true*m_bar ...
                - 1j*al_sub(kk)*kappa_true*m_bar.^2);
        b_k = WI' * a_k;
        q_kI(kk) = real(b_k' * (QI \ b_k));
    end

    for icv = 1:2
        if icv == 1, p_k = p_true; else, p_k = p_true / K_s; end
        JwbI = zeros(4);
        for kk = 1:K_s
            JwbI = JwbI + loc_fim(omega_true, kappa_true, p_k, N0_true, ...
                                  al_sub(kk), m_bar, WI, N_snap);
        end
        J_repI = K_s * loc_fim(omega_true, kappa_true, p_k, N0_true, ...
                               1.0, m_bar, WI, N_snap);
        CRB_wbI  = loc_crb_full(JwbI, jac_r);
        CRB_repI = loc_crb_full(J_repI, jac_r);

        TotI = 10*log10(CRB_nbI / CRB_wbI);
        PCI  = 10*log10(CRB_nbI / CRB_repI);
        GDI  = TotI - PCI;

        tI     = p_k / N0_true;
        contrI = 10*log10(mean(w_fun(tI * q_kI)) / w_fun(tI * q_cI));
        DI     = GDI - contrI;

        iw = iw + 1;
        wi(iw,:) = [B_LIST(ib)/1e6, icv, contrI, GDI, DI, ...
                    max(abs(q_kI - M)), PCI];
        fprintf('  %7.0f %-10s | %12.3e | %+10.5f | %+10.5f | %.3e\n', ...
            B_LIST(ib)/1e6, CONV_LAB{icv}, contrI, GDI, DI, ...
            max(abs(q_kI - M)));
    end
end

e4_max = max(abs(wi(:,3)));
fprintf('\n  GATE E4: max |contribution| = %.3e  (tol %.1e)\n', e4_max, GATE_E4);
if e4_max > GATE_E4
    error('wb_crb_combiner_ensemble:gateE4', ...
        ['GATE E4 FAILED. contribution must vanish identically at W = I ' ...
         'because q_k = M exactly. Measured %.3e. This is an algebraic ' ...
         'identity, so a failure is a code defect. STOP.'], e4_max);
end
fprintf('  GATE E4 PASSED. D = Delta_GD exactly at W = I.\n\n');

%% ========================================================================
%  SECTION 13: CSV EXPORT
% =========================================================================

ts = datestr(now, 'yyyymmdd_HHMMSS');

fn_draws = sprintf('wb_crb_combiner_ensemble_draws_%s.csv', ts);
T_draws = array2table(E, 'VariableNames', COLNAMES);
conv_col = repmat({'standard'}, height(T_draws), 1);
conv_col(T_draws.conv_id == 2) = repmat({'fixed_energy'}, ...
                                        sum(T_draws.conv_id == 2), 1);
T_draws.convention = conv_col;
writetable(T_draws, fn_draws);

fn_reg = sprintf('wb_crb_combiner_ensemble_regress_%s.csv', ts);
T_reg = array2table(reg, 'VariableNames', {'B_MHz','K_s','conv_id', ...
    'beta_0','beta_1','beta_1_ci_lo','beta_1_ci_hi','R2', ...
    'var_ratio','var_ratio_ci_lo','var_ratio_ci_hi','mean_D'});
writetable(T_reg, fn_reg);

fn_pair = sprintf('wb_crb_combiner_ensemble_paired_%s.csv', ts);
pr_mean = zeros(numel(pair_lab),1);  pr_sd = pr_mean;  pr_max = pr_mean;
for ii = 1:numel(pair_lab)
    rr = pair_res{ii};
    pr_mean(ii) = mean(rr);  pr_sd(ii) = std(rr);  pr_max(ii) = max(abs(rr));
end
T_pair = table(pair_lab(:), pair_exp(:), pr_mean, pr_sd, pr_max, ...
    'VariableNames', {'pairing','expected_seed42_dB','mean_resid_dB', ...
    'sd_resid_dB','max_abs_resid_dB'});
writetable(T_pair, fn_pair);

fn_ho = sprintf('wb_crb_combiner_ensemble_heldout_%s.csv', ts);
T_ho = array2table(ho, 'VariableNames', {'B_MHz','K_s','conv_id', ...
    'mean_err_dB','sd_err_dB','max_abs_err_dB','rms_err_dB'});
writetable(T_ho, fn_ho);

fn_wi = sprintf('wb_crb_combiner_ensemble_wI_%s.csv', ts);
T_wi = array2table(wi, 'VariableNames', {'B_MHz','conv_id', ...
    'contribution_dB','Delta_GD_dB','D_dB','max_abs_qk_minus_M', ...
    'Delta_PC_dB'});
writetable(T_wi, fn_wi);

fprintf('  Exported: %s\n', fn_draws);
fprintf('  Exported: %s\n', fn_reg);
fprintf('  Exported: %s\n', fn_pair);
fprintf('  Exported: %s\n', fn_ho);
fprintf('  Exported: %s\n\n', fn_wi);

%% ========================================================================
%  SECTION 14: VERDICT
% =========================================================================

fprintf('=============================================================\n');
fprintf('  VERDICT\n');
fprintf('=============================================================\n\n');
fprintf('  GATE E1 (Stage A reproduction, 300 comparisons) : PASSED\n');
fprintf('  GATE E2 (T-12c reproduction, draw 1)            : PASSED\n');
fprintf('  GATE E3 (P-A closed-form identity)              : %s\n', ...
        loc_yn(pa_pass));
fprintf('  GATE E4 (W = I contribution identity)           : PASSED\n\n');
fprintf('  P-A  Delta_PC identity per draw          : %s\n', loc_yn(pa_pass));
fprintf('  P-B  NOT SCORED (subset of Stage A)\n');
fprintf('  P-C  beta_1 indistinguishable from +1    : %s\n', loc_yn(pc_pass));
fprintf('  P-D  positive slope                      : %s\n', ...
        loc_yn(all(b1_all > 0)));
fprintf('  P-E  see Section 9, per-axis scoring\n');
fprintf('  P-F  see Section 10, held-out errors\n');
fprintf('  P-G  see Section 11, bandwidth table\n\n');
fprintf('  FIREWALL (P35). If P-C is confirmed, the correct statement is\n');
fprintf('  that the instability behind Proposition 2''s withdrawal is\n');
fprintf('  explained by the reference''s q-normalisation. That is an\n');
fprintf('  explanation of a WITHDRAWN claim. It does not reinstate the\n');
fprintf('  proposition, license reusing its name, or license an\n');
fprintf('  ensemble-matched reference as a headline quantity.\n');
fprintf('\n=============================================================\n');
fprintf('  T-12d PART 2 COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function s = loc_yn(tf)
    if tf, s = 'CONFIRMED'; else, s = '***** REFUTED *****'; end
end

function pth = loc_find_input(fname, rel_dirs)
% LOC_FIND_INPUT  Resolve an input file relative to THIS script's own
% location, following the ctA2_ctA_figure.m precedent recorded in the
% repository README. Searching rather than hardcoding means the Part 3
% CSV relocation into csv/<family>/ does not break this script.
    here = fileparts(mfilename('fullpath'));
    cand = cell(numel(rel_dirs) + 1, 1);
    for ii = 1:numel(rel_dirs)
        cand{ii} = fullfile(here, rel_dirs{ii}, fname);
    end
    cand{end} = fullfile(pwd, fname);
    for ii = 1:numel(cand)
        if exist(cand{ii}, 'file') == 2
            pth = cand{ii};
            return;
        end
    end
    error('wb_crb_combiner_ensemble:input_missing', ...
        'Could not locate %s. Searched:\n  %s', fname, ...
        strjoin(cand, sprintf('\n  ')));
end

function v = loc_pick(E, COLNAMES, B_MHz, K_s, conv_id, want)
% LOC_PICK  Column `want` for all draws at one condition, ordered by draw.
    m = (E(:, strcmp(COLNAMES,'B_MHz')) == B_MHz) & ...
        (E(:, strcmp(COLNAMES,'K_s')) == K_s) & ...
        (E(:, strcmp(COLNAMES,'conv_id')) == conv_id);
    sub = E(m, :);
    [~, ord] = sort(sub(:, strcmp(COLNAMES,'draw')));
    sub = sub(ord, :);
    v = sub(:, strcmp(COLNAMES, want));
end

function [b0, b1, R2] = loc_ols(x, y)
% LOC_OLS  Closed-form simple linear regression. No toolbox.
    x = x(:); y = y(:);
    xm = mean(x); ym = mean(y);
    sxx = sum((x-xm).^2);
    if sxx <= 0
        b1 = NaN; b0 = ym; R2 = NaN; return;
    end
    b1 = sum((x-xm).*(y-ym)) / sxx;
    b0 = ym - b1*xm;
    res = y - (b0 + b1*x);
    sst = sum((y-ym).^2);
    if sst <= 0, R2 = NaN; else, R2 = 1 - sum(res.^2)/sst; end
end

function [b1_lo, b1_hi, vr_lo, vr_hi] = loc_boot(x, y, nboot, alpha)
% LOC_BOOT  Percentile bootstrap over PAIRED draws for the regression
% slope and for Var(D)/Var(Delta_GD), where D = y - x. Nonparametric,
% no Statistics Toolbox, matching the CT-A2 precedent in the README.
    x = x(:); y = y(:);
    n = numel(x);
    b1s = zeros(nboot,1);
    vrs = zeros(nboot,1);
    for ii = 1:nboot
        idx = randi(n, n, 1);
        xb = x(idx); yb = y(idx);
        [~, b1s(ii), ~] = loc_ols(xb, yb);
        db = yb - xb;
        vy = var(yb);
        if vy > 0, vrs(ii) = var(db)/vy; else, vrs(ii) = NaN; end
    end
    q = [alpha/2, 1-alpha/2];
    b1s = sort(b1s(~isnan(b1s)));
    vrs = sort(vrs(~isnan(vrs)));
    b1_lo = loc_pct(b1s, q(1));  b1_hi = loc_pct(b1s, q(2));
    vr_lo = loc_pct(vrs, q(1));  vr_hi = loc_pct(vrs, q(2));
end

function v = loc_pct(sorted_x, p)
% LOC_PCT  Percentile of a pre-sorted vector by linear interpolation.
    n = numel(sorted_x);
    if n == 0, v = NaN; return; end
    pos = max(1, min(n, p*(n-1) + 1));
    lo = floor(pos); hi = ceil(pos);
    if lo == hi
        v = sorted_x(lo);
    else
        v = sorted_x(lo) + (pos-lo)*(sorted_x(hi)-sorted_x(lo));
    end
end

function [CRB, n_retained] = loc_crb_pinv(J, jac_r, rel_tol)
% LOC_CRB_PINV  Pipeline path. Arithmetic identical to loc_pinv_svd
% (wb_crb_globecom2026.m) and loc_pinv_svd_diag (the sweep scripts);
% n_retained is named per lesson L-67 so it cannot be confused with the
% DISCARDED count that loc_pinv_svd returns under the same name.
    [U, S, V] = svd(J);
    s = diag(S);
    tol = rel_tol * max(s);
    n_retained = sum(s > tol);
    s_inv = zeros(size(s));
    s_inv(s > tol) = 1 ./ s(s > tol);
    J_inv = V * diag(s_inv) * U';
    CRB = J_inv(2,2) * jac_r;
end

function CRB = loc_crb_full(J, jac_r)
% LOC_CRB_FULL  Full inverse, no truncation.
    J_inv = J \ eye(size(J,1));
    CRB = J_inv(2,2) * jac_r;
end

function J = loc_fim(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_FIM  Per-subcarrier Slepian-Bangs FIM for eta = [omega,kappa,p,N0].
% Body copied verbatim from loc_compute_fim_single in
% wb_crb_repeated_centre_sweep.m, specialised to the single-path case
% (d = 1) that every T-12c/T-12d script uses. Verified equivalent by
% Gates E1 and E2, which reproduce Stage A and T-12c respectively.

    WtW = W' * W;
    a   = exp(1j*alpha_k*omega*m_bar - 1j*alpha_k*kappa*m_bar.^2);
    d   = W' * a;
    Ry  = N0 * WtW + p * (d * d');

    Ry_inv = inv(Ry); %#ok<MINV>

    da_dom = 1j * alpha_k * (m_bar .* a);
    da_dka = -1j * alpha_k * (m_bar.^2 .* a);
    dd_om  = W' * da_dom;
    dd_ka  = W' * da_dka;

    dR = cell(4,1);
    dR{1} = p * (dd_om * d' + d * dd_om');
    dR{2} = p * (dd_ka * d' + d * dd_ka');
    dR{3} = d * d';
    dR{4} = WtW;

    J = zeros(4);
    for ii = 1:4
        Ry_inv_dRi = Ry_inv * dR{ii};
        for jj = ii:4
            val = N_snap * real(trace(Ry_inv_dRi * Ry_inv * dR{jj}));
            J(ii,jj) = val;
            J(jj,ii) = val;
        end
    end
end
