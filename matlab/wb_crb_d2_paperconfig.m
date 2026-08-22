% =========================================================================
% wb_crb_d2_paperconfig.m
% =========================================================================
% T-12d Part 2b (re-scoped) -- THE TWO-PATH ROBUSTNESS CHECK, RE-RUN IN
% THE GLOBECOM PAPER'S OWN CONFIGURATION, plus the normalised information
% matrix C_J at d = 1 and d = 2.
%
% WHY THIS SCRIPT EXISTS
%
% The GLOBECOM 2026 camera-ready, simulation-setup paragraph, states:
%
%   "As a robustness check, a two-path scene (theta = {30,50} deg,
%    r = {3,7} m, equal power) confirms the FIM remains well-conditioned
%    at the default operating point: at SNR = 10 dB, N_RF = 16, the SVD
%    pseudoinverse retains 5 of 7 informative directions
%    (cond(J_WB) ~ 2.2e4), and both paths' range CRBs
%    (sqrt(CRB_r1) ~ 27.1 mm, sqrt(CRB_r2) ~ 59.9 mm) remain finite..."
%
% All four numbers trace exactly to wb_crb_d2_sweep_20260526_225015_v3.csv
% row (snr_db = 10, N_RF = 16). That CSV was produced by
% wb_crb_d2_sweep_driver_phase35.m calling wb_crb_compressed.m with
% setup_production_P_v4('snr','full'), which sets a DIFFERENT
% configuration from the one the sentence attributes them to:
%
%   quantity   | camera-ready default | run that produced the numbers
%   -----------+----------------------+------------------------------
%   M          | 256                  | 64
%   N_RF       | 16                   | 16
%   B          | 400 MHz              | 400 MHz
%   K_s        | 512                  | 16
%   Delta_f    | 120 kHz (NR num. 3)  | 25 MHz (Lesson L29)
%   N snapshots| 64                   | 64
%   SNR ref    | N0 = sum(p)/10^(S/10)| N0 = p(1)/10^(S/10)
%   combiner   | fixed seed           | mean over 50 seeds (0..49)
%   R_y        | no regularisation    | +1e-12*I floor
%
% At d = 2 with p = [1,1] the two SNR references differ by a factor of
% two -- a full 3 dB. So "at SNR = 10 dB" in that sentence is 10 dB under
% a convention the rest of the paper does not use.
%
% The two-path check has therefore NEVER been run at M = 256, K_s = 512.
% This script runs it. Its output decides whether a corrected sentence
% can still say "5 of 7", which in turn is decision input for whether the
% approved IEEE Conference eXpress record is worth replacing before the
% 1 September 2026 deadline.
%
% NOTHING HERE CHANGES THE CAMERA-READY OR arXiv v3. Both are submitted.
% This is measurement to inform a decision, and material for the Paper C
% revision under PaperC_Revision_Foundation.md Addendum A.8.3.
%
% DESIGN POINTS (author-approved 2026-08-20 as G1-G7, before writing)
%
%   G1. Two branches. LEGACY reproduces the committed CSV row exactly
%       under the full legacy configuration (HARD-ERROR gate). PAPER runs
%       the same scene at M = 256, N_RF = 16, K = 3333 decimated to
%       K_s = 512 at Delta_f = 120 kHz, B = 400 MHz, N = 64, no R_y
%       floor. Without G1 a difference in the PAPER numbers could not be
%       distinguished from a defect in this script's d = 2 code.
%
%   G2. Both SNR conventions in the PAPER branch, since a corrected
%       sentence must state which one it means.
%
%   G3. L-67 reporting. Rank printed as RETAINED R of 7 and DISCARDED
%       7-R of 7. cond printed twice, full-matrix and retained-subspace,
%       each labelled. Never a bare n_singular.
%
%   G4. C_J correlation form at d = 2 (7x7) and d = 1 (4x4), plus the
%       effective block after eliminating the (p_1,...,p_d,N0) nuisances.
%       The d = 1 half was originally deferred; it is here because
%       camera-ready line 544 justifies the pseudoinverse with "when the
%       number of paths d is large relative to N_RF, the FIM can become
%       ill-conditioned", and C_J is what decides whether that is
%       defensible. The triage pass will reach that sentence and needs
%       evidence to weigh it against.
%
%   G5. Discarded-direction projections v_i' g_r for both paths, closing
%       the d = 2 half of Part 2b.3.
%
%   G6. GATE G2, HARD ERROR: CRB invariance under physical rescaling.
%       Demonstrates that the bound is invariant to reparameterisation
%       while cond is not -- the actual claim Paper C needs to make.
%
%   G7. 7-bit ASCII. Self-contained except the legacy CSV, resolved via
%       mfilename('fullpath') with the same search order as
%       wb_crb_combiner_ensemble.m so the Part 3 relocation cannot break
%       it.
%
%   Seed 42 AND a 50-draw ensemble for every PAPER number. Part 2
%   established the hard way that seed 42 is atypical: its `contribution`
%   sat at z = -1.18, and a mechanism fitted to it did not survive the
%   ensemble. No single-draw number from this script may be generalised.
%
% PRE-REGISTERED PREDICTIONS
%
%   PD-1. Gate G1 reproduces the committed CSV row to < 1e-9 relative on
%         all six quantities.
%   PD-2. PAPER-branch sqrt(CRB_r) values are far below 27.1 / 59.9 mm.
%         K_s from 16 to 512 is 10*log10(32) = 15.05 dB of variance on
%         its own, and the aperture is four times larger.
%   PD-3. The RANK AT M = 256, K_s = 512 IS GENUINELY OPEN. This is the
%         number that decides whether a corrected sentence can still say
%         "5 of 7". Part 1 showed the d = 1 rank structure shifts with
%         K_s, so no prediction is offered and none should be inferred.
%   PD-4. cond full-matrix ~ 1e9-1e10, cond retained-subspace ~ 1e3-1e5,
%         mirroring the d = 1 structure measured in Part 1.
%   PD-5. |C_J| off-diagonals well below any level at which line 544's
%         "ill-conditioned" justification would be defensible. If
%         confirmed at BOTH d = 1 and d = 2, that sentence has no
%         support at either path count, and the pseudoinverse is doing
%         something other than what the paper says it is doing.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12d Part 2b re-scoped; feeds the GLOBECOM resubmission
%          decision and PaperC_Revision_Foundation.md A.8.3.
% =========================================================================

clear; close all; clc;

TOL_PIPE   = 1e-6;
GATE_G1_REL = 1e-9;      % legacy reproduction, HARD
GATE_G2_REL = 1e-10;     % CRB reparameterisation invariance, HARD
N_DRAW_PAPER = 50;
SEEDS_PAPER  = [42, 10001:(10000 + N_DRAW_PAPER - 1)];

% ---- Committed CSV row (snr_db = 10, N_RF = 16), full precision --------
REF_CRB_R1    = 0.0271362599486703;
REF_CRB_R2    = 0.0599094975676704;
REF_CRB_TH1   = 0.00375451533049342;
REF_CRB_TH2   = 0.00244760016363478;
REF_COND_MEAN = 21948.7396049708;
REF_NSING_MEAN = 2;        % DISCARDED of 7, mean over 50 seeds

% ---- Scene, identical in both branches ---------------------------------
THETA_DEG = [30; 50];
R_TRUE    = [3.0; 7.0];
P_TRUE    = [1.0; 1.0];
SNR_DB    = 10;

fprintf('=============================================================\n');
fprintf('  T-12d -- TWO-PATH CHECK IN THE PAPER CONFIGURATION\n');
fprintf('=============================================================\n\n');
fprintf('  Scene: theta = [%.0f, %.0f] deg, r = [%.1f, %.1f] m,\n', ...
        THETA_DEG(1), THETA_DEG(2), R_TRUE(1), R_TRUE(2));
fprintf('         p = [%.1f, %.1f], SNR = %d dB, d = 2 (7 parameters)\n\n', ...
        P_TRUE(1), P_TRUE(2), SNR_DB);

%% ========================================================================
%  SECTION 1: LEGACY BRANCH -- REPRODUCE THE COMMITTED CSV (GATE G1)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 1: LEGACY BRANCH (GATE G1, HARD ERROR)\n');
fprintf('=============================================================\n\n');

L.c       = 3e8;
L.fc      = 28e9;
L.lam_c   = L.c / L.fc;
L.d_ant   = L.lam_c / 2;
L.M       = 64;
L.N_RF    = 16;
L.N_snap  = 64;
L.B       = 400e6;
L.K_s     = 16;
L.Delta_f = L.B / L.K_s;
k_idx     = (-(L.K_s/2) : (L.K_s/2 - 1)).';
L.alpha   = 1 + k_idx * (L.Delta_f / L.fc);
L.N_seed  = 50;
L.seed0   = 0;
L.N0      = P_TRUE(1) / (10^(SNR_DB/10));     % legacy SNR reference

fprintf('  M = %d, N_RF = %d, K_s = %d, Delta_f = %.1f MHz\n', ...
        L.M, L.N_RF, L.K_s, L.Delta_f/1e6);
fprintf('  alpha in [%.6f, %.6f], N0 = p(1)/10^(SNR/10) = %.4f\n', ...
        min(L.alpha), max(L.alpha), L.N0);
fprintf('  %d combiner seeds %d..%d, R_y floor +1e-12*I ON\n\n', ...
        L.N_seed, L.seed0, L.seed0 + L.N_seed - 1);

theta_L = THETA_DEG * pi/180;
m_bar_L = ((0:L.M-1).' - (L.M-1)/2);
om_L    = (2*pi*L.d_ant/L.lam_c) * cos(theta_L);
cc_L    = (pi*L.d_ant^2/L.lam_c) * sin(theta_L).^2;
ka_L    = cc_L ./ R_TRUE;
dkdr_L  = -cc_L ./ R_TRUE.^2;
dodt_L  = -(2*pi*L.d_ant/L.lam_c) * sin(theta_L);

crb_r_all  = zeros(2, L.N_seed);
crb_th_all = zeros(2, L.N_seed);
cond_all   = zeros(1, L.N_seed);
nsing_all  = zeros(1, L.N_seed);

for is = 1:L.N_seed
    rng(L.seed0 + is - 1, 'twister');
    Wl = (1/sqrt(L.M)) * exp(1j * 2*pi * rand(L.M, L.N_RF));

    J = zeros(7);
    for ks = 1:L.K_s
        J = J + loc_fim_d(om_L, ka_L, P_TRUE, L.N0, L.alpha(ks), ...
                          m_bar_L, Wl, L.N_snap, true);
    end
    [Jinv, n_disc, cond_ret] = loc_pinv_legacy(J);
    cond_all(is)  = cond_ret;
    nsing_all(is) = n_disc;
    for el = 1:2
        crb_r_all(el, is)  = sqrt(max(Jinv(2+el, 2+el), 0)) / abs(dkdr_L(el));
        crb_th_all(el, is) = sqrt(max(Jinv(el, el), 0)) / abs(dodt_L(el)) ...
                             * (180/pi);
    end
end

got = [mean(crb_r_all(1,:)); mean(crb_r_all(2,:)); ...
       mean(crb_th_all(1,:)); mean(crb_th_all(2,:)); ...
       mean(cond_all); mean(nsing_all)];
ref = [REF_CRB_R1; REF_CRB_R2; REF_CRB_TH1; REF_CRB_TH2; ...
       REF_COND_MEAN; REF_NSING_MEAN];
lab = {'crb_r1_m','crb_r2_m','crb_theta1_deg','crb_theta2_deg', ...
       'cond_J_mean','n_singular_mean'};

fprintf('  quantity         | this run            | committed CSV       | rel\n');
fprintf('  -----------------+---------------------+---------------------+---------\n');
rel = zeros(6,1);
for ii = 1:6
    rel(ii) = abs(got(ii)-ref(ii)) / max(abs(ref(ii)), eps);
    fprintf('  %-16s | %19.12g | %19.12g | %.2e\n', lab{ii}, got(ii), ref(ii), rel(ii));
end
fprintf('\n');
if max(rel) > GATE_G1_REL
    error('wb_crb_d2_paperconfig:gateG1', ...
        ['GATE G1 FAILED (max rel %.3e). The legacy configuration is not ' ...
         'reproduced, so any difference in the PAPER branch below could ' ...
         'be a defect in this script rather than a configuration effect. ' ...
         'STOP.'], max(rel));
end
fprintf('  GATE G1 PASSED (max rel %.3e). PD-1 CONFIRMED.\n', max(rel));
fprintf('  The camera-ready''s four numbers are hereby traced to a\n');
fprintf('  reproducible run at M = %d, K_s = %d, Delta_f = %.0f MHz.\n\n', ...
        L.M, L.K_s, L.Delta_f/1e6);

%% ========================================================================
%  SECTION 2: PAPER BRANCH -- THE CHECK AS THE SENTENCE DESCRIBES IT
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 2: PAPER BRANCH (M = 256, K_s = 512)\n');
fprintf('=============================================================\n\n');

Pc.c       = 3e8;
Pc.fc      = 28e9;
Pc.lam_c   = Pc.c / Pc.fc;
Pc.d_ant   = Pc.lam_c / 2;
Pc.M       = 256;
Pc.N_RF    = 16;
Pc.N_snap  = 64;
Pc.B       = 400e6;
Pc.Delta_f = 120e3;
Pc.K       = max(1, round(Pc.B / Pc.Delta_f));
Pc.K_s     = min(512, Pc.K);

k_v      = (0:Pc.K-1).';
f_v      = Pc.fc + (k_v - (Pc.K-1)/2) * Pc.Delta_f;
al_full  = f_v / Pc.fc;
idx_s    = round(linspace(1, Pc.K, Pc.K_s)).';
al_P     = al_full(idx_s);

theta_P = THETA_DEG * pi/180;
m_bar_P = ((0:Pc.M-1).' - (Pc.M-1)/2);
om_P    = (2*pi*Pc.d_ant/Pc.lam_c) * cos(theta_P);
cc_P    = (pi*Pc.d_ant^2/Pc.lam_c) * sin(theta_P).^2;
ka_P    = cc_P ./ R_TRUE;
dkdr_P  = -cc_P ./ R_TRUE.^2;
dodt_P  = -(2*pi*Pc.d_ant/Pc.lam_c) * sin(theta_P);

N0_A = sum(P_TRUE) / (10^(SNR_DB/10));   % the paper's own convention
N0_B = P_TRUE(1)   / (10^(SNR_DB/10));   % the legacy convention

fprintf('  M = %d, N_RF = %d, K = %d decimated to K_s = %d,\n', ...
        Pc.M, Pc.N_RF, Pc.K, Pc.K_s);
fprintf('  Delta_f = %.0f kHz, alpha in [%.6f, %.6f], R_y floor OFF\n', ...
        Pc.Delta_f/1e3, min(al_P), max(al_P));
fprintf('  SNR convention A (paper) : N0 = sum(p)/10^(S/10) = %.4f\n', N0_A);
fprintf('  SNR convention B (legacy): N0 = p(1)/10^(S/10)   = %.4f\n', N0_B);
fprintf('  Difference: %.4f dB\n\n', 10*log10(N0_A/N0_B));

conv_lab = {'A_paper_sum_p', 'B_legacy_p1'};
N0_vec   = [N0_A, N0_B];

PR = zeros(2*numel(SEEDS_PAPER), 14);
ip = 0;
J42 = cell(2,1);

for icv = 1:2
    for n = 1:numel(SEEDS_PAPER)
        s  = RandStream('mt19937ar', 'Seed', SEEDS_PAPER(n));
        Wp = (1/sqrt(Pc.M)) * exp(1j * 2*pi * rand(s, Pc.M, Pc.N_RF));

        J = zeros(7);
        for ks = 1:Pc.K_s
            J = J + loc_fim_d(om_P, ka_P, P_TRUE, N0_vec(icv), al_P(ks), ...
                              m_bar_P, Wp, Pc.N_snap, false);
        end
        if n == 1, J42{icv} = J; end

        [Jp, n_ret, n_disc, cond_full, cond_ret] = loc_pinv_report(J, TOL_PIPE);
        Jf = J \ eye(7);

        r1p = sqrt(max(Jp(3,3),0)) / abs(dkdr_P(1));
        r2p = sqrt(max(Jp(4,4),0)) / abs(dkdr_P(2));
        r1f = sqrt(max(Jf(3,3),0)) / abs(dkdr_P(1));
        r2f = sqrt(max(Jf(4,4),0)) / abs(dkdr_P(2));
        t1p = sqrt(max(Jp(1,1),0)) / abs(dodt_P(1)) * 180/pi;
        t2p = sqrt(max(Jp(2,2),0)) / abs(dodt_P(2)) * 180/pi;

        ip = ip + 1;
        PR(ip,:) = [icv, SEEDS_PAPER(n), n_ret, n_disc, cond_full, cond_ret, ...
                    r1p, r2p, r1f, r2f, t1p, t2p, ...
                    20*log10(r1f/r1p), 20*log10(r2f/r2p)];
    end
end

for icv = 1:2
    m = (PR(:,1) == icv);
    S = PR(m, :);
    fprintf('  --- SNR convention %s, N0 = %.4f ---\n\n', conv_lab{icv}, N0_vec(icv));
    fprintf('  seed 42        : RETAINED %d of 7, DISCARDED %d of 7\n', ...
            S(1,3), S(1,4));
    fprintf('                   cond FULL matrix        = %.6e\n', S(1,5));
    fprintf('                   cond RETAINED subspace  = %.6e\n', S(1,6));
    fprintf('                   sqrt(CRB_r1) = %8.4f mm  (pinv)  %8.4f mm (full)\n', ...
            S(1,7)*1e3, S(1,9)*1e3);
    fprintf('                   sqrt(CRB_r2) = %8.4f mm  (pinv)  %8.4f mm (full)\n', ...
            S(1,8)*1e3, S(1,10)*1e3);
    fprintf('                   truncation bias: r1 %+.4e dB, r2 %+.4e dB\n', ...
            S(1,13), S(1,14));
    fprintf('\n  ensemble n = %d:\n', numel(SEEDS_PAPER));
    fprintf('    RETAINED of 7 : min %d, median %g, max %d\n', ...
            min(S(:,3)), median(S(:,3)), max(S(:,3)));
    fprintf('    fraction retaining exactly 5 of 7 : %.3f\n', mean(S(:,3) == 5));
    fprintf('    cond FULL      : median %.4e\n', median(S(:,5)));
    fprintf('    cond RETAINED  : median %.4e  [min %.4e, max %.4e]\n', ...
            median(S(:,6)), min(S(:,6)), max(S(:,6)));
    fprintf('    sqrt(CRB_r1) mm: mean %.4f, sd %.4f\n', ...
            mean(S(:,9))*1e3, std(S(:,9))*1e3);
    fprintf('    sqrt(CRB_r2) mm: mean %.4f, sd %.4f\n\n', ...
            mean(S(:,10))*1e3, std(S(:,10))*1e3);
end

fprintf('  PD-2 (CRB far below 27.1 / 59.9 mm): %s\n', ...
        loc_yn(mean(PR(PR(:,1)==1,9))*1e3 < 27.1 && ...
               mean(PR(PR(:,1)==1,10))*1e3 < 59.9));
frac5 = mean(PR(PR(:,1)==1,3) == 5);
fprintf('  PD-3 (rank, no prediction offered): seed 42 retains %d of 7;\n', ...
        PR(1,3));
fprintf('       %.0f%% of the ensemble retains exactly 5 of 7.\n', 100*frac5);
if PR(1,3) == 5
    fprintf('       A corrected sentence CAN still say "5 of 7" at seed 42,\n');
    fprintf('       provided the symbol and the configuration are fixed.\n\n');
else
    fprintf('       A corrected sentence CANNOT say "5 of 7": at the paper''s\n');
    fprintf('       own configuration the pseudoinverse retains %d of 7.\n', PR(1,3));
    fprintf('       The correction is a rewrite, not a four-word fix.\n\n');
end

%% ========================================================================
%  SECTION 3: DISCARDED-DIRECTION PROJECTIONS (G5, closes 2b.3)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 3: DISCARDED-DIRECTION PROJECTIONS (d = 2)\n');
fprintf('=============================================================\n\n');
fprintf('  CRB(g) - CRB_tau(g) = sum over discarded i of (v_i'' g)^2 / s_i.\n');
fprintf('  Here g_r,ell = e_{2+ell} / |dkappa/dr_ell|, so the projection\n');
fprintf('  onto singular direction i is V(2+ell, i) / |dkappa/dr_ell|.\n\n');

proj_rows = cell(0, 7);
for icv = 1:2
    J = J42{icv};
    [U, S, V] = svd(J); %#ok<ASGLU>
    s = diag(S);
    disc = find(s <= TOL_PIPE * max(s));
    fprintf('  --- convention %s, seed 42: %d discarded of 7 ---\n\n', ...
            conv_lab{icv}, numel(disc));
    if isempty(disc)
        fprintf('    none discarded; the pipeline path equals the full inverse.\n\n');
        continue;
    end
    for el = 1:2
        gsc = 1 / abs(dkdr_P(el));
        tot = 0;
        fprintf('    path %d, g_r scaling %.6e\n', el, gsc);
        fprintf('    idx | dominant | s_i          | v_i'' g_r      | term\n');
        fprintf('    ----+----------+--------------+---------------+-------------\n');
        for tt = 1:numel(disc)
            ii  = disc(tt);
            pr  = V(2+el, ii) * gsc;
            trm = pr^2 / s(ii);
            tot = tot + trm;
            [~, dom] = max(abs(V(:,ii)).^2);
            fprintf('     %2d | %-8s | %12.6e | %+13.6e | %12.6e\n', ...
                ii, loc_parname(dom), s(ii), pr, trm);
            proj_rows(end+1, :) = {conv_lab{icv}, el, ii, ...
                loc_parname(dom), s(ii), pr, trm};        %#ok<AGROW>
        end
        fprintf('    omitted sum = %.9e m^2\n\n', tot);
    end
end

%% ========================================================================
%  SECTION 4: NORMALISED INFORMATION MATRIX C_J (G4)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 4: NORMALISED INFORMATION MATRIX C_J\n');
fprintf('=============================================================\n\n');
fprintf('  [C_J]_ij = J_ij / sqrt(J_ii J_jj), the unit-invariant\n');
fprintf('  collinearity diagnostic. Lesson L-66a: near-axis eigenvectors\n');
fprintf('  do NOT establish absence of collinearity; scale disparity\n');
fprintf('  manufactures them. C_J is the correct instrument.\n\n');
fprintf('  This bears directly on camera-ready line 544, which justifies\n');
fprintf('  the pseudoinverse by "when the number of paths d is large\n');
fprintf('  relative to N_RF, the FIM can become ill-conditioned".\n\n');

% ---- d = 2, paper configuration, both conventions, seed 42 -------------
cj_rows = cell(0, 6);
for icv = 1:2
    [mx, ce, cc2, rho_eff] = loc_CJ_report(J42{icv}, 2, ...
        sprintf('d = 2, PAPER config, convention %s, seed 42', conv_lab{icv}));
    cj_rows(end+1,:) = {sprintf('d2_%s', conv_lab{icv}), 7, mx, ce, cc2, rho_eff}; %#ok<AGROW>
end

% ---- d = 1, both the narrowband anchor and the B = 400 MHz wideband ----
m_bar_1 = m_bar_P;
th1  = 40 * pi/180;
om1  = (2*pi*Pc.d_ant/Pc.lam_c) * cos(th1);
cc1  = (pi*Pc.d_ant^2/Pc.lam_c) * sin(th1)^2;
ka1  = cc1 / 5.0;
N0_1 = 1 / (10^(SNR_DB/10));

rng(42, 'twister');
W1 = (1/sqrt(Pc.M)) * exp(1j * 2*pi * rand(Pc.M, Pc.N_RF));

J1_nb = loc_fim_d(om1, ka1, 1.0, N0_1, 1.0, m_bar_1, W1, Pc.N_snap, false);
J1_wb = zeros(4);
for ks = 1:Pc.K_s
    J1_wb = J1_wb + loc_fim_d(om1, ka1, 1.0, N0_1, al_P(ks), ...
                              m_bar_1, W1, Pc.N_snap, false);
end

[mx, ce, cc2, rho_eff] = loc_CJ_report(J1_nb, 1, 'd = 1, J_nb (K_s = 1), seed 42');
cj_rows(end+1,:) = {'d1_nb', 4, mx, ce, cc2, rho_eff}; %#ok<AGROW>
[mx, ce, cc2, rho_eff] = loc_CJ_report(J1_wb, 1, 'd = 1, J_wb (B = 400 MHz, K_s = 512), seed 42');
cj_rows(end+1,:) = {'d1_wb400', 4, mx, ce, cc2, rho_eff}; %#ok<AGROW>

fprintf('  PD-5 scoring. The effective omega-kappa correlation after\n');
fprintf('  nuisance elimination is the number that matters for CRB_r.\n');
fprintf('  Threshold fixed in advance (F7/PN-4): |rho_eff| < 0.1 means\n');
fprintf('  L-66''s CONCLUSION survives despite its evidence being wrong;\n');
fprintf('  |rho_eff| > 0.3 means genuine collinearity exists.\n\n');
for ii = 1:size(cj_rows,1)
    fprintf('    %-22s rho_eff = %+.6f  -> %s\n', cj_rows{ii,1}, ...
        cj_rows{ii,6}, loc_verdict(abs(cj_rows{ii,6})));
end
fprintf('\n');

%% ========================================================================
%  SECTION 5: GATE G2 -- CRB INVARIANCE UNDER REPARAMETERISATION
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 5: GATE G2 -- CRB INVARIANCE (HARD ERROR)\n');
fprintf('=============================================================\n\n');
fprintf('  The CRB is invariant under any nonsingular reparameterisation;\n');
fprintf('  cond(J) is not. Demonstrating this beats asserting it, and it\n');
fprintf('  is the statement Paper C needs in place of line 544.\n\n');

s_om = 1 / sqrt(mean(m_bar_P.^2));
s_ka = 1 / sqrt(mean(m_bar_P.^4));
Sc2  = diag([s_om, s_om, s_ka, s_ka, P_TRUE(1), P_TRUE(2), N0_A]);

Jz   = Sc2.' * ((J42{1} + J42{1}.')/2) * Sc2;
gz   = Sc2.' * ([0;0;1;0;0;0;0] / abs(dkdr_P(1)));
[Rc, flag] = chol((Jz + Jz.')/2);
if flag ~= 0
    error('wb_crb_d2_paperconfig:chol', ...
        'Scaled FIM not numerically positive definite (chol flag %d).', flag);
end
yv        = Rc.' \ gz;
CRB_scaled = yv.' * yv;
Jf42       = J42{1} \ eye(7);
CRB_direct = Jf42(3,3) / dkdr_P(1)^2;
inv_rel    = abs(CRB_scaled - CRB_direct) / abs(CRB_direct);

fprintf('  cond(J)      raw coordinates      = %.6e\n', cond(J42{1}));
fprintf('  cond(S''JS)   physical coordinates = %.6e\n', cond(Jz));
fprintf('  ratio                             = %.4e\n\n', cond(J42{1})/cond(Jz));
fprintf('  CRB_r1 direct backslash  = %.15e m^2\n', CRB_direct);
fprintf('  CRB_r1 scaled Cholesky   = %.15e m^2\n', CRB_scaled);
fprintf('  relative difference      = %.3e  (tol %.1e)\n\n', inv_rel, GATE_G2_REL);
if inv_rel > GATE_G2_REL
    error('wb_crb_d2_paperconfig:gateG2', ...
        'GATE G2 FAILED (rel %.3e). CRB is not reparameterisation-invariant here.', ...
        inv_rel);
end
fprintf('  GATE G2 PASSED. PD-3''s companion claim holds: the BOUND is\n');
fprintf('  invariant while cond changes by %.2e. cond is therefore not a\n', ...
        cond(J42{1})/cond(Jz));
fprintf('  property of the statistical model, and no claim about\n');
fprintf('  identifiability may rest on it.\n\n');

%% ========================================================================
%  SECTION 6: CSV EXPORT
% =========================================================================

ts = datestr(now, 'yyyymmdd_HHMMSS');

fn_p = sprintf('wb_crb_d2_paperconfig_ensemble_%s.csv', ts);
T_p = array2table(PR, 'VariableNames', {'conv_id','seed', ...
    'n_retained_of7','n_discarded_of7','cond_FULL_matrix', ...
    'cond_RETAINED_subspace','sqrtCRB_r1_pinv_m','sqrtCRB_r2_pinv_m', ...
    'sqrtCRB_r1_full_m','sqrtCRB_r2_full_m','sqrtCRB_th1_pinv_deg', ...
    'sqrtCRB_th2_pinv_deg','trunc_bias_r1_dB','trunc_bias_r2_dB'});
writetable(T_p, fn_p);

fn_l = sprintf('wb_crb_d2_paperconfig_legacy_%s.csv', ts);
T_l = table(lab(:), got, ref, rel, 'VariableNames', ...
    {'quantity','this_run','committed_CSV','rel_error'});
writetable(T_l, fn_l);

fn_c = sprintf('wb_crb_d2_paperconfig_CJ_%s.csv', ts);
T_c = table(cj_rows(:,1), cell2mat(cj_rows(:,2)), cell2mat(cj_rows(:,3)), ...
    cell2mat(cj_rows(:,5)), cell2mat(cj_rows(:,6)), 'VariableNames', ...
    {'case','n_params','max_abs_offdiag_CJ','cond_CJ','rho_eff_after_nuisance'});
writetable(T_c, fn_c);

if ~isempty(proj_rows)
    fn_j = sprintf('wb_crb_d2_paperconfig_proj_%s.csv', ts);
    T_j = table(proj_rows(:,1), cell2mat(proj_rows(:,2)), ...
        cell2mat(proj_rows(:,3)), proj_rows(:,4), cell2mat(proj_rows(:,5)), ...
        cell2mat(proj_rows(:,6)), cell2mat(proj_rows(:,7)), 'VariableNames', ...
        {'convention','path','idx_discarded','dominant_parameter','s_i', ...
         'proj_vi_gr','omitted_term_m2'});
    writetable(T_j, fn_j);
    fprintf('  Exported: %s\n', fn_j);
end
fprintf('  Exported: %s\n', fn_p);
fprintf('  Exported: %s\n', fn_l);
fprintf('  Exported: %s\n\n', fn_c);

%% ========================================================================
%  SECTION 7: VERDICT
% =========================================================================

fprintf('=============================================================\n');
fprintf('  VERDICT -- DECISION INPUT FOR THE GLOBECOM RESUBMISSION\n');
fprintf('=============================================================\n\n');
fprintf('  GATE G1 (legacy CSV reproduced)      : PASSED\n');
fprintf('  GATE G2 (CRB reparam. invariance)    : PASSED\n\n');
fprintf('  Camera-ready sentence, as printed:\n');
fprintf('    "retains 5 of 7 (cond(J_WB) ~ 2.2e4), sqrt(CRB_r1) ~ 27.1 mm,\n');
fprintf('     sqrt(CRB_r2) ~ 59.9 mm, at the default operating point"\n\n');
fprintf('  Same check at the ACTUAL default operating point\n');
fprintf('  (M = 256, K_s = 512, Delta_f = 120 kHz, seed 42, paper SNR):\n');
fprintf('    retains %d of 7, discards %d of 7\n', PR(1,3), PR(1,4));
fprintf('    cond FULL matrix       = %.4e\n', PR(1,5));
fprintf('    cond RETAINED subspace = %.4e\n', PR(1,6));
fprintf('    sqrt(CRB_r1) = %.4f mm\n', PR(1,9)*1e3);
fprintf('    sqrt(CRB_r2) = %.4f mm\n\n', PR(1,10)*1e3);
fprintf('  NOTHING in this script changes the camera-ready or arXiv v3.\n');
fprintf('  Both are submitted. This is decision input only, and material\n');
fprintf('  for the Paper C revision under Addendum A.8.3.\n');
fprintf('\n=============================================================\n');
fprintf('  T-12d PART 2b COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function s = loc_yn(tf)
    if tf, s = 'CONFIRMED'; else, s = '***** REFUTED *****'; end
end

function s = loc_verdict(a)
    if a < 0.1
        s = 'L-66 conclusion SURVIVES (|rho| < 0.1)';
    elseif a > 0.3
        s = '***** GENUINE COLLINEARITY (|rho| > 0.3) *****';
    else
        s = 'INTERMEDIATE (0.1 to 0.3) -- report and decide';
    end
end

function nm = loc_parname(idx)
% Parameter ordering is [omega_1..omega_d, kappa_1..kappa_d, p_1..p_d, N0].
    names7 = {'omega_1','omega_2','kappa_1','kappa_2','p_1','p_2','N0'};
    names4 = {'omega','kappa','p','N0'};
    if idx <= 7 && idx >= 1
        nm = names7{idx};
    else
        nm = names4{idx};
    end
end

function [max_off, cond_CJ, cond_raw, rho_eff] = loc_CJ_report(J, d, ttl)
% LOC_CJ_REPORT  Correlation-form FIM, plus the effective parameter block
% after eliminating the (p_1..p_d, N0) nuisances by Schur complement.
% Every condition number is labelled by matrix and coordinates (L-67).
    J  = (J + J.')/2;
    n  = size(J,1);
    dg = sqrt(diag(J));
    CJ = J ./ (dg * dg.');
    CJ = (CJ + CJ.')/2;
    max_off  = max(abs(CJ - eye(n)), [], 'all');
    cond_CJ  = cond(CJ);
    cond_raw = cond(J);

    fprintf('  --- %s ---\n\n', ttl);
    fprintf('    cond, RAW coordinates        = %.6e\n', cond_raw);
    fprintf('    cond, CORRELATION form C_J   = %.6e\n', cond_CJ);
    fprintf('    max |C_J - I| off-diagonal   = %.6e\n', max_off);
    fprintf('    eig(C_J) = [');
    ev = sort(eig(CJ), 'ascend');
    fprintf(' %.4e', ev); fprintf(' ]\n\n');

    fprintf('    C_J off-diagonals of interest:\n');
    for ii = 1:min(n, 2*d)
        for jj = (ii+1):min(n, 2*d)
            fprintf('      %-9s vs %-9s : %+.6e\n', ...
                loc_parname_n(ii, n), loc_parname_n(jj, n), CJ(ii,jj));
        end
    end

    % Effective block: eliminate the nuisances (p_1..p_d, N0).
    xi = 1:(2*d);  nu = (2*d+1):n;
    Jeff = J(xi,xi) - J(xi,nu) * (J(nu,nu) \ J(nu,xi));
    Jeff = (Jeff + Jeff.')/2;
    de   = sqrt(diag(Jeff));
    CJe  = Jeff ./ (de * de.');
    % rho_eff: the omega_1 vs kappa_1 correlation, which governs CRB_r1.
    rho_eff = CJe(1, d+1);
    fprintf('\n    After eliminating (p, N0): cond(J_eff) raw = %.6e,\n', cond(Jeff));
    fprintf('    cond(C_Jeff) = %.6e, rho_eff(omega_1,kappa_1) = %+.6e\n\n', ...
            cond(CJe), rho_eff);
end

function nm = loc_parname_n(idx, n)
    if n == 7
        names = {'omega_1','omega_2','kappa_1','kappa_2','p_1','p_2','N0'};
    else
        names = {'omega','kappa','p','N0'};
    end
    nm = names{idx};
end

function [J_inv, n_disc, cond_ret] = loc_pinv_legacy(J)
% LOC_PINV_LEGACY  Copied verbatim from loc_pinv_svd in wb_crb_compressed.m.
% NOTE (L-67): n_disc here is the DISCARDED count and cond_ret is over the
% RETAINED subspace only -- the opposite naming convention from
% loc_pinv_svd_diag in the sweep scripts.
    [U, S, V] = svd(J);
    s      = diag(S);
    tol    = 1e-6 * max(s);
    active = s > tol;
    s_inv  = zeros(size(s));
    s_inv(active) = 1 ./ s(active);
    J_inv  = V * diag(s_inv) * U';
    n_disc = sum(~active);
    if any(active)
        cond_ret = max(s(active)) / min(s(active));
    else
        cond_ret = Inf;
    end
end

function [J_inv, n_ret, n_disc, cond_full, cond_ret] = loc_pinv_report(J, rel_tol)
% LOC_PINV_REPORT  Same arithmetic, both counts and both condition
% numbers returned explicitly so neither can be misread (L-67).
    [U, S, V] = svd(J);
    s      = diag(S);
    tol    = rel_tol * max(s);
    active = s > tol;
    s_inv  = zeros(size(s));
    s_inv(active) = 1 ./ s(active);
    J_inv  = V * diag(s_inv) * U';
    n_ret  = sum(active);
    n_disc = sum(~active);
    cond_full = max(s) / min(s);
    if any(active)
        cond_ret = max(s(active)) / min(s(active));
    else
        cond_ret = Inf;
    end
end

function J = loc_fim_d(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap, use_floor)
% LOC_FIM_D  Per-subcarrier Slepian-Bangs FIM for
% eta = [omega_1..omega_d, kappa_1..kappa_d, p_1..p_d, N0].
% Body copied from loc_compute_fim_multipath in wb_crb_compressed.m.
% use_floor selects the legacy R_y regularisation (+1e-12*I), which the
% GLOBECOM pipeline (loc_compute_fim_single) does NOT apply.
    omega = omega(:); kappa = kappa(:); p = p(:);
    d_loc = numel(omega);
    N_RF_loc = size(W, 2);
    n_par = 3*d_loc + 1;
    m_bar2 = m_bar.^2;

    WtW = W' * W;
    Ry  = N0 * WtW;
    dv  = zeros(N_RF_loc, d_loc);
    am  = zeros(numel(m_bar), d_loc);
    for el = 1:d_loc
        a_el = exp(1j*alpha_k*omega(el)*m_bar - 1j*alpha_k*kappa(el)*m_bar2);
        am(:, el) = a_el;
        dv(:, el) = W' * a_el;
        Ry = Ry + p(el) * (dv(:,el) * dv(:,el)');
    end
    if use_floor
        Ry = (Ry + Ry')/2 + 1e-12 * eye(N_RF_loc);
    end
    Ry_inv = inv(Ry); %#ok<MINV>

    dR = cell(n_par, 1);
    for el = 1:d_loc
        a_el = am(:, el);
        Wd   = dv(:, el);
        Wd_o = W' * (1j * alpha_k * (m_bar .* a_el));
        dR{el} = p(el) * (Wd_o * Wd' + Wd * Wd_o');
        Wd_k = W' * (-1j * alpha_k * (m_bar2 .* a_el));
        dR{d_loc + el} = p(el) * (Wd_k * Wd' + Wd * Wd_k');
        dR{2*d_loc + el} = Wd * Wd';
    end
    dR{n_par} = WtW;

    J = zeros(n_par);
    for ii = 1:n_par
        Ry_inv_dRi = Ry_inv * dR{ii};
        for jj = ii:n_par
            val = N_snap * real(trace(Ry_inv_dRi * Ry_inv * dR{jj}));
            J(ii,jj) = val;
            J(jj,ii) = val;
        end
    end
end
