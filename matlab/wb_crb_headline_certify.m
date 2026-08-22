% =========================================================================
% wb_crb_headline_certify.m
% =========================================================================
% T-12d Part 1 -- GATE 0 CERTIFICATION OF THE GLOBECOM HEADLINE FIGURES.
%
% VERSION 2 (2026-08-20), supersedes v1 of the same date. v1 was run at
% 13:28:51 and PASSED both gates; its five deltas are hardcoded below as
% a regression constant. v2 adds Section 6A (regression against v1) and
% Section 6B (Part 2b.3 discarded-direction projections, narrowband and
% wideband halves). Sections 1 through 6 are UNCHANGED; the regression
% gate hard-errors if any of them moves. Author-approved before writing.
%
% PURPOSE
%
% T-12c established that the pipeline's 1e-6 relative SVD tolerance
% truncates 2 of 4 directions at the narrowband anchor, making CRB_r_NB
% optimistically small by 3.51e-05 relative (1.525851e-04 dB). The
% argument that this bias largely cancels in ratios is sound, but it is
% an ARGUMENT. This script replaces it with a P-RUN.
%
% The GLOBECOM 2026 camera-ready is submitted via IEEE Conference eXpress
% and arXiv v3 is posted. Neither can be edited. This script certifies
% that the five headline figures are unaffected by the truncation, by
% recomputing every one of them with FULL inverses (backslash) and
% reporting the signed delta against each committed value.
%
% SCOPE FENCE (design point D9, author-confirmed)
%
% This script certifies NUMBERS ONLY. It does not and cannot restore the
% Section 7 certification partially retracted in the 2026-08-20
% POST-CONSULTATION ADDENDUM. The camera-ready's two-path sentence writes
% cond(J_WB) ~ 2.2e4 alongside "retains 5 of 7 informative directions";
% under the paper's own 1e-6 cutoff those two halves are mutually
% inconsistent, since two discarded directions force the full
% seven-dimensional condition number to at least 1e6. The number is
% correct and the rank count is correct; the SYMBOL names the wrong
% matrix. That defect is uncorrectable in the camera-ready and is booked
% for the Paper C fix under PaperC_Revision_Foundation.md Addendum A.8.3.
% A PASS below must not be read as a clean bill of health on the
% manuscript text.
%
% WHAT IS BEING CERTIFIED (pinned against source, not assumed)
%
%   Narrowband anchor. wb_crb_globecom2026.m Test B evaluates
%   B = 0.12 MHz, hence K_val = round(0.12e6/120e3) = 1, hence the
%   K_val == 1 branch, which calls loc_compute_fim_single with alpha = 1.0
%   hardcoded. So the "B -> 0" anchor is a single alpha = 1 build.
%
%   B = 400 MHz point. wb_crb_globecom2026.m line 138 sets
%   K_s_loc = min(512, K_val). At B = 400 MHz, K_val = 3333 but only 512
%   DECIMATED subcarriers are summed, via
%   idx_s = round(linspace(1, K_val, K_s_loc)). Rebuilding this point at
%   full sampling would produce a different number and mis-score the gate.
%
%   Delta_DD. wb_crb_globecom2026.m line 177 computes
%   data_r = 10*log10(K_s_used), a CLOSED FORM containing no FIM. Its
%   delta under any inverse path is identically zero by construction.
%   Hence Delta_GD = Total_dB - Delta_DD carries exactly the Total_dB
%   delta, and the five-row table has at most three distinct nonzero
%   entries.
%
% DESIGN POINTS (author-confirmed 2026-08-20, before this was written)
%
%   D1. Standalone new file in matlab/, run from matlab/. Reads no CSV,
%       modifies nothing, calls nothing else. Every reference value is a
%       hardcoded pre-registered constant, so the T-12d Part 3 CSV
%       relocation cannot break this script.
%
%   D2. Parameter block and combiner verbatim from
%       wb_crb_anchor_rank_diag.m Section 1. rng(42,'twister') with W the
%       FIRST consumer of the random stream. Verified this session that W
%       is also the first consumer in wb_crb_globecom2026.m (seed at
%       line 35, W at line 68, nothing random between), so the combiner
%       is bit-identical across all six scripts.
%
%   D3. loc_compute_fim_single and loc_pinv_svd_diag copied verbatim.
%       loc_pinv_svd_tol added ONLY for the 1e-12 branch. Note that
%       loc_pinv_svd (wb_crb_globecom2026.m) and loc_pinv_svd_diag
%       (the sweep scripts) perform IDENTICAL arithmetic -- same
%       1e-6*max(s) cutoff, same reciprocal, same V*diag*U' -- and differ
%       only in what they report. Verified line by line this session.
%       The pipeline branch below is therefore bit-identical to what
%       produced the committed figures.
%
%   D4. GATE 0R (reproduction) -- HARD ERROR. The pipeline path must
%       reproduce the committed values at better than 1e-10 relative
%       before any delta is trusted. If it does not, this environment
%       differs from the one that produced the camera-ready and every
%       downstream number is meaningless. T-12b byte-identical-sanity-gate
%       precedent.
%
%   D5. GATE 0 (certification) -- HALTING at 1e-3 dB, per the T-12d
%       starter prompt. This departs from the sprint's usual
%       report-do-not-halt convention deliberately: a failure here is a
%       published-number issue, not a housekeeping one.
%
%   D6. L-67 REPORTING DISCIPLINE. n_singular means opposite things in
%       two helpers in this repository. Every rank count below is printed
%       as "retained R of n" AND "discarded n-R of n" explicitly, at both
%       tolerances, for both FIMs. Every condition number is labelled
%       full-matrix or retained-subspace. No bare n_singular column
%       appears in the exported CSV.
%
% PRE-REGISTERED PREDICTIONS (recorded in writing before the run)
%
%   PC-1. sqrt(CRB_r) narrowband, full inverse = 11.948317524 mm (P-RUN,
%         wb_crb_anchor_rank_diag.m Gate A1), against 11.948107630 mm on
%         the pipeline path. Delta +1.525851395e-04 dB. The committed
%         11.948 mm is unchanged at every printed digit.
%   PC-2. The Delta_DD delta is EXACTLY ZERO, algebraically, since
%         10*log10(512) contains no FIM.
%   PC-3. Total_dB and Delta_GD shift by the SAME amount, since
%         Delta_GD = Total_dB - Delta_DD and PC-2 holds.
%   PC-4. Sign: every nonzero delta is POSITIVE. Truncation discards
%         large 1/sigma terms, so the pipeline CRB_NB is optimistically
%         small; restoring it raises the numerator of Total_dB.
%   PC-5. Magnitude: every delta lies in [0, 1.6e-04] dB, about 6x under
%         the gate. The one thing this script genuinely MEASURES rather
%         than confirms is whether J_wb(K_s=512) also truncates at 1e-6.
%         T-12c measured 4 retained of 4 for the REPEATED-CENTRE FIMs,
%         which are a different construction; the true wideband FIM's
%         rank at the pipeline tolerance has never been reported. If it
%         truncates too, the deltas partially cancel and land BELOW
%         1.5e-04 dB. If it does not, they land ON it.
%   PC-6. q_c = 21.3620597909852 reproduces from this script's own W,
%         confirming the combiner is the seed-42 one.
%
% PROVENANCE OF THE REFERENCE CONSTANTS
%
%   REF_SQRT_WB_M, REF_TOTAL_DB, REF_DD_DB, REF_GD_DB are read directly
%   from the committed CSV wb_crb_ks_sweep_20260812_203138.csv, row
%   K_s = 512, at full stored precision. They are hardcoded here rather
%   than loaded, per D1.
%
%   REF_SQRT_NB_M and PRED_NB_FULL_MM and PRED_OFFSET_DB are P-RUN
%   console values from wb_crb_anchor_rank_diag.m (author-run
%   2026-08-20 07:57:48).
%
%   No reference constant below is derived, back-solved or recomputed
%   from another. Each is a directly committed or directly measured
%   value. Note for the record: the K_s = 1 anchor of wb_crb_ks_sweep.m
%   and the B = 0.12 MHz anchor of wb_crb_globecom2026.m are the SAME
%   alpha = 1 build, notwithstanding a header comment in the former
%   asserting they are "a different bandwidth entirely". They agree to
%   1.9e-11 relative. This is why the T-11 CSV can supply 15-digit
%   references for a GLOBECOM figure. The observation is recorded here;
%   nothing in this script depends on it.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12d Part 1, follow-up to T-12c P-RUN (C)
%          (wb_crb_anchor_rank_diag.m).
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

% ---- Committed reference values (see PROVENANCE above) -----------------
REF_SQRT_NB_M   = 11.948107630e-3;        % m, P-RUN, pipeline path
REF_SQRT_WB_M   = 0.000487117880046124;   % m, committed CSV, K_s = 512
REF_TOTAL_DB    = 27.7933011026567;       % dB, committed CSV
REF_DD_DB       = 27.0926996097583;       % dB, committed CSV
REF_GD_DB       = 0.700601492898382;      % dB, committed CSV

% ---- Manuscript printed values (what the camera-ready actually says) ---
MS_SQRT_NB_MM   = 11.948;                 % mm
MS_SQRT_WB_UM   = 487.12;                 % um
MS_TOTAL_DB     = 27.793;
MS_DD_DB        = 27.093;
MS_GD_DB        = 0.700;

% ---- Pre-registered predictions ---------------------------------------
PRED_NB_FULL_MM = 11.948317524;           % mm, P-RUN full inverse
PRED_OFFSET_DB  = 1.525851395e-04;        % dB, P-RUN Gate A1
PRED_QC         = 21.3620597909852;       % P-RUN

% ---- v2 REGRESSION constants (P-RUN, this script v1, 2026-08-20 13:28:51)
% Section 6B must not perturb Sections 1-6. These five deltas are asserted
% bit-identical to the v1 run before the new section is trusted.
REG_DELTA_BA = [1.52585139538117e-04; 5.55205573151759e-07; ...
                1.52029933968123e-04; 0.0; 1.52029933968123e-04];
REG_TOL_REL  = 1e-12;

% ---- Section 6B reference values ---------------------------------------
% NOT pre-registered predictions. These are Claude-side arithmetic
% performed AFTER the v1 run, on the V2_kappa and s_i columns of the
% exported file wb_crb_headline_certify_sv_20260820_132851.csv. The
% purpose of the re-run is solely to convert them from a Claude-side check
% into a P-RUN, because the decomposition is destined for Paper C revision
% text under PaperC_Revision_Foundation.md Addendum A.8.3 and P-CALC
% requires manuscript-facing numbers to trace to an author-executed run.
% Units: m^2, i.e. CRB_r units, since g_r = sqrt(jac_r)*e_2 carries the
% range Jacobian. The equivalent values in bare [J^-1]_22 units are
% 9.701301e-17 and 5.867240e-22.
REF6B_OMIT_NB   = 5.015726e-09;   % sum over discarded i of (v_i' g_r)^2/s_i
REF6B_OMIT_WB   = 3.033456e-14;
REF6B_BIAS_RATIO = 274.83;        % NB relative bias / WB relative bias
GATE_6B_REL     = 1e-6;           % identity check, REPORTED not halting

% ---- Gate tolerances ---------------------------------------------------
GATE_0R_REL     = 1e-10;                  % reproduction, HARD ERROR
GATE_0_DB       = 1e-3;                   % certification, HALTING
TOL_PIPELINE    = 1e-6;                   % pipeline relative SVD tol
TOL_TIGHT       = 1e-12;                  % alternative tolerance

fprintf('=============================================================\n');
fprintf('  T-12d PART 1 -- GLOBECOM HEADLINE FIGURE CERTIFICATION\n');
fprintf('=============================================================\n\n');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (verbatim from wb_crb_anchor_rank_diag.m)
% =========================================================================

fc      = 28e9;
c0      = 3e8;
lam_c   = c0 / fc;
d_ant   = lam_c / 2;
M       = 256;
N_RF    = 16;
Delta_f = 120e3;
B_val   = 400e6;

L       = 1;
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
W     = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));

jac_r   = (r_true^2 / c_chirp)^2;   % (dr/dkappa)^2, kappa = c_chirp / r
par_lab = {'omega', 'kappa', 'p', 'N0'};

% Combiner identity check (PC-6).
a_c   = exp(1j*omega_true*m_bar - 1j*kappa_true*m_bar.^2);
Q     = W' * W;
b_c   = W' * a_c;
q_c   = real(b_c' * (Q \ b_c));
rho_0 = p_true * q_c / N0_true;
qc_rel = abs(q_c - PRED_QC) / PRED_QC;

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m\n', theta_true_deg, r_true);
fprintf('  p=%.4f, N0=%.4f (SNR=%d dB), N=%d snapshots\n', ...
        p_true, N0_true, SNR_dB, N_snap);
fprintf('  q_c = %.13f  (PC-6 prediction %.13f, rel %.3e)\n', ...
        q_c, PRED_QC, qc_rel);
fprintf('  rho_0 = %.12f (%.4f dB)\n\n', rho_0, 10*log10(rho_0));

if qc_rel > 1e-12
    error('wb_crb_headline_certify:combiner', ...
        ['PC-6 FAILED. q_c = %.13f against %.13f (rel %.3e). The ' ...
         'combiner is not the seed-42 one. STOP.'], ...
        q_c, PRED_QC, qc_rel);
end

%% ========================================================================
%  SECTION 2: BUILD THE TWO FIMs
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 2: FIM ASSEMBLY\n');
fprintf('=============================================================\n\n');

% ---- (i) Narrowband anchor: B = 0.12 MHz -> K_val = 1 -> alpha = 1.0 ---
K_val_nb = max(1, round(0.12e6 / Delta_f));
if K_val_nb ~= 1
    error('wb_crb_headline_certify:nb_branch', ...
        ['K_val at B = 0.12 MHz is %d, not 1, so the GLOBECOM K_val==1 ' ...
         'branch is not the one being reproduced. STOP.'], K_val_nb);
end
J_nb = loc_compute_fim_single(omega_true, kappa_true, p_true, N0_true, ...
                              1.0, m_bar, W, N_snap);
fprintf('  J_nb  : B = 0.12 MHz, K_val = 1, single alpha = 1.0 build.\n');

% ---- (ii) B = 400 MHz point: K_s = min(512, K_val), decimated ----------
K_val_wb = max(1, round(B_val / Delta_f));
if K_val_wb ~= 3333
    error('wb_crb_headline_certify:K_mismatch', ...
        'K_val_wb = %d, expected 3333. STOP.', K_val_wb);
end
K_s_loc = min(512, K_val_wb);
if K_s_loc ~= 512
    error('wb_crb_headline_certify:Ks_mismatch', ...
        'K_s_loc = %d, expected 512. STOP.', K_s_loc);
end

k_v    = (0:K_val_wb-1).';
f_v    = fc + (k_v - (K_val_wb-1)/2) * Delta_f;
al_v   = f_v / fc;
idx_s  = round(linspace(1, K_val_wb, K_s_loc));
al_sub = al_v(idx_s);

J_wb = zeros(3*L+1);
for ks = 1:K_s_loc
    J_wb = J_wb + loc_compute_fim_single(omega_true, kappa_true, ...
        p_true, N0_true, al_sub(ks), m_bar, W, N_snap);
end
fprintf('  J_wb  : B = %.0f MHz, K_val = %d, K_s = %d decimated builds.\n', ...
        B_val/1e6, K_val_wb, K_s_loc);
fprintf('          alpha range [%.9f, %.9f]\n\n', min(al_sub), max(al_sub));

% ---- Hygiene, HARD ERROR ----------------------------------------------
for jj = 1:2
    if jj == 1, Jh = J_nb; nm = 'J_nb'; else, Jh = J_wb; nm = 'J_wb'; end
    sym_rel = norm(Jh - Jh.', 'fro') / norm(Jh, 'fro');
    if ~all(isfinite(Jh(:))) || sym_rel > 1e-12
        error('wb_crb_headline_certify:hygiene', ...
            ['HYGIENE FAILED for %s. finite = %d, symmetry rel = %.3e ' ...
             '(tol 1e-12). STOP and diagnose.'], ...
            nm, all(isfinite(Jh(:))), sym_rel);
    end
    fprintf('  HYGIENE PASSED for %s (symmetric to %.3e).\n', nm, sym_rel);
end
fprintf('\n');

%% ========================================================================
%  SECTION 3: SINGULAR STRUCTURE, L-67 REPORTING DISCIPLINE (D6)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 3: SINGULAR STRUCTURE OF BOTH FIMs\n');
fprintf('=============================================================\n\n');
fprintf('  L-67 NOTE. n_singular means RETAINED in loc_pinv_svd_diag and\n');
fprintf('  DISCARDED in loc_pinv_svd. Both counts are printed below, and\n');
fprintf('  every cond is labelled full-matrix or retained-subspace, so\n');
fprintf('  neither can be misread. No bare n_singular is exported.\n\n');

n_ret   = zeros(2, 2);   % (FIM, tol) retained
n_dis   = zeros(2, 2);   % (FIM, tol) discarded
cond_fl = zeros(2, 1);   % full-matrix condition number
cond_rs = zeros(2, 2);   % retained-subspace condition number
sv_store = cell(2, 1);
Vc_store = cell(2, 1);
V_store  = cell(2, 1);   % signed V, needed for the Section 6B projections
act_store = cell(2, 1);  % logical, retained at the pipeline tolerance

for jj = 1:2
    if jj == 1, Jh = J_nb; nm = 'J_nb (B = 0.12 MHz, K_s = 1)';
    else,       Jh = J_wb; nm = 'J_wb (B = 400 MHz, K_s = 512)'; end

    [~, Sh, Vh] = svd(Jh);
    s   = diag(Sh);
    srt = s / s(1);
    n_all = length(s);

    act_p = s > TOL_PIPELINE * s(1);
    act_t = s > TOL_TIGHT    * s(1);
    n_ret(jj,1) = sum(act_p);  n_dis(jj,1) = n_all - sum(act_p);
    n_ret(jj,2) = sum(act_t);  n_dis(jj,2) = n_all - sum(act_t);
    cond_fl(jj) = s(1) / s(end);
    cond_rs(jj,1) = max(s(act_p)) / min(s(act_p));
    cond_rs(jj,2) = max(s(act_t)) / min(s(act_t));

    sv_store{jj}  = [s, srt];
    Vc_store{jj}  = abs(Vh).^2;
    V_store{jj}   = Vh;
    act_store{jj} = act_p;

    fprintf('  --- %s ---\n\n', nm);
    fprintf('  idx |  s_i          | s_i/s_max   | kept@1e-6 | kept@1e-12\n');
    fprintf('  ----+---------------+-------------+-----------+-----------\n');
    for ii = 1:n_all
        fprintf('   %2d | %13.6e | %11.4e |     %d     |     %d\n', ...
            ii, s(ii), srt(ii), double(act_p(ii)), double(act_t(ii)));
    end
    fprintf('\n  cond, FULL matrix (all %d singular values) : %.6e\n', ...
            n_all, cond_fl(jj));
    fprintf('  @1e-6  : retained %d of %d, discarded %d of %d, ', ...
            n_ret(jj,1), n_all, n_dis(jj,1), n_all);
    fprintf('cond of RETAINED subspace = %.6e\n', cond_rs(jj,1));
    fprintf('  @1e-12 : retained %d of %d, discarded %d of %d, ', ...
            n_ret(jj,2), n_all, n_dis(jj,2), n_all);
    fprintf('cond of RETAINED subspace = %.6e\n\n', cond_rs(jj,2));

    fprintf('  Parameter composition |V(:,j)|^2\n');
    fprintf('  idx |   %-7s |   %-7s |   %-7s |   %-7s\n', par_lab{:});
    fprintf('  ----+-----------+-----------+-----------+-----------\n');
    Vc = Vc_store{jj};
    for ii = 1:n_all
        fprintf('   %2d | %9.6f | %9.6f | %9.6f | %9.6f\n', ...
            ii, Vc(1,ii), Vc(2,ii), Vc(3,ii), Vc(4,ii));
    end
    fprintf('\n');
end

fprintf('  PC-5 is decided here: J_wb retains %d of 4 at the pipeline\n', ...
        n_ret(2,1));
if n_ret(2,1) == 4
    fprintf('  tolerance, so the deltas below do NOT cancel and should\n');
    fprintf('  land ON 1.53e-04 dB.\n\n');
else
    fprintf('  tolerance, so the deltas below PARTIALLY CANCEL and should\n');
    fprintf('  land BELOW 1.53e-04 dB.\n\n');
end

%% ========================================================================
%  SECTION 4: THREE-WAY INVERSION
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 4: CRB_r THREE WAYS, BOTH FIMs\n');
fprintf('=============================================================\n\n');

% (a) pipeline: verbatim loc_pinv_svd_diag, relative tol 1e-6
[Jinv_nb_a, ~, ~] = loc_pinv_svd_diag(J_nb);
[Jinv_wb_a, ~, ~] = loc_pinv_svd_diag(J_wb);
CRB_nb_a = Jinv_nb_a(2,2) * jac_r;
CRB_wb_a = Jinv_wb_a(2,2) * jac_r;

% (b) full inverse, no truncation
Jinv_nb_b = J_nb \ eye(size(J_nb,1));
Jinv_wb_b = J_wb \ eye(size(J_wb,1));
CRB_nb_b  = Jinv_nb_b(2,2) * jac_r;
CRB_wb_b  = Jinv_wb_b(2,2) * jac_r;
rcond_nb  = rcond(J_nb);
rcond_wb  = rcond(J_wb);

% (c) pseudoinverse at a tight tolerance
[Jinv_nb_c, ~, ~] = loc_pinv_svd_tol(J_nb, TOL_TIGHT);
[Jinv_wb_c, ~, ~] = loc_pinv_svd_tol(J_wb, TOL_TIGHT);
CRB_nb_c = Jinv_nb_c(2,2) * jac_r;
CRB_wb_c = Jinv_wb_c(2,2) * jac_r;

fprintf('  path                     | sqrt(CRB_r) NB [mm] | sqrt(CRB_r) WB [um]\n');
fprintf('  -------------------------+---------------------+--------------------\n');
fprintf('  (a) pinv 1e-6 (PIPELINE) |    %14.9f |   %15.9f\n', ...
        sqrt(CRB_nb_a)*1e3, sqrt(CRB_wb_a)*1e6);
fprintf('  (b) full inverse         |    %14.9f |   %15.9f\n', ...
        sqrt(CRB_nb_b)*1e3, sqrt(CRB_wb_b)*1e6);
fprintf('  (c) pinv 1e-12           |    %14.9f |   %15.9f\n', ...
        sqrt(CRB_nb_c)*1e3, sqrt(CRB_wb_c)*1e6);
fprintf('\n  rcond(J_nb) = %.4e,  rcond(J_wb) = %.4e\n', rcond_nb, rcond_wb);
fprintf('  PC-1 prediction for (b) NB : %.9f mm\n\n', PRED_NB_FULL_MM);

%% ========================================================================
%  SECTION 5: GATE 0R -- REPRODUCTION (HARD ERROR, D4)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 5: GATE 0R -- PIPELINE REPRODUCTION (HARD ERROR)\n');
fprintf('=============================================================\n\n');

Total_a = 10*log10(CRB_nb_a / CRB_wb_a);
DD_a    = 10*log10(K_s_loc);
GD_a    = Total_a - DD_a;

rep_name = {'sqrt(CRB_r) NB [m]', 'sqrt(CRB_r) WB [m]', ...
            'Total_dB', 'Delta_DD_dB', 'Delta_GD_dB'};
rep_got  = [sqrt(CRB_nb_a); sqrt(CRB_wb_a); Total_a; DD_a; GD_a];
rep_ref  = [REF_SQRT_NB_M;  REF_SQRT_WB_M;  REF_TOTAL_DB; REF_DD_DB; REF_GD_DB];
rep_rel  = abs(rep_got - rep_ref) ./ abs(rep_ref);

fprintf('  quantity             | recomputed          | committed           | rel\n');
fprintf('  ---------------------+---------------------+---------------------+---------\n');
for ii = 1:5
    fprintf('  %-20s | %19.12g | %19.12g | %.2e\n', ...
        rep_name{ii}, rep_got(ii), rep_ref(ii), rep_rel(ii));
end

% The NB reference is a P-RUN console value printed to 11 significant
% figures, so it cannot be gated harder than its own precision.
rep_tol = [1e-9; GATE_0R_REL; GATE_0R_REL; GATE_0R_REL; GATE_0R_REL];
gate_0R_fail = rep_rel > rep_tol;

fprintf('\n');
if any(gate_0R_fail)
    for ii = find(gate_0R_fail).'
        fprintf('  ***** %s: rel %.3e exceeds tol %.1e *****\n', ...
                rep_name{ii}, rep_rel(ii), rep_tol(ii));
    end
    error('wb_crb_headline_certify:gate0R', ...
        ['GATE 0R FAILED. The pipeline path does not reproduce the ' ...
         'committed values. This environment differs from the one that ' ...
         'produced the camera-ready; every delta below would be ' ...
         'meaningless. STOP and report to the author.']);
end
fprintf('  GATE 0R PASSED. The pipeline path reproduces all five\n');
fprintf('  committed values. Max rel = %.3e. Deltas below are trustworthy.\n\n', ...
        max(rep_rel));

%% ========================================================================
%  SECTION 6: GATE 0 -- CERTIFICATION (HALTING, D5)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 6: GATE 0 -- FULL-INVERSE CERTIFICATION (HALTING)\n');
fprintf('=============================================================\n\n');

Total_b = 10*log10(CRB_nb_b / CRB_wb_b);
DD_b    = 10*log10(K_s_loc);          % closed form, no FIM (PC-2)
GD_b    = Total_b - DD_b;

Total_c = 10*log10(CRB_nb_c / CRB_wb_c);
DD_c    = 10*log10(K_s_loc);
GD_c    = Total_c - DD_c;

% Deltas in dB. Amplitude quantities use 20*log10 of the ratio; quantities
% already in dB use a plain difference.
d_nb_ba = 20*log10(sqrt(CRB_nb_b) / sqrt(CRB_nb_a));
d_wb_ba = 20*log10(sqrt(CRB_wb_b) / sqrt(CRB_wb_a));
d_T_ba  = Total_b - Total_a;
d_DD_ba = DD_b    - DD_a;
d_GD_ba = GD_b    - GD_a;

d_nb_ca = 20*log10(sqrt(CRB_nb_c) / sqrt(CRB_nb_a));
d_wb_ca = 20*log10(sqrt(CRB_wb_c) / sqrt(CRB_wb_a));
d_T_ca  = Total_c - Total_a;
d_DD_ca = DD_c    - DD_a;
d_GD_ca = GD_c    - GD_a;

ms_name = {'sqrt(CRB_r) NB', 'sqrt(CRB_r) B=400MHz', 'Total_dB', ...
           'Delta_DD', 'Delta_GD'};
ms_unit = {'mm', 'um', 'dB', 'dB', 'dB'};
ms_val  = [MS_SQRT_NB_MM; MS_SQRT_WB_UM; MS_TOTAL_DB; MS_DD_DB; MS_GD_DB];
pipe_val = [sqrt(CRB_nb_a)*1e3; sqrt(CRB_wb_a)*1e6; Total_a; DD_a; GD_a];
full_val = [sqrt(CRB_nb_b)*1e3; sqrt(CRB_wb_b)*1e6; Total_b; DD_b; GD_b];
d_ba     = [d_nb_ba; d_wb_ba; d_T_ba; d_DD_ba; d_GD_ba];
d_ca     = [d_nb_ca; d_wb_ca; d_T_ca; d_DD_ca; d_GD_ca];

fprintf('  Committed manuscript value vs full-inverse recomputation.\n');
fprintf('  Delta is signed, in dB: amplitudes via 20*log10(full/pipe),\n');
fprintf('  dB quantities via plain difference.\n\n');
fprintf('  quantity              | unit | committed | pipeline      | full inverse  | delta (b-a) [dB] | delta (c-a) [dB]\n');
fprintf('  ----------------------+------+-----------+---------------+---------------+------------------+-----------------\n');
for ii = 1:5
    fprintf('  %-21s | %-4s | %9.5g | %13.9g | %13.9g |    %+.6e |   %+.6e\n', ...
        ms_name{ii}, ms_unit{ii}, ms_val(ii), pipe_val(ii), full_val(ii), ...
        d_ba(ii), d_ca(ii));
end

max_d_ba = max(abs(d_ba));
max_d_ca = max(abs(d_ca));
max_d    = max(max_d_ba, max_d_ca);

fprintf('\n  Max |delta| (full inverse vs pipeline) = %.6e dB\n', max_d_ba);
fprintf('  Max |delta| (pinv 1e-12  vs pipeline) = %.6e dB\n', max_d_ca);
fprintf('  GATE 0 tolerance                      = %.1e dB\n\n', GATE_0_DB);

% ---- Prediction scoring ------------------------------------------------
fprintf('  PREDICTION SCORING\n\n');
pc1_nb_mm  = sqrt(CRB_nb_b)*1e3;
pc1_ok     = abs(pc1_nb_mm - PRED_NB_FULL_MM) < 1e-6;
pc2_ok     = (d_DD_ba == 0) && (d_DD_ca == 0);
pc3_ok     = abs(d_T_ba - d_GD_ba) < 1e-12;
pc4_ok     = all(d_ba >= -1e-15);
pc5_ok     = all(abs(d_ba) <= 1.6e-04);
fprintf('  PC-1  NB full inverse = %.9f mm vs %.9f    : %s\n', ...
        pc1_nb_mm, PRED_NB_FULL_MM, loc_yn(pc1_ok));
fprintf('  PC-2  Delta_DD delta exactly zero (%.3e, %.3e)  : %s\n', ...
        d_DD_ba, d_DD_ca, loc_yn(pc2_ok));
fprintf('  PC-3  Total and Delta_GD shift equally (diff %.2e) : %s\n', ...
        abs(d_T_ba - d_GD_ba), loc_yn(pc3_ok));
fprintf('  PC-4  every delta non-negative                    : %s\n', ...
        loc_yn(pc4_ok));
fprintf('  PC-5  every |delta| <= 1.6e-04 dB (max %.3e)      : %s\n', ...
        max_d_ba, loc_yn(pc5_ok));
fprintf('  PC-6  q_c reproduces seed-42 combiner             : %s\n\n', ...
        loc_yn(qc_rel <= 1e-12));

fprintf('  Offset at the NB anchor  = %.9e dB\n', d_nb_ba);
fprintf('  P-RUN reference (Gate A1)= %.9e dB\n', PRED_OFFSET_DB);
fprintf('  difference               = %+.3e dB\n\n', d_nb_ba - PRED_OFFSET_DB);

gate_0_pass = (max_d < GATE_0_DB);

%% ========================================================================
%  SECTION 6A: v2 REGRESSION -- Section 6B must change nothing (HARD ERROR)
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 6A: v2 REGRESSION AGAINST THE v1 RUN\n');
fprintf('=============================================================\n\n');

reg_rel = abs(d_ba - REG_DELTA_BA) ./ max(abs(REG_DELTA_BA), eps);
fprintf('  quantity              | v2 delta [dB]   | v1 delta [dB]   | rel\n');
fprintf('  ----------------------+-----------------+-----------------+---------\n');
for ii = 1:5
    fprintf('  %-21s | %+.9e | %+.9e | %.2e\n', ...
        ms_name{ii}, d_ba(ii), REG_DELTA_BA(ii), reg_rel(ii));
end
if any(reg_rel > REG_TOL_REL)
    error('wb_crb_headline_certify:regression', ...
        ['v2 REGRESSION FAILED. Section 6B has perturbed a Sections 1-6 ' ...
         'result, or the environment has changed. Max rel %.3e exceeds ' ...
         '%.1e. STOP; do NOT delete the v1 CSVs.'], ...
        max(reg_rel), REG_TOL_REL);
end
fprintf('\n  v2 REGRESSION PASSED. Sections 1-6 are bit-identical to v1\n');
fprintf('  (max rel %.3e). The v1 CSV triple may be retired.\n\n', ...
        max(reg_rel));

%% ========================================================================
%  SECTION 6B: PROJECTIONS ONTO THE DISCARDED DIRECTIONS
% =========================================================================
%
% Starter prompt Part 2b.3, narrowband and wideband halves. The d = 2
% two-path half remains in Part 2b, which needs a different configuration.
%
% For a scalar function with gradient g and J = V diag(s) V',
%
%     CRB(g) - CRB_tau(g) = sum_{s_i <= tau} (v_i' g)^2 / s_i  >= 0,
%
% so the optimism of a truncated pseudoinverse is EXACTLY the omitted
% terms. Here CRB_r = jac_r * [J^-1]_22, i.e. g_r = sqrt(jac_r) * e_2, and
% the projection onto singular direction i is sqrt(jac_r) * V(2,i).
%
% Two things are settled below.
%
%   (i) The identity itself, as a numerical gate: the omitted sum must
%       equal the directly measured CRB_full - CRB_pinv. REPORTED, not
%       halting, per the sprint convention.
%
%  (ii) The CANCELLATION ACCOUNTING. L-66 closes with "in ratios where
%       both numerator and denominator are truncated, the bias largely
%       cancels," and Section 7 of the T-12c closure entry says "in every
%       ratio the bias largely cancels." Total_dB is exactly such a ratio,
%       and both its FIMs discard 2 of 4. This section measures how much
%       actually cancels. If the surviving fraction is near unity, that
%       clause is refuted and the headline figures are safe because the
%       bias is small in ABSOLUTE terms, not because it cancels.
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 6B: DISCARDED-DIRECTION PROJECTIONS (Part 2b.3)\n');
fprintf('=============================================================\n\n');

g_r    = sqrt(jac_r) * [0; 1; 0; 0];
CRB_a2 = [CRB_nb_a; CRB_wb_a];
CRB_b2 = [CRB_nb_b; CRB_wb_b];
fim_nm = {'J_nb', 'J_wb'};

omit_sum   = zeros(2, 1);
omit_meas  = zeros(2, 1);
omit_rel   = zeros(2, 1);
proj_rows  = cell(0, 7);

for jj = 1:2
    s     = sv_store{jj}(:,1);
    Vh    = V_store{jj};
    act   = act_store{jj};
    disc  = find(~act);

    fprintf('  --- %s : %d discarded of %d at tol %.0e ---\n\n', ...
            fim_nm{jj}, numel(disc), numel(s), TOL_PIPELINE);
    fprintf('  idx | dominant | s_i          | v_i'' g_r      | (v_i'' g_r)^2/s_i | share\n');
    fprintf('  ----+----------+--------------+---------------+------------------+-------\n');

    terms = zeros(numel(disc), 1);
    projs = zeros(numel(disc), 1);
    for tt = 1:numel(disc)
        ii       = disc(tt);
        projs(tt) = Vh(:,ii).' * g_r;
        terms(tt) = projs(tt)^2 / s(ii);
    end
    omit_sum(jj) = sum(terms);

    for tt = 1:numel(disc)
        ii = disc(tt);
        [~, dom] = max(abs(Vh(:,ii)).^2);
        fprintf('   %2d | %-8s | %12.6e | %+13.6e |     %12.6e | %5.2f%%\n', ...
            ii, par_lab{dom}, s(ii), projs(tt), terms(tt), ...
            100*terms(tt)/omit_sum(jj));
        proj_rows(end+1, :) = {fim_nm{jj}, ii, par_lab{dom}, s(ii), ...
                               projs(tt), terms(tt), ...
                               terms(tt)/omit_sum(jj)};    %#ok<AGROW>
    end

    omit_meas(jj) = CRB_b2(jj) - CRB_a2(jj);
    omit_rel(jj)  = abs(omit_sum(jj) - omit_meas(jj)) / abs(omit_meas(jj));

    fprintf('\n  omitted sum                = %.9e\n', omit_sum(jj));
    fprintf('  measured CRB_full - CRB_pinv = %.9e\n', omit_meas(jj));
    fprintf('  relative agreement           = %.3e  (tol %.0e)\n', ...
            omit_rel(jj), GATE_6B_REL);
    if jj == 1
        fprintf('  Claude-side reference        = %.6e\n\n', REF6B_OMIT_NB);
    else
        fprintf('  Claude-side reference        = %.6e\n\n', REF6B_OMIT_WB);
    end
end

gate_6b_pass = all(omit_rel < GATE_6B_REL);
if gate_6b_pass
    fprintf('  GATE 6B PASSED. The truncation optimism is exactly the\n');
    fprintf('  omitted terms, on both FIMs, to %.2e relative.\n\n', ...
            max(omit_rel));
else
    fprintf('  ***** GATE 6B REPORTED FAILURE (not halting) *****\n');
    fprintf('  Max relative disagreement %.3e. Inspect before using any\n', ...
            max(omit_rel));
    fprintf('  Section 6B number in Paper C text.\n\n');
end

% ---- Cancellation accounting -------------------------------------------
relbias_nb = CRB_nb_b / CRB_nb_a - 1;
relbias_wb = CRB_wb_b / CRB_wb_a - 1;
bias_ratio = relbias_nb / relbias_wb;
surv_frac  = d_T_ba / d_nb_ba;
canc_frac  = 1 - surv_frac;

fprintf('  CANCELLATION ACCOUNTING FOR Total_dB\n\n');
fprintf('  numerator (NB) relative bias   = %.9e  (%+.6e dB)\n', ...
        relbias_nb, d_nb_ba);
fprintf('  denominator (WB) relative bias = %.9e  (%+.6e dB)\n', ...
        relbias_wb, d_wb_ba);
fprintf('  ratio NB/WB                    = %.4f   (Claude-side ref %.2f)\n', ...
        bias_ratio, REF6B_BIAS_RATIO);
fprintf('  surviving fraction in Total_dB = %.6f\n', surv_frac);
fprintf('  cancelled fraction             = %.6f\n\n', canc_frac);

if canc_frac < 0.10
    fprintf('  VERDICT on L-66''s closing clause and on Section 7 of the\n');
    fprintf('  T-12c closure entry: REFUTED. Only %.2f%% of the numerator\n', ...
            100*canc_frac);
    fprintf('  bias cancels. The headline figures are unaffected because\n');
    fprintf('  the bias is small in ABSOLUTE terms (%.2e dB), not because\n', ...
            abs(d_nb_ba));
    fprintf('  it cancels in the ratio. Both texts need amendment.\n\n');
else
    fprintf('  VERDICT: %.2f%% of the numerator bias cancels, so L-66''s\n', ...
            100*canc_frac);
    fprintf('  closing clause stands as written.\n\n');
end

%% ========================================================================
%  SECTION 7: CSV EXPORT
% =========================================================================

ts = datestr(now, 'yyyymmdd_HHMMSS');

% Reference constants converted to the display units of the row, so that
% every numeric column in a given row carries the unit named in the
% 'unit' column. gate0R_rel_error is scale-invariant and unaffected.
rep_ref_disp = [REF_SQRT_NB_M*1e3; REF_SQRT_WB_M*1e6; ...
                REF_TOTAL_DB; REF_DD_DB; REF_GD_DB];

fn_cert = sprintf('wb_crb_headline_certify_%s.csv', ts);
T_cert = table(ms_name(:), ms_unit(:), ms_val, pipe_val, full_val, ...
    [sqrt(CRB_nb_c)*1e3; sqrt(CRB_wb_c)*1e6; Total_c; DD_c; GD_c], ...
    d_ba, d_ca, rep_ref_disp, rep_rel, ...
    'VariableNames', {'quantity', 'unit', 'committed_manuscript', ...
    'recomputed_pinv1e6', 'recomputed_fullinv', 'recomputed_pinv1e12', ...
    'delta_fullinv_minus_pipeline_dB', 'delta_pinv1e12_minus_pipeline_dB', ...
    'reference_full_precision', 'gate0R_rel_error'});
writetable(T_cert, fn_cert);

fn_rank = sprintf('wb_crb_headline_certify_rank_%s.csv', ts);
T_rank = table({'J_nb'; 'J_wb'}, [1; K_s_loc], ...
    n_ret(:,1), n_dis(:,1), n_ret(:,2), n_dis(:,2), ...
    cond_fl, cond_rs(:,1), cond_rs(:,2), [rcond_nb; rcond_wb], ...
    'VariableNames', {'FIM', 'K_s', ...
    'n_retained_tol1em6', 'n_discarded_tol1em6', ...
    'n_retained_tol1em12', 'n_discarded_tol1em12', ...
    'cond_FULL_matrix', 'cond_RETAINED_subspace_tol1em6', ...
    'cond_RETAINED_subspace_tol1em12', 'rcond_matlab'});
writetable(T_rank, fn_rank);

fn_sv = sprintf('wb_crb_headline_certify_sv_%s.csv', ts);
sv_nb = sv_store{1};  sv_wb = sv_store{2};
Vc_nb = Vc_store{1};  Vc_wb = Vc_store{2};
n_all = size(sv_nb, 1);
T_sv = table( ...
    [repmat({'J_nb'}, n_all, 1); repmat({'J_wb'}, n_all, 1)], ...
    [(1:n_all).'; (1:n_all).'], ...
    [sv_nb(:,1); sv_wb(:,1)], [sv_nb(:,2); sv_wb(:,2)], ...
    [Vc_nb(1,:).'; Vc_wb(1,:).'], [Vc_nb(2,:).'; Vc_wb(2,:).'], ...
    [Vc_nb(3,:).'; Vc_wb(3,:).'], [Vc_nb(4,:).'; Vc_wb(4,:).'], ...
    'VariableNames', {'FIM', 'idx', 's_i', 's_i_over_s_max', ...
    'V2_omega', 'V2_kappa', 'V2_p', 'V2_N0'});
writetable(T_sv, fn_sv);

fn_proj = sprintf('wb_crb_headline_certify_proj_%s.csv', ts);
T_proj = table( ...
    proj_rows(:,1), cell2mat(proj_rows(:,2)), proj_rows(:,3), ...
    cell2mat(proj_rows(:,4)), cell2mat(proj_rows(:,5)), ...
    cell2mat(proj_rows(:,6)), cell2mat(proj_rows(:,7)), ...
    'VariableNames', {'FIM', 'idx_discarded', 'dominant_parameter', ...
    's_i', 'proj_vi_gr', 'omitted_term_m2', 'share_of_omitted_sum'});
writetable(T_proj, fn_proj);

fn_canc = sprintf('wb_crb_headline_certify_cancel_%s.csv', ts);
T_canc = table( ...
    {'J_nb'; 'J_wb'}, omit_sum, omit_meas, omit_rel, ...
    [relbias_nb; relbias_wb], [d_nb_ba; d_wb_ba], ...
    [bias_ratio; NaN], [surv_frac; NaN], [canc_frac; NaN], ...
    'VariableNames', {'FIM', 'omitted_sum_m2', 'measured_CRB_diff_m2', ...
    'identity_rel_error', 'relative_bias', 'bias_dB', ...
    'bias_ratio_NB_over_WB', 'surviving_fraction_in_Total_dB', ...
    'cancelled_fraction_in_Total_dB'});
writetable(T_canc, fn_canc);

fprintf('  Exported: %s\n', fn_cert);
fprintf('  Exported: %s\n', fn_rank);
fprintf('  Exported: %s\n', fn_sv);
fprintf('  Exported: %s\n', fn_proj);
fprintf('  Exported: %s\n\n', fn_canc);

%% ========================================================================
%  SECTION 8: VERDICT
% =========================================================================

fprintf('=============================================================\n');
fprintf('  VERDICT\n');
fprintf('=============================================================\n\n');
fprintf('  GATE 0R (pipeline reproduces committed values) : PASSED\n');
fprintf('  6A REGRESSION (Sections 1-6 identical to v1)   : PASSED\n');
if gate_6b_pass
    fprintf('  GATE 6B (truncation optimism = omitted terms)  : PASSED\n');
else
    fprintf('  GATE 6B (truncation optimism = omitted terms)  : ***** REPORTED FAILURE *****\n');
end
if gate_0_pass
    fprintf('  GATE 0  (all five deltas below %.1e dB)        : PASSED\n\n', ...
            GATE_0_DB);
    fprintf('  The five GLOBECOM headline figures are CERTIFIED under full\n');
    fprintf('  inverses. Max deviation %.3e dB, %.0fx under the gate.\n', ...
            max_d, GATE_0_DB / max(max_d, eps));
    fprintf('  The 1e-6 pseudoinverse truncation does not move any\n');
    fprintf('  published digit.\n\n');
    fprintf('  SCOPE FENCE (D9). This certifies NUMBERS ONLY. The\n');
    fprintf('  cond(J_WB) symbol error in the camera-ready two-path\n');
    fprintf('  sentence stands, is uncorrectable, and is booked for the\n');
    fprintf('  Paper C fix under Addendum A.8.3. A PASS here is not a\n');
    fprintf('  clean bill of health on the manuscript text.\n\n');
    fprintf('  PROCEED to T-12d Part 2.\n');
else
    fprintf('  GATE 0  (all five deltas below %.1e dB)        : ***** FAILED *****\n\n', ...
            GATE_0_DB);
    fprintf('  ***** STOP. DO NOT PROCEED TO PARTS 2 OR 3. *****\n\n');
    fprintf('  Max deviation %.6e dB exceeds the %.1e dB gate. This is a\n', ...
            max_d, GATE_0_DB);
    fprintf('  PUBLISHED-NUMBER issue, not a housekeeping one. Report the\n');
    fprintf('  full table above to the author immediately and await a\n');
    fprintf('  decision before any further work.\n');
    error('wb_crb_headline_certify:gate0', ...
        ['GATE 0 FAILED. Max delta %.6e dB exceeds %.1e dB. Halting per ' ...
         'design point D5.'], max_d, GATE_0_DB);
end
fprintf('\n=============================================================\n');
fprintf('  T-12d PART 1 COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function s = loc_yn(tf)
% LOC_YN  Compact pass/fail label for the prediction-scoring block.
    if tf
        s = 'CONFIRMED';
    else
        s = '***** REFUTED *****';
    end
end

function J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_COMPUTE_FIM_SINGLE  Copied verbatim from
% wb_crb_anchor_rank_diag.m (itself verbatim from
% wb_crb_repeated_centre_sweep.m). Unchanged.

    L_loc = length(omega);
    N_RF_loc = size(W, 2);
    n_params = 3*L_loc + 1;

    WtW = W' * W;
    Ry = N0 * WtW;
    d_all = zeros(N_RF_loc, L_loc);
    a_all = zeros(length(m_bar), L_loc);

    for ell = 1:L_loc
        a_nf = exp(1j*alpha_k*omega(ell)*m_bar ...
                 - 1j*alpha_k*kappa(ell)*m_bar.^2);
        a_all(:, ell) = a_nf;
        d_all(:, ell) = W' * a_nf;
        Ry = Ry + p(ell) * (d_all(:,ell) * d_all(:,ell)');
    end

    Ry_inv = inv(Ry); %#ok<MINV>

    dR = cell(n_params, 1);
    for ell = 1:L_loc
        da_domega = 1j * alpha_k * (m_bar .* a_all(:, ell));
        dot_d_omega = W' * da_domega;
        dR{ell} = p(ell) * (dot_d_omega * d_all(:,ell)' ...
                           + d_all(:,ell) * dot_d_omega');
        da_dkappa = -1j * alpha_k * (m_bar.^2 .* a_all(:, ell));
        dot_d_kappa = W' * da_dkappa;
        dR{L_loc + ell} = p(ell) * (dot_d_kappa * d_all(:,ell)' ...
                                   + d_all(:,ell) * dot_d_kappa');
        dR{2*L_loc + ell} = d_all(:,ell) * d_all(:,ell)';
    end
    dR{n_params} = WtW;

    J = zeros(n_params);
    for ii = 1:n_params
        Ry_inv_dRi = Ry_inv * dR{ii};
        for jj = ii:n_params
            val = N_snap * real(trace(Ry_inv_dRi * Ry_inv * dR{jj}));
            J(ii, jj) = val;
            J(jj, ii) = val;
        end
    end
end

function [J_inv, cond_J, n_singular] = loc_pinv_svd_diag(J)
% LOC_PINV_SVD_DIAG  Copied verbatim from wb_crb_anchor_rank_diag.m
% (itself verbatim from wb_crb_repeated_centre_sweep.m). Unchanged.
% Relative tolerance 1e-6. NOTE (L-67): n_singular here is the RETAINED
% count, and cond_J is over ALL singular values. The sibling helper
% loc_pinv_svd in wb_crb_compressed.m / wb_crb_globecom2026.m returns the
% DISCARDED count and a retained-subspace cond. The inversion arithmetic
% of the two is identical; only the diagnostics differ.

    [U, S, V] = svd(J);
    s = diag(S);
    tol = 1e-6 * max(s);
    n_singular = sum(s > tol);
    s_inv = zeros(size(s));
    s_inv(s > tol) = 1 ./ s(s > tol);
    J_inv = V * diag(s_inv) * U';
    if min(s) > 0
        cond_J = max(s) / min(s);
    else
        cond_J = Inf;
    end
end

function [J_inv, cond_J, n_singular] = loc_pinv_svd_tol(J, rel_tol)
% LOC_PINV_SVD_TOL  Copied verbatim from wb_crb_anchor_rank_diag.m.
% Generalisation of loc_pinv_svd_diag to an arbitrary relative tolerance.
% Used ONLY for the 1e-12 branch; the pipeline branch calls the verbatim
% function above.

    [U, S, V] = svd(J);
    s = diag(S);
    tol = rel_tol * max(s);
    n_singular = sum(s > tol);
    s_inv = zeros(size(s));
    s_inv(s > tol) = 1 ./ s(s > tol);
    J_inv = V * diag(s_inv) * U';
    if min(s) > 0
        cond_J = max(s) / min(s);
    else
        cond_J = Inf;
    end
end
