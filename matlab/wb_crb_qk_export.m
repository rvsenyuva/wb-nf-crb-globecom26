% =========================================================================
% wb_crb_qk_export.m
% =========================================================================
% GLOBECOM 2026 / Paper C revision sprint, follow-up to T-12c P-RUN (A).
%
% PURPOSE (two independent checks in one run)
%
% CHECK 1 -- DIRECT NARROWBAND ANCHOR (folded in from the P-RUN (A)
% analysis). P-RUN (A)'s Gate 2 residual was EXACTLY constant across all
% six K_s (1.52585139e-04 dB, agreeing to 13 significant figures). A
% constant dB residual is a constant ratio, and since the entire
% K_s-dependence of Delta_PC lives in CRB_rep, the offset must sit in the
% K_s-independent narrowband anchor. That anchor is not computed directly
% anywhere: T-12b and T-12c both BACK-DERIVE it from the committed T-11
% CSV via CRB_r_NB = (sqrtCRBr_m)^2 * 10^(Total_dB/10). This section
% computes it DIRECTLY, from a single-subcarrier alpha_k = 1 FIM, and
% compares.
%
%   Prediction: sqrt(CRB_r_NB) direct = 11.9483176 mm, against the
%   back-derived 11.9481076 mm -- a 0.21 micrometre difference, i.e. the
%   measured offset 10*log10(CRB_NB_direct/CRB_NB_backderived) should
%   equal +1.525851e-04 dB, reproducing P-RUN (A)'s constant residual.
%
%   If it does: the closed form is exact and the T-11 anchor carries a
%   0.0035 percent definitional inconsistency (numerically irrelevant,
%   but it should be recorded rather than left unexplained).
%   If instead the direct value reproduces 11.9481076 mm exactly: the
%   offset lives in CRB_rep and the derivation has a small structural
%   gap that must be found before the closed form is promoted.
%
% CHECK 2 -- q-MISMATCH CORRECTION AND THE INVARIANCE OF D.
% P-RUN (A)'s Section 5 diagnostic showed q_c = 21.362 against
% mean(q_k) = 18.368 over the K_s = 512 grid. The repeated-centre
% reference is therefore NOT a neutral flat baseline: it is evaluated at
% an above-average point of the combiner's q_k distribution. Because the
% Slepian-Bangs information weight
%
%     w(rho) = rho^2 / (1 + rho)
%
% crosses from w ~ q (high SNR) to w ~ q^2 (low SNR), the dB penalty for
% that mis-normalisation roughly DOUBLES as per-subcarrier SNR falls.
% This predicts that the observed SNR-dependence of Delta_GD_isolated is
% a reference artifact rather than a change in geometric diversity.
%
% Define, with t = p / (K_s * N0) the per-tone power-to-noise scale,
%
%     contribution(K_s) = 10*log10( E_k[ w(t * q_k) ] / w(t * q_c) ),
%     D(K_s)            = Delta_GD_isolated(K_s) - contribution(K_s).
%
% If D is invariant, geometric diversity is convention-independent after
% all, and the apparent collapse of Delta_GD under fixed total energy is
% fully explained.
%
%   Pre-registered prediction (P-CALC, second-order Taylor on the
%   K_s = 512 summary statistics only): D ~ 1.353 dB, invariant across
%   BOTH conventions and all six K_s. Raw Delta_GD_isolated varies by
%   0.526 dB over the same range.
%
% This script replaces the Taylor approximation with the exact sample
% mean over the FULL q_k vector, computed on each K_s grid separately
% (the previous P-CALC used the K_s = 512 grid's statistics for every
% row, whose sampling spread at K_s = 64 is about +/- 0.09 dB -- eight
% times the leftover drift, hence not yet a settled result).
%
% NO NEW FIM WORK IS REQUIRED FOR CHECK 2: q_k = b_k^H Q^{-1} b_k is one
% matrix-vector product and one backslash per subcarrier. 5317 evaluations
% total across the six grids.
%
% DESIGN POINTS (author-confirmed 2026-08-19, before this script was
% written)
%
%   1. Standalone new file in matlab/, run from matlab/. Does NOT modify
%      or call wb_crb_qc_check.m, wb_crb_repeated_centre_sweep.m,
%      wb_crb_fixed_energy_sweep.m, wb_crb_ks_sweep.m, or
%      wb_crb_globecom2026.m.
%
%   2. Parameter block copied verbatim from wb_crb_repeated_centre_sweep.m
%      Section 1, with rng(42,'twister') immediately before the W draw and
%      W as the FIRST consumer of the random stream, so W is bit-identical
%      to every other script in this repository.
%
%   3. Subcarrier grids: idx_s = round(linspace(1, K, K_s)) for
%      K_s < K, and idx_s = (1:K) at K_s = K, copied verbatim from
%      wb_crb_fixed_energy_sweep.m. Each K_s therefore decimates the SAME
%      full 400 MHz span, and each grid gets its OWN q_k statistics.
%
%   4. Both conventions evaluated on every grid:
%        fixed-energy      t = p / (K_s * N0)   [Delta_GD from T-12c CSV]
%        standard          t = p / N0           [Delta_GD from T-11 CSV]
%      giving twelve independent tests of a single D.
%
%   5. loc_compute_fim_single / loc_pinv_svd_diag copied verbatim from
%      wb_crb_repeated_centre_sweep.m (needed only by Check 1).
%
%   6. Gates: Gate 0 (hygiene) HARD ERROR. Gate NB and Gate D REPORTED,
%      NOT HALTING -- a failure of either is itself the informative
%      result, and halting would suppress the diagnostic output needed to
%      interpret it. Same rationale as P-RUN (A).
%
%   7. Outputs: three CSVs written to the current directory (matlab/),
%      per this repository's run-from-matlab-then-move convention.
%
% PROVENANCE
%
% D ~ 1.353 dB and the 11.9483176 mm anchor prediction are P-CALC
% (Claude-side, from the P-RUN (A) console and CSV). This script converts
% both to P-RUN or refutes them. Nothing here is manuscript-eligible until
% it has run.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     T-12c P-RUN (B-pre), follow-up to T-12c P-RUN (A)
%          (wb_crb_qc_check.m) and T-12c (repeated-centre decomposition).
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

% -------------------------------------------------------------------------
% Input CSV paths.
%   T-11  : committed, standard-convention K_s sweep.
%   T-12c : held locally in matlab/, NOT committed pending adjudication.
%           If it is later committed under csv/repeated_centre/, change
%           the one line below.
% -------------------------------------------------------------------------
CSV_T11  = '../csv/ks_sweep/wb_crb_ks_sweep_20260812_203138.csv';
CSV_T12C = 'wb_crb_repeated_centre_sweep_20260819_202648.csv';

% Pre-registered predictions and tolerances.
SQRT_CRB_NB_PRED_MM = 11.9483176;    % P-CALC, direct NB anchor
OFFSET_PRED_DB      = 1.525851e-04;  % P-RUN (A) constant Gate 2 residual
D_PRED_DB           = 1.353;         % P-CALC, Taylor on K_s=512 stats
GATE_NB_TOL_DB      = 1e-6;          % offset agreement tolerance
GATE_D_TOL_DB       = 0.05;          % max spread of D across all rows
GATE0_IMAG_TOL      = 1e-10;
NB_XCHECK_TOL       = 1e-9;          % T-11 two-row back-derivation

fprintf('=============================================================\n');
fprintf('  T-12c P-RUN (B-pre) -- q_k EXPORT AND ANCHOR CHECK\n');
fprintf('=============================================================\n\n');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (verbatim, so that W is bit-identical)
% =========================================================================

fc      = 28e9;                          % carrier frequency [Hz]
c0      = 3e8;                           % speed of light [m/s]
lam_c   = c0 / fc;                       % carrier wavelength [m]
d_ant   = lam_c / 2;                     % element spacing [m]
M       = 256;                           % number of antennas
N_RF    = 16;                            % number of RF chains
Delta_f = 120e3;                         % subcarrier spacing [Hz]
B_val   = 400e6;                         % operating bandwidth, FIXED [Hz]

L       = 1;                             % single path
theta_true_deg = 40;                     % operating-point angle [deg]
theta_true = theta_true_deg * pi / 180;
r_true     = 5;                          % operating-point range [m]
omega_true = (2*pi*d_ant / lam_c) * cos(theta_true);
c_chirp    = (pi * d_ant^2 / lam_c) * sin(theta_true)^2;
kappa_true = c_chirp / r_true;
p_true     = 1;                          % path power, DEFAULT (unscaled)
SNR_dB     = 10;                         % operating-point SNR [dB], DEFAULT
N0_true    = sum(p_true) / (10^(SNR_dB/10));   % HELD FIXED throughout
N_snap     = 64;

m_bar = ((0:M-1) - (M-1)/2).';          % centred element indices
W     = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));  % seed-42 combiner

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m\n', theta_true_deg, r_true);
fprintf('  p=%.4f, N0=%.4f (SNR=%d dB), N=%d snapshots\n', ...
        p_true, N0_true, SNR_dB, N_snap);
fprintf('  B (fixed) = %.0f MHz, Delta_f = %.0f kHz\n', ...
        B_val/1e6, Delta_f/1e3);

K_val_full = round(B_val / Delta_f);
fprintf('  K = round(B/Delta_f) = %d  (expected 3333)\n', K_val_full);
if K_val_full ~= 3333
    error('wb_crb_qk_export:K_mismatch', ...
        'K_val_full = %d, expected 3333. STOP and flag before proceeding.', ...
        K_val_full);
end

K_s_sweep = [64, 128, 256, 512, 1024, K_val_full];
n_Ks      = length(K_s_sweep);

k_v_full  = (0:K_val_full-1).';
f_v_full  = fc + (k_v_full - (K_val_full-1)/2) * Delta_f;
al_v_full = f_v_full / fc;

% Slepian-Bangs information weight (derived, see header).
w_fun = @(rho) rho.^2 ./ (1 + rho);

fprintf('-------------------------------------------------------------\n\n');

%% ========================================================================
%  SECTION 2: CENTRE-FREQUENCY q_c, WITH GATE 0
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 2: CENTRE-FREQUENCY q_c (alpha_k = 1)\n');
fprintf('=============================================================\n\n');

a_c = exp(1j*omega_true*m_bar - 1j*kappa_true*m_bar.^2);
Q   = W' * W;
b_c = W' * a_c;

qc_complex = b_c' * (Q \ b_c);
q_c        = real(qc_complex);
imag_rel   = abs(imag(qc_complex)) / abs(q_c);
minEigQ    = min(real(eig((Q + Q')/2)));

if ~((imag_rel < GATE0_IMAG_TOL) && (minEigQ > 0))
    error('wb_crb_qk_export:gate0', ...
        ['GATE 0 FAILED. imag_rel = %.3e (tol %.1e), min eig(Q) = %.6e ' ...
         '(must be > 0). STOP and diagnose.'], ...
        imag_rel, GATE0_IMAG_TOL, minEigQ);
end

rho_0 = p_true * q_c / N0_true;

fprintf('  q_c   = %.9f    (imag_rel = %.3e, min eig(Q) = %.4e)\n', ...
        q_c, imag_rel, minEigQ);
fprintf('  rho_0 = %.9f    (%.4f dB)\n', rho_0, 10*log10(rho_0));
fprintf('  GATE 0 PASSED.\n\n');

%% ========================================================================
%  SECTION 3: CHECK 1 -- DIRECT NARROWBAND ANCHOR vs. BACK-DERIVED
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 3: CHECK 1 -- DIRECT NB ANCHOR (GATE NB)\n');
fprintf('=============================================================\n\n');

% ---- 3a. Direct single-subcarrier evaluation at alpha_k = 1 -------------
J_nb = loc_compute_fim_single(omega_true, kappa_true, p_true, N0_true, ...
                              1, m_bar, W, N_snap);
[J_nb_inv, cond_J_nb, n_sing_nb] = loc_pinv_svd_diag(J_nb);
CRB_r_NB_direct   = J_nb_inv(2,2) * (r_true^2 / c_chirp)^2;
sqrtCRB_NB_direct = sqrt(CRB_r_NB_direct);

% ---- 3b. Back-derivation from the committed T-11 CSV (verbatim method) --
if exist(CSV_T11, 'file') ~= 2
    error('wb_crb_qk_export:t11_missing', ...
        'T-11 CSV not found: %s\nRun this script from matlab/.', CSV_T11);
end
T11  = readtable(CSV_T11);
v11  = T11.Properties.VariableNames;
req11 = {'K_s', 'sqrtCRBr_m', 'Total_dB', 'Delta_GD_dB'};
for ii = 1:numel(req11)
    if ~ismember(req11{ii}, v11)
        error('wb_crb_qk_export:t11_column', ...
            'Required column ''%s'' not in %s.\nAvailable: %s', ...
            req11{ii}, CSV_T11, strjoin(v11, ', '));
    end
end

row_512 = T11(T11.K_s == 512, :);
row_64  = T11(T11.K_s ==  64, :);
if height(row_512) ~= 1 || height(row_64) ~= 1
    error('wb_crb_qk_export:t11_rows', ...
        'Expected exactly one K_s=512 and one K_s=64 row in %s.', CSV_T11);
end
CRB_NB_from512 = (row_512.sqrtCRBr_m)^2 * 10^(row_512.Total_dB/10);
CRB_NB_from64  = (row_64.sqrtCRBr_m)^2  * 10^(row_64.Total_dB/10);
nb_xcheck_rel  = abs(CRB_NB_from512 - CRB_NB_from64) / CRB_NB_from512;
if nb_xcheck_rel > NB_XCHECK_TOL
    error('wb_crb_qk_export:t11_xcheck', ...
        ['T-11 two-row NB back-derivation disagrees: rel = %.6e ' ...
         '(tol %.1e). STOP.'], nb_xcheck_rel, NB_XCHECK_TOL);
end
CRB_r_NB_backderived   = CRB_NB_from512;
sqrtCRB_NB_backderived = sqrt(CRB_r_NB_backderived);

% ---- 3c. Comparison ----------------------------------------------------
offset_dB_meas = 10*log10(CRB_r_NB_direct / CRB_r_NB_backderived);
rel_sqrt_diff  = (sqrtCRB_NB_direct - sqrtCRB_NB_backderived) ...
                 / sqrtCRB_NB_backderived;
gate_nb_pass   = (abs(offset_dB_meas - OFFSET_PRED_DB) < GATE_NB_TOL_DB);

fprintf('  Direct  (this script, K_s=1, alpha=1): sqrt(CRB_r_NB) = %.9f mm\n', ...
        sqrtCRB_NB_direct*1e3);
fprintf('  Back-derived (T-11 CSV, verbatim)    : sqrt(CRB_r_NB) = %.9f mm\n', ...
        sqrtCRB_NB_backderived*1e3);
fprintf('  Predicted direct value (P-CALC)      :                  %.7f mm\n', ...
        SQRT_CRB_NB_PRED_MM);
fprintf('  T-11 two-row cross-check rel. error  : %.6e\n', nb_xcheck_rel);
fprintf('  cond(J_nb) = %.4e, n_singular = %d\n\n', cond_J_nb, n_sing_nb);
fprintf('  Relative difference in sqrt(CRB)     : %.6e\n', rel_sqrt_diff);
fprintf('  Measured offset  10*log10(direct/backderived) = %.6e dB\n', ...
        offset_dB_meas);
fprintf('  P-RUN (A) constant Gate 2 residual            = %.6e dB\n', ...
        OFFSET_PRED_DB);
fprintf('  Difference                                    = %.6e dB  (tol %.1e)\n', ...
        offset_dB_meas - OFFSET_PRED_DB, GATE_NB_TOL_DB);
if gate_nb_pass
    fprintf('\n  GATE NB PASSED. The constant Gate 2 residual is fully\n');
    fprintf('  explained by the T-11 narrowband anchor. The closed form is\n');
    fprintf('  exact; the anchor carries a %.4f percent inconsistency.\n\n', ...
            100*abs(rel_sqrt_diff)*2);
else
    fprintf('\n  ***** GATE NB FAILED *****\n');
    fprintf('  The constant Gate 2 residual is NOT explained by the anchor.\n');
    fprintf('  It therefore lives in CRB_rep, and the derivation has a\n');
    fprintf('  structural gap. Do NOT promote the closed form until this is\n');
    fprintf('  resolved. Continuing so Section 4 output is available.\n\n');
end

%% ========================================================================
%  SECTION 4: CHECK 2 -- FULL q_k EXPORT AND THE q-MISMATCH CORRECTION
% =========================================================================

fprintf('=============================================================\n');
fprintf('  SECTION 4: CHECK 2 -- q_k EXPORT AND D-INVARIANCE (GATE D)\n');
fprintf('=============================================================\n\n');

% ---- 4a. Delta_GD_isolated from the T-12c CSV (fixed-energy convention) -
if exist(CSV_T12C, 'file') ~= 2
    error('wb_crb_qk_export:t12c_missing', ...
        ['T-12c CSV not found: %s\nExpected in the current directory ' ...
         '(run from matlab/). Update CSV_T12C at the top if moved.'], ...
        CSV_T12C);
end
T12c = readtable(CSV_T12C);
v12c = T12c.Properties.VariableNames;
if ~ismember('Delta_GD_isolated_dB', v12c) || ~ismember('K_s', v12c)
    error('wb_crb_qk_export:t12c_column', ...
        'Required columns not in %s.\nAvailable: %s', ...
        CSV_T12C, strjoin(v12c, ', '));
end
if height(T12c) ~= n_Ks || ~isequal(sort(T12c.K_s(:)), sort(K_s_sweep(:)))
    error('wb_crb_qk_export:t12c_grid', ...
        'T-12c CSV K_s grid does not match K_s_sweep. STOP.');
end
if height(T11) ~= n_Ks || ~isequal(sort(T11.K_s(:)), sort(K_s_sweep(:)))
    error('wb_crb_qk_export:t11_grid', ...
        'T-11 CSV K_s grid does not match K_s_sweep. STOP.');
end

% ---- 4b. Per-grid q_k, exact E[w], and D under both conventions --------
qk_long_Ks    = [];
qk_long_kidx  = [];
qk_long_alpha = [];
qk_long_q     = [];

sum_Ks    = [];   sum_conv  = {};   sum_t     = [];
sum_qbar  = [];   sum_qstd  = [];   sum_qcv   = [];
sum_qmin  = [];   sum_qmed  = [];   sum_qmax  = [];
sum_Neff1 = [];   sum_Neff2 = [];
sum_Ew    = [];   sum_wc    = [];   sum_contr = [];
sum_dGD   = [];   sum_D     = [];

for ik = 1:n_Ks
    K_s_here = K_s_sweep(ik);

    if K_s_here == K_val_full
        idx_s = (1:K_val_full).';
    else
        idx_s = round(linspace(1, K_val_full, K_s_here)).';
    end
    al_sub = al_v_full(idx_s);

    q_k = zeros(K_s_here, 1);
    for ks = 1:K_s_here
        a_k     = exp(1j*al_sub(ks)*omega_true*m_bar ...
                    - 1j*al_sub(ks)*kappa_true*m_bar.^2);
        b_k     = W' * a_k;
        q_k(ks) = real(b_k' * (Q \ b_k));
    end

    qk_long_Ks    = [qk_long_Ks;    repmat(K_s_here, K_s_here, 1)];   %#ok<AGROW>
    qk_long_kidx  = [qk_long_kidx;  idx_s];                            %#ok<AGROW>
    qk_long_alpha = [qk_long_alpha; al_sub];                           %#ok<AGROW>
    qk_long_q     = [qk_long_q;     q_k];                              %#ok<AGROW>

    Neff1 = (sum(q_k)   )^2 / sum(q_k.^2);
    Neff2 = (sum(q_k.^2))^2 / sum(q_k.^4);

    % Two conventions on this same grid.
    t_fe  = p_true / (K_s_here * N0_true);   % fixed total energy
    t_std = p_true / N0_true;                % fixed per-subcarrier power

    row_12c = T12c(T12c.K_s == K_s_here, :);
    row_11  = T11 (T11.K_s  == K_s_here, :);
    dGD_fe  = row_12c.Delta_GD_isolated_dB;
    dGD_std = row_11.Delta_GD_dB;

    for cc = 1:2
        if cc == 1
            t_here = t_fe;  conv_here = 'fixed_energy';  dGD_here = dGD_fe;
        else
            t_here = t_std; conv_here = 'standard';      dGD_here = dGD_std;
        end
        Ew_here    = mean(w_fun(t_here * q_k));
        wc_here    = w_fun(t_here * q_c);
        contr_here = 10*log10(Ew_here / wc_here);

        sum_Ks(end+1,1)    = K_s_here;      %#ok<AGROW>
        sum_conv{end+1,1}  = conv_here;     %#ok<AGROW>
        sum_t(end+1,1)     = t_here;        %#ok<AGROW>
        sum_qbar(end+1,1)  = mean(q_k);     %#ok<AGROW>
        sum_qstd(end+1,1)  = std(q_k);      %#ok<AGROW>
        sum_qcv(end+1,1)   = std(q_k)/mean(q_k); %#ok<AGROW>
        sum_qmin(end+1,1)  = min(q_k);      %#ok<AGROW>
        sum_qmed(end+1,1)  = median(q_k);   %#ok<AGROW>
        sum_qmax(end+1,1)  = max(q_k);      %#ok<AGROW>
        sum_Neff1(end+1,1) = Neff1;         %#ok<AGROW>
        sum_Neff2(end+1,1) = Neff2;         %#ok<AGROW>
        sum_Ew(end+1,1)    = Ew_here;       %#ok<AGROW>
        sum_wc(end+1,1)    = wc_here;       %#ok<AGROW>
        sum_contr(end+1,1) = contr_here;    %#ok<AGROW>
        sum_dGD(end+1,1)   = dGD_here;      %#ok<AGROW>
        sum_D(end+1,1)     = dGD_here - contr_here; %#ok<AGROW>
    end
end

% ---- 4c. Report --------------------------------------------------------
fprintf('  Per-grid q_k statistics (each K_s decimates the SAME 400 MHz\n');
fprintf('  span, so q_bar carries sampling spread ~ sigma_q/sqrt(K_s)):\n\n');
fprintf('  K_s   |   q_bar  | sigma_q |   CV   |  q_min  |  q_max  | Neff_lin | Neff_quad\n');
fprintf('  ------+----------+---------+--------+---------+---------+----------+----------\n');
for ii = 1:2:length(sum_Ks)
    fprintf('  %5d | %8.4f | %7.4f | %6.4f | %7.4f | %7.4f | %8.2f | %8.2f\n', ...
        sum_Ks(ii), sum_qbar(ii), sum_qstd(ii), sum_qcv(ii), ...
        sum_qmin(ii), sum_qmax(ii), sum_Neff1(ii), sum_Neff2(ii));
end
fprintf('\n  q_c (alpha = 1) = %.4f  -- compare against q_bar above.\n\n', q_c);

fprintf('  q-mismatch correction and D, both conventions:\n\n');
fprintf('  K_s   | convention   |  rho_c   | Delta_GD | contrib  |    D\n');
fprintf('  ------+--------------+----------+----------+----------+---------\n');
for ii = 1:length(sum_Ks)
    fprintf('  %5d | %-12s | %8.4f | %+8.4f | %+8.4f | %7.4f\n', ...
        sum_Ks(ii), sum_conv{ii}, sum_t(ii)*q_c, sum_dGD(ii), ...
        sum_contr(ii), sum_D(ii));
end

D_min    = min(sum_D);
D_max    = max(sum_D);
D_mean   = mean(sum_D);
D_spread = D_max - D_min;
dGD_spread = max(sum_dGD) - min(sum_dGD);
gate_D_pass = (D_spread < GATE_D_TOL_DB);

fprintf('\n  Raw Delta_GD spread across all %d rows : %.4f dB\n', ...
        length(sum_Ks), dGD_spread);
fprintf('  Corrected D: mean = %.4f dB, min = %.4f, max = %.4f\n', ...
        D_mean, D_min, D_max);
fprintf('  D spread                              : %.4f dB  (tol %.2f dB)\n', ...
        D_spread, GATE_D_TOL_DB);
fprintf('  Pre-registered prediction (P-CALC)    : D ~ %.3f dB\n', D_PRED_DB);
fprintf('  |D_mean - prediction|                 : %.4f dB\n', ...
        abs(D_mean - D_PRED_DB));
if gate_D_pass
    fprintf('\n  GATE D PASSED. Geometric diversity is convention-invariant.\n');
    fprintf('  The apparent SNR-dependence of Delta_GD under fixed total\n');
    fprintf('  energy is a reference artifact: the repeated-centre baseline\n');
    fprintf('  is evaluated at q_c, which is not representative of the\n');
    fprintf('  wideband q_k ensemble, and the dB cost of that mismatch grows\n');
    fprintf('  as w(rho) crosses from linear to quadratic.\n\n');
else
    fprintf('\n  ***** GATE D FAILED *****\n');
    fprintf('  The q-mismatch correction does not render D invariant.\n');
    fprintf('  Inspect the D column above: a residual trend in K_s at fixed\n');
    fprintf('  convention points to geometry spread in G_k; a step BETWEEN\n');
    fprintf('  the two conventions at equal K_s points to the joint\n');
    fprintf('  nuisance-decoupling term instead.\n\n');
end

%% ========================================================================
%  SECTION 5: CSV EXPORT
% =========================================================================

ts = datestr(now, 'yyyymmdd_HHMMSS');

fn_qk = sprintf('wb_crb_qk_export_qk_%s.csv', ts);
T_qk = table(qk_long_Ks, qk_long_kidx, qk_long_alpha, qk_long_q, ...
    'VariableNames', {'K_s', 'k_index', 'alpha_k', 'q_k'});
writetable(T_qk, fn_qk);

fn_sum = sprintf('wb_crb_qk_export_summary_%s.csv', ts);
sum_rho_c = sum_t * q_c;
T_sum = table(sum_Ks, sum_conv, sum_t, sum_rho_c, ...
    sum_qbar, sum_qstd, sum_qcv, sum_qmin, sum_qmed, sum_qmax, ...
    sum_Neff1, sum_Neff2, sum_Ew, sum_wc, sum_contr, sum_dGD, sum_D, ...
    'VariableNames', {'K_s', 'convention', 't', 'rho_c', ...
    'q_bar', 'q_std', 'q_cv', 'q_min', 'q_median', 'q_max', ...
    'N_eff_linear', 'N_eff_quadratic', 'E_w', 'w_qc', ...
    'contribution_dB', 'Delta_GD_meas_dB', 'D_dB'});
writetable(T_sum, fn_sum);

fn_nb = sprintf('wb_crb_qk_export_nbcheck_%s.csv', ts);
T_nb = table(sqrtCRB_NB_direct, sqrtCRB_NB_backderived, ...
    CRB_r_NB_direct, CRB_r_NB_backderived, rel_sqrt_diff, ...
    offset_dB_meas, OFFSET_PRED_DB, double(gate_nb_pass), ...
    cond_J_nb, n_sing_nb, nb_xcheck_rel, q_c, rho_0, ...
    'VariableNames', {'sqrtCRB_NB_direct_m', 'sqrtCRB_NB_backderived_m', ...
    'CRB_NB_direct', 'CRB_NB_backderived', 'rel_sqrt_diff', ...
    'offset_dB_measured', 'offset_dB_predicted', 'gate_NB_pass', ...
    'cond_J_nb', 'n_singular_nb', 't11_xcheck_rel', 'q_c', 'rho_0'});
writetable(T_nb, fn_nb);

fprintf('  Exported: %s  (%d rows)\n', fn_qk, height(T_qk));
fprintf('  Exported: %s\n', fn_sum);
fprintf('  Exported: %s\n\n', fn_nb);

%% ========================================================================
%  SECTION 6: VERDICT
% =========================================================================

fprintf('=============================================================\n');
fprintf('  VERDICT\n');
fprintf('=============================================================\n\n');
fprintf('  GATE 0  (hygiene)                    : PASSED\n');
if gate_nb_pass
    fprintf('  GATE NB (direct NB anchor)           : PASSED\n');
else
    fprintf('  GATE NB (direct NB anchor)           : ***** FAILED *****\n');
end
if gate_D_pass
    fprintf('  GATE D  (D invariance)               : PASSED  (spread %.4f dB)\n', ...
            D_spread);
else
    fprintf('  GATE D  (D invariance)               : ***** FAILED *****  (spread %.4f dB)\n', ...
            D_spread);
end
fprintf('\n=============================================================\n');
fprintf('  T-12c P-RUN (B-pre) COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS (copied verbatim from wb_crb_repeated_centre_sweep.m)
% =========================================================================

function J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_COMPUTE_FIM_SINGLE  Reused verbatim from wb_crb_globecom2026.m /
% wb_crb_ks_sweep.m / wb_crb_fixed_energy_sweep.m /
% wb_crb_repeated_centre_sweep.m. See those files for the full docstring;
% unchanged here.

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
% LOC_PINV_SVD_DIAG  Reused verbatim from wb_crb_repeated_centre_sweep.m.
%
%   J_inv      - SVD pseudoinverse of J, relative tolerance 1e-6
%   cond_J     - standard 2-norm condition number over ALL singular values
%   n_singular - count of singular values exceeding 1e-6*max(s)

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
