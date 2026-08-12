% =========================================================================
% wb_crb_ks_sweep.m
% =========================================================================
% GLOBECOM 2026 camera-ready sprint, task T-11 (CT-D residual K_s sweep).
%
% Answers reviewer item R3-3's K_s-cap sensitivity bullet: shows
% sqrt(CRB_r) at fixed B = 400 MHz over K_s in {64,128,256,512,1024,K},
% together with the Proposition-1 data-diversity prediction Delta_DD and
% the residual Delta_GD = Total_dB - Delta_DD. The combiner-ensemble half
% of R3-3 is already discharged elsewhere (385-draw ensemble, AC-3 prose)
% and is NOT reproduced here.
%
% Reused unmodified from wb_crb_globecom2026.m:
%   - loc_compute_fim_single (Slepian-Bangs FIM at a single subcarrier)
%   - loc_pinv_svd (SVD pseudoinverse, 1e-6 relative tolerance)
%   - rng(42,'twister') as the first random call, single fixed combiner
%   - operating point (fc, M, N_RF, theta, r, SNR) matching the
%     manuscript's worked example (lines 762-775 as of T-11 open)
%
% K_s = 1 reference point (Total_dB denominator): computed as its own
% single-subcarrier FIM at B = 400 MHz (center frequency, alpha = 1),
% NOT the B = 0.12 MHz point used as CRB_r_vs_B(1) in the existing
% bandwidth-sweep script. That point is a different B and would silently
% mix bandwidths into a fixed-B sweep. Confirmed with author 2026-08-12.
%
% K_s = K = 3333 endpoint (full 400 MHz band, no subcarrier subsampling):
% idx_s = 1:K_val used directly, NOT round(linspace(1,K_val,K_s)), since
% linspace-subsampling all K_val points is a no-op that risks an
% off-by-one at the endpoints.
%
% Provenance: P-RUN (author-executed MATLAB, R2025b).
% Encoding: 7-bit ASCII.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% Ref:     GLOBECOM 2026 camera-ready sprint, task T-11 (register),
%          reviewer item R3-3 (GLOBECOM2026_Revision_ReviewerFeedback.md)
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (matches manuscript worked example)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  T-11 -- CT-D RESIDUAL K_s SWEEP (R3-3, K_s-cap sensitivity)\n');
fprintf('=============================================================\n\n');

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
p_true     = 1;                          % path power
SNR_dB     = 10;                         % operating-point SNR [dB]
N0_true    = sum(p_true) / (10^(SNR_dB/10));
N_snap     = 64;

m_bar = ((0:M-1) - (M-1)/2).';          % centred element indices
W     = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));  % seed-42 combiner

d_omega_d_theta = -(2*pi*d_ant/lam_c) * sin(theta_true);

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m\n', theta_true_deg, r_true);
fprintf('  SNR=%d dB, N0=%.4f, N=%d snapshots\n', SNR_dB, N0_true, N_snap);
fprintf('  B (fixed) = %.0f MHz, Delta_f = %.0f kHz\n', B_val/1e6, Delta_f/1e3);

% K = full subcarrier count at the operating bandwidth (P-CALC, re-derived
% here rather than hand-copied; must equal 3333 before trusting anything
% downstream).
K_val_full = round(B_val / Delta_f);
fprintf('  K = round(B/Delta_f) = %d  (expected 3333)\n', K_val_full);
if K_val_full ~= 3333
    error('wb_crb_ks_sweep:K_mismatch', ...
        'K_val_full = %d, expected 3333. STOP and flag before proceeding.', ...
        K_val_full);
end
fprintf('-------------------------------------------------------------\n\n');

%% ========================================================================
%  SECTION 2: K_s = 1 REFERENCE POINT (Total_dB denominator)
% =========================================================================
% Dedicated single-subcarrier FIM at B = 400 MHz, center frequency
% (alpha = 1). This is the sweep's own narrowband anchor -- distinct from
% CRB_r_vs_B(1) in wb_crb_globecom2026.m, which is evaluated at B = 0.12
% MHz, a different bandwidth entirely.
fprintf('=============================================================\n');
fprintf('  K_s = 1 REFERENCE (narrowband anchor at B = 400 MHz)\n');
fprintf('=============================================================\n\n');

J_ref = loc_compute_fim_single(omega_true, kappa_true, p_true, ...
                                N0_true, 1.0, m_bar, W, N_snap);
J_ref_inv = loc_pinv_svd(J_ref);
CRB_r_Ks1 = J_ref_inv(2,2) * (r_true^2 / c_chirp)^2;

fprintf('  K_s=1 (narrowband anchor): sqrt(CRB_r) = %.6f m\n\n', ...
        sqrt(CRB_r_Ks1));

%% ========================================================================
%  SECTION 3: K_s SWEEP AT FIXED B = 400 MHz  (T-11 / R3-3 main result)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  K_s SWEEP AT B = 400 MHz  (T-11, R3-3)\n');
fprintf('=============================================================\n\n');

K_s_sweep = [64, 128, 256, 512, 1024, K_val_full];
n_Ks = length(K_s_sweep);

CRB_r_vs_Ks = zeros(n_Ks, 1);

k_v_full = (0:K_val_full-1).';
f_v_full = fc + (k_v_full - (K_val_full-1)/2) * Delta_f;
al_v_full = f_v_full / fc;

for ik = 1:n_Ks
    K_s_here = K_s_sweep(ik);

    if K_s_here == K_val_full
        % Full band: every subcarrier, no subsampling. Flagged explicitly
        % per T-11 spec Section 2 -- linspace-subsampling all points is a
        % no-op that risks an off-by-one at the endpoints.
        idx_s = (1:K_val_full).';
    else
        idx_s = round(linspace(1, K_val_full, K_s_here));
    end
    al_sub = al_v_full(idx_s);

    J_total = zeros(3*L+1);
    for ks = 1:K_s_here
        J_k = loc_compute_fim_single(omega_true, kappa_true, ...
                                      p_true, N0_true, al_sub(ks), ...
                                      m_bar, W, N_snap);
        J_total = J_total + J_k;
    end

    J_inv = loc_pinv_svd(J_total);
    CRB_r_vs_Ks(ik) = J_inv(2,2) * (r_true^2 / c_chirp)^2;

    fprintf('  K_s=%5d | sqrt(CRB_r) = %10.6e m\n', ...
            K_s_here, sqrt(CRB_r_vs_Ks(ik)));
end
fprintf('\n');

%% ========================================================================
%  SECTION 4: SANITY GATE -- K_s=512 must reproduce 487.12 um
% =========================================================================
fprintf('=============================================================\n');
fprintf('  SANITY GATE: K_s=512 vs manuscript worked-example value\n');
fprintf('=============================================================\n\n');

idx_512 = find(K_s_sweep == 512, 1);
sqrtCRB_512_um = sqrt(CRB_r_vs_Ks(idx_512)) * 1e6;
manuscript_um  = 487.12;
rel_err = abs(sqrtCRB_512_um - manuscript_um) / manuscript_um;

fprintf('  Computed  sqrt(CRB_r) at K_s=512: %.4f um\n', sqrtCRB_512_um);
fprintf('  Manuscript worked-example value:  %.4f um\n', manuscript_um);
fprintf('  Relative error: %.6e\n\n', rel_err);

if rel_err > 1e-3
    error('wb_crb_ks_sweep:sanity_gate_fail', ...
        ['SANITY GATE FAILED: K_s=512 point does not reproduce the ' ...
         'manuscript''s 487.12 um to reasonable tolerance (rel_err=%.4e). ' ...
         'STOP. Do not trust the other five sweep points. Check SNR, ' ...
         'seed placement, or script drift before proceeding.'], rel_err);
else
    fprintf('  SANITY GATE PASSED (tolerance 1e-3 relative).\n\n');
end

%% ========================================================================
%  SECTION 5: Delta_DD / Delta_GD DECOMPOSITION
% =========================================================================
fprintf('=============================================================\n');
fprintf('  DECOMPOSITION: Total_dB = Delta_DD + Delta_GD\n');
fprintf('=============================================================\n\n');

Total_dB   = zeros(n_Ks, 1);
Delta_DD   = zeros(n_Ks, 1);
Delta_GD   = zeros(n_Ks, 1);

fprintf('  K_s   | Total [dB] | Delta_DD [dB] | Delta_GD [dB]\n');
fprintf('  ------+------------+---------------+---------------\n');
for ik = 1:n_Ks
    Total_dB(ik) = 10*log10(CRB_r_Ks1 / CRB_r_vs_Ks(ik));
    Delta_DD(ik) = 10*log10(K_s_sweep(ik));   % Proposition 1 closed form
    Delta_GD(ik) = Total_dB(ik) - Delta_DD(ik);
    fprintf('  %5d | %+9.4f  | %+12.4f  | %+12.4f\n', ...
            K_s_sweep(ik), Total_dB(ik), Delta_DD(ik), Delta_GD(ik));
end
fprintf('\n');

Delta_GD_range = max(Delta_GD) - min(Delta_GD);
fprintf('  Delta_GD range across sweep: %.4f dB (max %.4f, min %.4f)\n\n', ...
        Delta_GD_range, max(Delta_GD), min(Delta_GD));

%% ========================================================================
%  SECTION 6: CSV EXPORT
% =========================================================================
ts = datestr(now, 'yyyymmdd_HHMMSS');
csv_name = sprintf('wb_crb_ks_sweep_%s.csv', ts);

T_out = table(K_s_sweep(:), sqrt(CRB_r_vs_Ks(:)), Total_dB(:), ...
              Delta_DD(:), Delta_GD(:), ...
    'VariableNames', {'K_s', 'sqrtCRBr_m', 'Total_dB', ...
                       'Delta_DD_dB', 'Delta_GD_dB'});
writetable(T_out, csv_name);
fprintf('  Exported: %s\n\n', csv_name);

fprintf('=============================================================\n');
fprintf('  T-11 SWEEP COMPLETE\n');
fprintf('=============================================================\n');

%% ========================================================================
%  LOCAL FUNCTIONS (reused unmodified from wb_crb_globecom2026.m)
% =========================================================================
function J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_COMPUTE_FIM_SINGLE
%
%   J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
%
%   Computes the (3L+1) x (3L+1) FIM for the parameter vector
%   eta = [omega_1,...,omega_L, kappa_1,...,kappa_L, p_1,...,p_L, N0]
%   at a single subcarrier characterised by frequency ratio alpha_k.
%
%   Inputs:
%     omega    - L x 1  spatial frequencies
%     kappa    - L x 1  Fresnel curvatures
%     p        - L x 1  path powers
%     N0       - scalar  noise variance
%     alpha_k  - scalar  frequency ratio f_k/f_c
%     m_bar    - M x 1  centred element indices
%     W        - M x N_RF  analog combiner
%     N_snap   - scalar  number of snapshots
%
%   Output:
%     J        - (3L+1) x (3L+1)  Fisher information matrix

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

    % Covariance derivatives
    dR = cell(n_params, 1);
    for ell = 1:L_loc
        % d/d(omega_ell)
        da_domega = 1j * alpha_k * (m_bar .* a_all(:, ell));
        dot_d_omega = W' * da_domega;
        dR{ell} = p(ell) * (dot_d_omega * d_all(:,ell)' ...
                           + d_all(:,ell) * dot_d_omega');
        % d/d(kappa_ell)
        da_dkappa = -1j * alpha_k * (m_bar.^2 .* a_all(:, ell));
        dot_d_kappa = W' * da_dkappa;
        dR{L_loc + ell} = p(ell) * (dot_d_kappa * d_all(:,ell)' ...
                                   + d_all(:,ell) * dot_d_kappa');
        % d/d(p_ell)
        dR{2*L_loc + ell} = d_all(:,ell) * d_all(:,ell)';
    end
    % d/d(N0)
    dR{n_params} = WtW;

    % Assemble FIM (Slepian-Bangs formula)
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

function J_inv = loc_pinv_svd(J)
% LOC_PINV_SVD  SVD pseudoinverse with relative tolerance 1e-6.
    [U, S, V] = svd(J);
    s = diag(S);
    tol = 1e-6 * max(s);
    s_inv = zeros(size(s));
    s_inv(s > tol) = 1 ./ s(s > tol);
    J_inv = V * diag(s_inv) * U';
end
