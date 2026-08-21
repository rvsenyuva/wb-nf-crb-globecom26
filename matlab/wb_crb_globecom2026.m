% =========================================================================
% wb_crb_globecom2026.m
% =========================================================================
% GLOBECOM 2026 version of the CRB diagnostic script.
%
% Changes from wb_crb_diagnostic_v2.m:
%   1. T = 64 (was 100) — matches GLOBECOM paper Table I.
%   2. Output format: PDF via exportgraphics (was EPS via print).
%   3. Figures sized for IEEE 2-column conference format:
%      - Single-column: 3.5 in (88.9 mm) width
%      - Double-column: 7.16 in (181.8 mm) width
%   4. No sgtitle or title() — IEEE caption-only convention.
%   5. Font: 8 pt axes, LaTeX-rendered axis labels.
%   6. Added full-array WB CRB reference line to Fig. 3.
%   7. Added TEST E: CRB vs N_RF (GLOBECOM Fig. 4).
%   8. Test A (FIM similarity) retained for console output only (no figure).
%   9. Test C (geometric diversity) produces GLOBECOM Fig. 4 candidate.
%
% Figures generated (GLOBECOM numbering):
%   fig2_crb_vs_bw.pdf         — CRB vs B (range only, single-column)
%   fig3_crb_vs_range.pdf      — CRB vs range (2 panels, double-column)
%   fig4_crb_vs_nrf.pdf        — CRB vs N_RF (single-column)
%
% CSV outputs (for GitHub reproducibility):
%   fig2_crb_vs_bw.csv         — CRB vs bandwidth data
%   fig3_crb_vs_range.csv      — CRB vs range data
%   fig4_crb_vs_nrf.csv        — CRB vs N_RF data
%   simulation_parameters.csv  — parameter table
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    April 2026
% =========================================================================

clear; close all; clc;
rng(42, 'twister');

%% ========================================================================
%  SECTION 1: PARAMETER SETUP (GLOBECOM 2026 Table I)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  WIDEBAND CRB — GLOBECOM 2026 FIGURES\n');
fprintf('=============================================================\n\n');

fc      = 28e9;                          % carrier frequency [Hz]
c0      = 3e8;                           % speed of light [m/s]
lam_c   = c0 / fc;                       % carrier wavelength [m]
d_ant   = lam_c / 2;                     % element spacing [m]
M       = 256;                           % number of antennas
N_RF    = 16;                            % number of RF chains (default)
D_ap    = (M - 1) * d_ant;              % array aperture [m]
r_RD    = 2 * D_ap^2 / lam_c;           % Rayleigh distance [m]
Delta_f = 120e3;                         % subcarrier spacing [Hz]

L       = 1;                             % single path (CRB clarity)
theta_true_deg = 40;                     % default angle [deg]
theta_true = theta_true_deg * pi / 180;
% Effective beamfocused Rayleigh distance (EBRD), Hussain et al. Thm 2:
%   r_EBRD < (r_RD/10) cos^2(theta).  Requires theta_true, so it is
%   defined here rather than with the array block above.
r_ebrd     = (2*D_ap^2/lam_c)/10 * cos(theta_true)^2;   % EBRD bound [m]
r_true     = 5;                          % default range [m]
omega_true = (2*pi*d_ant / lam_c) * cos(theta_true);
c_chirp    = (pi * d_ant^2 / lam_c) * sin(theta_true)^2;
kappa_true = c_chirp / r_true;
p_true     = 1;                          % path power
SNR_dB     = 10;                         % default SNR [dB]
N0_true    = sum(p_true) / (10^(SNR_dB/10));
N_snap     = 64;                         % *** CHANGED: was 100, now 64 ***

m_bar = ((0:M-1) - (M-1)/2).';          % centred element indices
W     = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));

% Error propagation Jacobian entries (at default theta, r)
d_omega_d_theta = -(2*pi*d_ant/lam_c) * sin(theta_true);

fprintf('  Array: M=%d, N_RF=%d, fc=%.0f GHz\n', M, N_RF, fc/1e9);
fprintf('  Source: theta=%.0f deg, r=%.0f m (EBRD=%.4f m, r_RD=%.4f m)\n', ...
        theta_true_deg, r_true, r_ebrd, r_RD);
fprintf('  SNR=%d dB, N0=%.4f, N=%d snapshots\n', SNR_dB, N0_true, N_snap);
fprintf('-------------------------------------------------------------\n\n');

%% ========================================================================
%  IEEE FIGURE DEFAULTS
% =========================================================================
% All figures use these settings for consistency.
IEEE_single_col_in = 3.5;    % single-column width [inches]
IEEE_double_col_in = 7.16;   % double-column width [inches]
IEEE_font_size     = 8;      % 8 pt for axis labels and ticks
IEEE_line_width    = 1.2;    % line width for curves
IEEE_marker_size   = 5;      % marker size

%% ========================================================================
%  TEST A: PER-SUBCARRIER FIM SIMILARITY (console output only)
% =========================================================================
fprintf('=============================================================\n');
fprintf('  TEST A: PER-SUBCARRIER FIM SIMILARITY\n');
fprintf('=============================================================\n\n');

B_test_vals = [100, 400, 800];

for ib = 1:length(B_test_vals)
    B_val = B_test_vals(ib) * 1e6;
    K_val = max(1, round(B_val / Delta_f));
    k_v = (0:K_val-1).';
    f_v = fc + (k_v - (K_val-1)/2) * Delta_f;
    al_v = f_v / fc;

    k_c = round(K_val/2);
    J_center = loc_compute_fim_single(omega_true, kappa_true, p_true, ...
                                       N0_true, al_v(k_c), m_bar, W, N_snap);
    norm_Jc = norm(J_center, 'fro');

    J_lo = loc_compute_fim_single(omega_true, kappa_true, p_true, ...
                                   N0_true, al_v(1), m_bar, W, N_snap);
    J_hi = loc_compute_fim_single(omega_true, kappa_true, p_true, ...
                                   N0_true, al_v(end), m_bar, W, N_snap);

    sim_lo = norm(J_lo - J_center, 'fro') / norm_Jc;
    sim_hi = norm(J_hi - J_center, 'fro') / norm_Jc;

    fprintf('  B = %4d MHz | ||J_lo-J_c||/||J_c|| = %.4f%% | ||J_hi-J_c||/||J_c|| = %.4f%%\n', ...
            B_test_vals(ib), sim_lo*100, sim_hi*100);
end
fprintf('\n');

%% ========================================================================
%  TEST B: CRB vs BANDWIDTH => GLOBECOM Fig. 2
% =========================================================================
fprintf('=============================================================\n');
fprintf('  TEST B: CRB vs BANDWIDTH (GLOBECOM Fig. 2)\n');
fprintf('=============================================================\n\n');

B_sweep_MHz = [0.12, 1, 5, 10, 30, 50, 100, 200, 400, 600, 800];
n_B = length(B_sweep_MHz);

CRB_theta_vs_B = zeros(n_B, 1);
CRB_r_vs_B     = zeros(n_B, 1);
K_s_used       = zeros(n_B, 1);

for ib = 1:n_B
    B_val = B_sweep_MHz(ib) * 1e6;
    K_val = max(1, round(B_val / Delta_f));
    K_s_loc = min(512, K_val);
    K_s_used(ib) = K_s_loc;

    if K_val == 1
        J_total = loc_compute_fim_single(omega_true, kappa_true, ...
                                          p_true, N0_true, 1.0, m_bar, W, N_snap);
    else
        k_v = (0:K_val-1).';
        f_v = fc + (k_v - (K_val-1)/2) * Delta_f;
        al_v = f_v / fc;
        idx_s = round(linspace(1, K_val, K_s_loc));
        al_sub = al_v(idx_s);

        J_total = zeros(3*L+1);
        for ks = 1:K_s_loc
            J_k = loc_compute_fim_single(omega_true, kappa_true, ...
                                          p_true, N0_true, al_sub(ks), m_bar, W, N_snap);
            J_total = J_total + J_k;
        end
    end

    J_inv = loc_pinv_svd(J_total);
    CRB_theta_vs_B(ib) = J_inv(1,1) / d_omega_d_theta^2;
    CRB_r_vs_B(ib)     = J_inv(2,2) * (r_true^2 / c_chirp)^2;

    fprintf('  B=%7.2f MHz | K_s=%4d | sqrt(CRB_r)=%8.5f m\n', ...
            B_sweep_MHz(ib), K_s_loc, sqrt(CRB_r_vs_B(ib)));
end

% Reference: pure 1/K_s scaling from the NB point
CRB_r_ref = CRB_r_vs_B(1) ./ K_s_used;

% Decomposition table
fprintf('\n  B [MHz]  | K_s  | Total [dB] | Data [dB] | Geom [dB]\n');
fprintf('  ---------+------+------------+-----------+----------\n');
for ib = 1:n_B
    total_r = 10*log10(CRB_r_vs_B(1) / CRB_r_vs_B(ib));
    data_r  = 10*log10(K_s_used(ib));
    geom_r  = total_r - data_r;
    fprintf('  %7.2f  | %4d | %+7.2f    | %+7.2f   | %+6.3f\n', ...
            B_sweep_MHz(ib), K_s_used(ib), total_r, data_r, geom_r);
end
fprintf('  ---------+------+------------+-----------+----------\n\n');

% --- GLOBECOM Fig. 2: CRB vs Bandwidth (range only, single-column) ---
fig2_font = 13;      % T-13b: local override, does not affect Figs 3/4
fig2_legend_font = 9; % T-13b: legend fix (Section 1.2 overflow)
fig2 = figure('Units', 'inches', 'Position', [1 1 IEEE_single_col_in 2.6]);
loglog(B_sweep_MHz, sqrt(CRB_r_vs_B), 'b-o', ...
       'LineWidth', IEEE_line_width, 'MarkerSize', IEEE_marker_size, ...
       'MarkerFaceColor', 'b');
hold on;
loglog(B_sweep_MHz, sqrt(CRB_r_ref), 'k--', 'LineWidth', 1.0);
xlabel('Bandwidth $B$ [MHz]', 'Interpreter', 'latex', 'FontSize', fig2_font);
ylabel('$\sqrt{\mathrm{CRB}_r}$ [m]', 'Interpreter', 'latex', 'FontSize', fig2_font);
lgd2 = legend({'Wideband CRB', '$1/\sqrt{K}$ scaling (data only)'}, ...
       'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', fig2_legend_font);
lgd2.ItemTokenSize = [20, 18];
grid on;
set(gca, 'FontSize', fig2_font);
set(gca, 'TickLabelInterpreter', 'latex');
set(gca, 'XTick', [1e-1 1e0 1e1 1e2 1e3]);

exportgraphics(fig2, 'fig2_crb_vs_bw.pdf', 'ContentType', 'vector');
fprintf('  Saved: fig2_crb_vs_bw.pdf\n\n');

% --- CSV export for Fig 2 ---
T_fig2 = table(B_sweep_MHz(:), K_s_used(:), ...
               sqrt(CRB_r_vs_B(:)), sqrt(CRB_r_ref(:)), ...
    'VariableNames', {'Bandwidth_MHz', 'K_s', ...
                      'sqrt_CRB_r_WB_m', 'sqrt_CRB_r_DataOnly_m'});
writetable(T_fig2, 'fig2_crb_vs_bw.csv');
fprintf('  Exported: fig2_crb_vs_bw.csv\n\n');

%% ========================================================================
%  TEST D: CRB vs RANGE => GLOBECOM Fig. 3
% =========================================================================
fprintf('=============================================================\n');
fprintf('  TEST D: CRB vs RANGE (GLOBECOM Fig. 3)\n');
fprintf('=============================================================\n\n');

B_fix   = 400e6;
K_fix   = round(B_fix / Delta_f);
K_s_fix = min(512, K_fix);
k_v_fix = (0:K_fix-1).';
f_v_fix = fc + (k_v_fix - (K_fix-1)/2) * Delta_f;
al_fix  = f_v_fix / fc;
idx_fix = round(linspace(1, K_fix, K_s_fix));
al_sub_fix = al_fix(idx_fix);

r_sweep = [1, 2, 3, 5, 8, 12, 20, 30, 50, 75, 100];
n_r = length(r_sweep);

CRB_theta_r_wb = zeros(n_r, 1);  CRB_r_r_wb = zeros(n_r, 1);
CRB_theta_r_nb = zeros(n_r, 1);  CRB_r_r_nb = zeros(n_r, 1);
CRB_theta_r_fa = zeros(n_r, 1);  CRB_r_r_fa = zeros(n_r, 1);  % full-array

% =========================================================================
% BOUND-DEFINITION NOTICE (added T-06, decision D10, 2026-08-10).
% -------------------------------------------------------------------------
% Panel (b) of GLOBECOM Fig. 3 (sqrt(CRB_r) vs range) plots the
% FULL-JACOBIAN range bound (CRB_r = T_omega + T_kappa + T_cross), not
% Eq. (19) of the manuscript. Eq. (19) takes C_kappa,kappa from the full
% FIM inverse and converts kappa-variance to r-variance via a Jacobian
% that treats theta as KNOWN; per RK-1 (correctness-risk register,
% GLOBECOM2026_Revision_ReviewerFeedback.md Section 9) this is neither
% the true joint (unconditional) range bound nor the strict known-angle
% bound. Gate CT-G (Sprint_Closure_Register.md, Session D+ closure,
% 2026-08-05) found the omitted omega/kappa cross term produces up to
% +0.691 dB of correction at r = 1 m (PASS-A at r = 5 m, |delta| =
% 0.0233 dB; FAIL-B over the full sweep), so the four locked worked-
% example anchors at r = 5 m are unaffected but the Fig. 3 curve itself
% must be regenerated under the corrected bound.
%
% The full-Jacobian values are sourced from csv/stageD/stageD_D1_ctg.csv,
% a P-RUN output of a SEPARATE script (stageD_ctg_o2_o3_s0c.m, sprint
% support code, not part of this repository's figure-reproduction path)
% rather than being recomputed inline here.
%
% Panel (a) (sqrt(CRB_theta) vs range) is UNAFFECTED and still uses
% CRB_theta_r_nb/wb/fa from the loop below unchanged: the identity
% T_omega = (2 r cot theta)^2 * CRB_theta shows CRB_theta is an INPUT to
% the correction, never its output, verified to 16 digits.
%
% CRB_r_r_nb/wb/fa (Eq. 19) are STILL computed below and still printed
% to console as a diagnostic value, but as of this edit they are NOT
% what panel (b) plots or what fig3_crb_vs_range.csv's r-columns record.
% Do not restore them to the panel (b) plot calls without re-opening
% gate CT-G.
% =========================================================================

% --- Load full-Jacobian range-bound values (panel (b) only), P-RUN ---
% Source: csv/stageD/stageD_D1_ctg.csv (config x r_m grid; 3 configs x
% 11 ranges). Path is relative to this script's location (matlab/), per
% the repository's existing run-from-matlab/ convention.
T_ctg = readtable('../csv/stageD/stageD_D1_ctg.csv');
CRBr_r_nb_FJ = zeros(n_r, 1);
CRBr_r_wb_FJ = zeros(n_r, 1);
CRBr_r_fa_FJ = zeros(n_r, 1);
for ir = 1:n_r
    r_val = r_sweep(ir);
    row_nb = T_ctg(strcmp(T_ctg.config, 'NB_compressed') & T_ctg.r_m == r_val, :);
    row_wb = T_ctg(strcmp(T_ctg.config, 'WB_compressed') & T_ctg.r_m == r_val, :);
    row_fa = T_ctg(strcmp(T_ctg.config, 'WB_fullarray')  & T_ctg.r_m == r_val, :);
    assert(height(row_nb) == 1 && height(row_wb) == 1 && height(row_fa) == 1, ...
           'T-06: stageD_D1_ctg.csv row count mismatch at r = %g m', r_val);
    CRBr_r_nb_FJ(ir) = row_nb.sqrtV_fullJac_m;
    CRBr_r_wb_FJ(ir) = row_wb.sqrtV_fullJac_m;
    CRBr_r_fa_FJ(ir) = row_fa.sqrtV_fullJac_m;
end

% Full-array combiner: W_full = I_M (identity)
W_full = eye(M);

for ir = 1:n_r
    r_val = r_sweep(ir);
    kappa_val = c_chirp / r_val;
    d_kappa_d_r_val = -c_chirp / r_val^2;

    % --- Narrowband compressed CRB (K=1) ---
    J_nb = loc_compute_fim_single(omega_true, kappa_val, p_true, N0_true, ...
                                   1.0, m_bar, W, N_snap);
    J_nb_inv = loc_pinv_svd(J_nb);
    CRB_theta_r_nb(ir) = J_nb_inv(1,1) / d_omega_d_theta^2;
    CRB_r_r_nb(ir)     = J_nb_inv(2,2) / d_kappa_d_r_val^2;

    % --- Wideband compressed CRB ---
    J_wb = zeros(3*L+1);
    for ks = 1:K_s_fix
        J_k = loc_compute_fim_single(omega_true, kappa_val, p_true, N0_true, ...
                                      al_sub_fix(ks), m_bar, W, N_snap);
        J_wb = J_wb + J_k;
    end
    J_wb_inv = loc_pinv_svd(J_wb);
    CRB_theta_r_wb(ir) = J_wb_inv(1,1) / d_omega_d_theta^2;
    CRB_r_r_wb(ir)     = J_wb_inv(2,2) / d_kappa_d_r_val^2;

    % --- Wideband full-array CRB (W = I_M) ---
    J_fa = zeros(3*L+1);
    for ks = 1:K_s_fix
        J_k = loc_compute_fim_single(omega_true, kappa_val, p_true, N0_true, ...
                                      al_sub_fix(ks), m_bar, W_full, N_snap);
        J_fa = J_fa + J_k;
    end
    J_fa_inv = loc_pinv_svd(J_fa);
    CRB_theta_r_fa(ir) = J_fa_inv(1,1) / d_omega_d_theta^2;
    CRB_r_r_fa(ir)     = J_fa_inv(2,2) / d_kappa_d_r_val^2;

    total_r_dB = 10*log10(CRB_r_r_nb(ir) / CRB_r_r_wb(ir));
    fprintf('  r=%5.1f m | NB_r=%.4f m | WB_r=%.6f m | FA_r=%.6f m | gain=%+5.1f dB\n', ...
            r_val, sqrt(CRB_r_r_nb(ir)), sqrt(CRB_r_r_wb(ir)), ...
            sqrt(CRB_r_r_fa(ir)), total_r_dB);
end

% --- GLOBECOM Fig. 3: CRB vs Range (double-column, 2 panels) ---
fig3_font = 13;         % T-13b: local override (last use of shared font size below)
fig3_legend_font = 9;   % T-13b: legend font, matches Figs 2/4's accepted pattern
fig3 = figure('Units', 'inches', 'Position', [1 1 IEEE_double_col_in 3.0]);

ax3a = subplot(1,2,1);
h3a_nb = semilogy(r_sweep, sqrt(CRB_theta_r_nb)*180/pi, 'r--s', ...
         'LineWidth', IEEE_line_width, 'MarkerSize', IEEE_marker_size-1); hold on;
h3a_wb = semilogy(r_sweep, sqrt(CRB_theta_r_wb)*180/pi, 'b-o', ...
         'LineWidth', IEEE_line_width, 'MarkerSize', IEEE_marker_size-1, ...
         'MarkerFaceColor', 'b');
h3a_fa = semilogy(r_sweep, sqrt(CRB_theta_r_fa)*180/pi, 'k:d', ...
         'LineWidth', 1.0, 'MarkerSize', IEEE_marker_size-2);
h3a_eb = xline(r_ebrd, '-.', 'Color', [0 0.6 0], 'LineWidth', 0.8);
xlabel('Range $r$ [m]', 'Interpreter', 'latex', 'FontSize', fig3_font);
ylabel('$\sqrt{\mathrm{CRB}_\theta}$ [deg]', 'Interpreter', 'latex', 'FontSize', fig3_font);
grid on; set(gca, 'FontSize', fig3_font);
set(gca, 'XTick', [0 20 40 60 80 100]);
text(0.05, 0.05, '(a)', 'Units', 'normalized', 'FontSize', fig3_font, ...
     'FontWeight', 'bold', 'VerticalAlignment', 'bottom');

ax3b = subplot(1,2,2);
% Full-Jacobian bound (decision D10) -- see BOUND-DEFINITION NOTICE above.
semilogy(r_sweep, CRBr_r_nb_FJ, 'r--s', ...
         'LineWidth', IEEE_line_width, 'MarkerSize', IEEE_marker_size-1); hold on;
semilogy(r_sweep, CRBr_r_wb_FJ, 'b-o', ...
         'LineWidth', IEEE_line_width, 'MarkerSize', IEEE_marker_size-1, ...
         'MarkerFaceColor', 'b');
semilogy(r_sweep, CRBr_r_fa_FJ, 'k:d', ...
         'LineWidth', 1.0, 'MarkerSize', IEEE_marker_size-2);
xline(r_ebrd, '-.', 'Color', [0 0.6 0], 'LineWidth', 0.8);
xlabel('Range $r$ [m]', 'Interpreter', 'latex', 'FontSize', fig3_font);
ylabel('$\sqrt{\mathrm{CRB}_r}$ [m]', 'Interpreter', 'latex', 'FontSize', fig3_font);
grid on; set(gca, 'FontSize', fig3_font);
set(gca, 'XTick', [0 20 40 60 80 100]);
set(gca, 'YTick', [1e-5 1e-4 1e-3 1e-2 1e-1 1e0]);
text(0.05, 0.05, '(b)', 'Units', 'normalized', 'FontSize', fig3_font, ...
     'FontWeight', 'bold', 'VerticalAlignment', 'bottom');

% Raise subplots to make room for shared legend below
% T-13b: floor raised from 0.20 to 0.28 to open clearance between each
% panel's x-axis label and the legend box, which became cramped once
% fonts were enlarged (author-reported overlap).
ax3a.Position(2) = 0.28;  ax3a.Position(4) = 0.62;
ax3b.Position(2) = 0.28;  ax3b.Position(4) = 0.62;

% Shared horizontal legend below both subplots
lgd3 = legend([h3a_nb, h3a_wb, h3a_fa, h3a_eb], ...
              'NB compressed', 'WB compressed', 'WB full-array', 'EBRD', ...
              'Interpreter', 'latex', 'FontSize', fig3_legend_font, ...
              'Orientation', 'horizontal', 'NumColumns', 4);
set(lgd3, 'Units', 'normalized');
lgd3.Position = [0.12, 0.01, 0.78, 0.05];

exportgraphics(fig3, 'fig3_crb_vs_range.pdf', 'ContentType', 'vector');
fprintf('\n  Saved: fig3_crb_vs_range.pdf\n\n');

% --- CSV export for Fig 3 ---
% Panel (b) columns below are full-Jacobian (decision D10), not Eq. (19).
% See BOUND-DEFINITION NOTICE above.
T_fig3 = table(r_sweep(:), ...
               sqrt(CRB_theta_r_nb(:))*180/pi, ...
               sqrt(CRB_theta_r_wb(:))*180/pi, ...
               sqrt(CRB_theta_r_fa(:))*180/pi, ...
               CRBr_r_nb_FJ(:), ...
               CRBr_r_wb_FJ(:), ...
               CRBr_r_fa_FJ(:), ...
    'VariableNames', {'Range_m', ...
                      'sqrt_CRB_theta_NB_deg', ...
                      'sqrt_CRB_theta_WB_deg', ...
                      'sqrt_CRB_theta_FA_deg', ...
                      'sqrt_CRB_r_NB_m', ...
                      'sqrt_CRB_r_WB_m', ...
                      'sqrt_CRB_r_FA_m'});
writetable(T_fig3, 'fig3_crb_vs_range.csv');
fprintf('  Exported: fig3_crb_vs_range.csv\n\n');

%% ========================================================================
%  TEST E: CRB vs N_RF => GLOBECOM Fig. 4
% =========================================================================
fprintf('=============================================================\n');
fprintf('  TEST E: CRB vs N_RF (GLOBECOM Fig. 4)\n');
fprintf('=============================================================\n\n');

N_RF_sweep = [4, 8, 16, 32, 64];
n_nrf = length(N_RF_sweep);

CRB_theta_nrf = zeros(n_nrf, 1);
CRB_r_nrf     = zeros(n_nrf, 1);

B_fig4 = 400e6;
K_fig4 = round(B_fig4 / Delta_f);
K_s_fig4 = min(512, K_fig4);
k_v4   = (0:K_fig4-1).';
f_v4   = fc + (k_v4 - (K_fig4-1)/2) * Delta_f;
al_v4  = f_v4 / fc;
idx_s4 = round(linspace(1, K_fig4, K_s_fig4));
al_sub4 = al_v4(idx_s4);

d_kappa_d_r_def = -c_chirp / r_true^2;

for inrf = 1:n_nrf
    nrf_val = N_RF_sweep(inrf);

    % Generate combiner for this N_RF (same RNG seed for reproducibility)
    rng_state = rng;                     % save state
    rng(42, 'twister');                  % reset to common seed
    W_loc = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, nrf_val));
    rng(rng_state);                      % restore state

    J_wb = zeros(3*L+1);
    for ks = 1:K_s_fig4
        J_k = loc_compute_fim_single(omega_true, kappa_true, p_true, ...
                                      N0_true, al_sub4(ks), m_bar, W_loc, N_snap);
        J_wb = J_wb + J_k;
    end
    J_wb_inv = loc_pinv_svd(J_wb);
    CRB_theta_nrf(inrf) = J_wb_inv(1,1) / d_omega_d_theta^2;
    CRB_r_nrf(inrf)     = J_wb_inv(2,2) / d_kappa_d_r_def^2;

    fprintf('  N_RF=%3d | sqrt(CRB_theta)=%.6f deg | sqrt(CRB_r)=%.6f m\n', ...
            nrf_val, sqrt(CRB_theta_nrf(inrf))*180/pi, sqrt(CRB_r_nrf(inrf)));
end

% Full-array reference (N_RF = M = 256)
J_fa_ref = zeros(3*L+1);
for ks = 1:K_s_fig4
    J_k = loc_compute_fim_single(omega_true, kappa_true, p_true, ...
                                  N0_true, al_sub4(ks), m_bar, W_full, N_snap);
    J_fa_ref = J_fa_ref + J_k;
end
J_fa_ref_inv = loc_pinv_svd(J_fa_ref);
CRB_r_fa_ref = J_fa_ref_inv(2,2) / d_kappa_d_r_def^2;
CRB_theta_fa_ref = J_fa_ref_inv(1,1) / d_omega_d_theta^2;
fprintf('  Full-array (M=%d) | sqrt(CRB_r)=%.6f m\n', M, sqrt(CRB_r_fa_ref));

% --- GLOBECOM Fig. 4: CRB vs N_RF (single-column) ---
fig4_font = 13;        % T-13b: local override, matches Fig 2's accepted result
fig4_legend_font = 9;  % T-13b: legend fix (Section 1.2 overflow), matches Fig 2
fig4 = figure('Units', 'inches', 'Position', [1 1 IEEE_single_col_in 2.6]);
semilogy(N_RF_sweep, sqrt(CRB_r_nrf), 'b-o', ...
         'LineWidth', IEEE_line_width, 'MarkerSize', IEEE_marker_size, ...
         'MarkerFaceColor', 'b');
hold on;
yline(sqrt(CRB_r_fa_ref), 'k--', 'LineWidth', 1.0);
xlabel('Number of RF chains $N_\mathrm{RF}$', 'Interpreter', 'latex', 'FontSize', fig4_font);
ylabel('$\sqrt{\mathrm{CRB}_r}$ [m]', 'Interpreter', 'latex', 'FontSize', fig4_font);
legend({'Compressed CRB', 'Full-array CRB ($N_\mathrm{RF}=M$)'}, ...
       'Interpreter', 'latex', 'FontSize', fig4_legend_font, 'Location', 'northeast');
lgd4 = gca().Legend;
lgd4.ItemTokenSize = [20, 18];
grid on;
set(gca, 'FontSize', fig4_font, 'XTick', N_RF_sweep);
set(gca, 'TickLabelInterpreter', 'latex');

exportgraphics(fig4, 'fig4_crb_vs_nrf.pdf', 'ContentType', 'vector');
fprintf('\n  Saved: fig4_crb_vs_nrf.pdf\n\n');

% --- CSV export for Fig 4 ---
T_fig4 = table(N_RF_sweep(:), ...
               sqrt(CRB_r_nrf(:)), ...
               repmat(sqrt(CRB_r_fa_ref), n_nrf, 1), ...
    'VariableNames', {'N_RF', ...
                      'sqrt_CRB_r_compressed_m', ...
                      'sqrt_CRB_r_fullarray_m'});
writetable(T_fig4, 'fig4_crb_vs_nrf.csv');
fprintf('  Exported: fig4_crb_vs_nrf.csv\n\n');

%% ========================================================================
%  SUMMARY
% =========================================================================
fprintf('=============================================================\n');
fprintf('  GLOBECOM 2026 FIGURE GENERATION COMPLETE\n');
fprintf('=============================================================\n');
fprintf('  fig2_crb_vs_bw.pdf        (single-column, 3.5 in)\n');
fprintf('  fig3_crb_vs_range.pdf     (double-column, 7.16 in)\n');
fprintf('  fig4_crb_vs_nrf.pdf       (single-column, 3.5 in)\n');
fprintf('  fig2_crb_vs_bw.csv        (CRB vs bandwidth data)\n');
fprintf('  fig3_crb_vs_range.csv     (CRB vs range data)\n');
fprintf('  fig4_crb_vs_nrf.csv       (CRB vs N_RF data)\n');
fprintf('  simulation_parameters.csv (parameter table)\n');
fprintf('=============================================================\n');
fprintf('  Parameters: M=%d, N_RF=%d (default), fc=%.0f GHz,\n', M, N_RF, fc/1e9);
fprintf('              theta=%d deg, r=%d m, SNR=%d dB, N=%d\n', ...
        theta_true_deg, r_true, SNR_dB, N_snap);
fprintf('=============================================================\n');

% --- Parameter summary CSV ---
params = { ...
    'fc_Hz',          fc; ...
    'lambda_c_m',     lam_c; ...
    'd_ant_m',        d_ant; ...
    'M',              M; ...
    'N_RF_default',   N_RF; ...
    'D_aperture_m',   D_ap; ...
    'r_RD_m',         r_RD; ...
    'r_EBRD_m',       r_ebrd; ...
    'Delta_f_Hz',     Delta_f; ...
    'L',              L; ...
    'theta_deg',      theta_true_deg; ...
    'r_default_m',    r_true; ...
    'SNR_dB',         SNR_dB; ...
    'N0',             N0_true; ...
    'N_snapshots',    N_snap; ...
    'svd_tol_rel',    1e-6; ...
    'rng_seed',       42; ...
};
T_params = cell2table(params, 'VariableNames', {'Parameter', 'Value'});
writetable(T_params, 'simulation_parameters.csv');
fprintf('  Exported: simulation_parameters.csv\n');

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function J = loc_compute_fim_single(omega, kappa, p, N0, alpha_k, m_bar, W, N_snap)
% LOC_COMPUTE_FIM_SINGLE  Per-subcarrier Slepian-Bangs FIM.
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
