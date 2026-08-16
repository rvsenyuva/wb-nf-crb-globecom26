% =========================================================================
% wb_mismatch_heatmap_globecom2026.m
% =========================================================================
% Purpose:  Generate Fig. 1 for GLOBECOM 2026 paper.
%           2-D heatmap of relative compressed-covariance mismatch
%           delta(k,r) = ||R_{y,k} - R_{y,c}||_F / ||R_{y,c}||_F
%           as a function of subcarrier index (x) and range (y).
%           Three panels: B = 100, 400, 800 MHz.
%
% Output:   fig1_mismatch_heatmap.pdf  (double-column, 7.16 in width)
%
% Format:   IEEE 2-column conference, 8pt fonts, parula colormap,
%           no sgtitle, LaTeX-rendered labels.
%
% Author:   V. Senyuva (Maltepe University)
% Date:     April 2026
% =========================================================================

clear; close all; clc;

%% ---- Physical constants and array parameters (Paper B defaults) --------
fc       = 28e9;                    % carrier frequency [Hz]
c        = 3e8;                     % speed of light [m/s]
lambda_c = c / fc;                  % carrier wavelength [m]
d_ant    = lambda_c / 2;            % element spacing [m]

M        = 256;                     % number of antennas (XL-ULA)
N_RF     = 16;                      % number of RF chains
D_ap     = (M - 1) * d_ant;         % array aperture [m]
r_RD     = 2 * D_ap^2 / lambda_c;   % Rayleigh distance [m]

%% ---- Source parameters (single path for CRB clarity) -------------------
L         = 1;
theta_deg = 40;                     % default angle [deg]
theta_rad = theta_deg * pi / 180;
p_ell     = 1;                      % unit path power

% Noise variance (SNR = 10 dB per antenna)
SNR_dB = 10;
N0     = p_ell * M / (10^(SNR_dB/10) * M);

%% ---- OFDM parameters (5G NR numerology 3) ------------------------------
Delta_f = 120e3;                    % subcarrier spacing [Hz]

%% ---- Sweep parameters --------------------------------------------------
B_set   = [100e6, 400e6, 800e6];    % bandwidths [Hz]
N_B     = length(B_set);

% Range sweep: logarithmic from 1 m to 100 m
r_vec   = logspace(log10(1), log10(100), 50);
N_r     = length(r_vec);

% Subcarrier subsampling: use N_sub evenly spaced subcarriers for speed
N_sub   = 64;

%% ---- Centered element indices ------------------------------------------
m_idx = (0:M-1).';
m_bar = m_idx - (M - 1) / 2;

%% ---- Random-phase analog combiner (Paper B convention) -----------------
rng(42, 'twister');
W = (1/sqrt(M)) * exp(1j * 2 * pi * rand(M, N_RF));

%% ---- Precompute center-frequency Fresnel parameters --------------------
omega_c = (2*pi*d_ant / lambda_c) * cos(theta_rad);

%% ---- Main computation loop --------------------------------------------
% Store: delta_map{ib}(i_sub, i_r)  and  alpha_map{ib}(i_sub)
delta_map = cell(N_B, 1);
alpha_map = cell(N_B, 1);

for ib = 1:N_B
    B = B_set(ib);
    K = round(B / Delta_f);

    % Subcarrier indices (1-based): subsample uniformly
    k_indices = round(linspace(1, K, N_sub));
    k_center  = round(K / 2);

    % Frequency ratios
    k_all     = (0:K-1).';
    f_all     = fc + (k_all - (K-1)/2) * Delta_f;
    alpha_all = f_all / fc;

    % Subsampled frequency ratios
    alpha_sub = alpha_all(k_indices);
    alpha_c   = alpha_all(k_center);

    alpha_map{ib} = alpha_sub;
    delta_map{ib} = zeros(N_sub, N_r);

    for ir = 1:N_r
        r = r_vec(ir);
        kappa_c_val = (pi * d_ant^2 / (lambda_c * r)) * sin(theta_rad)^2;

        % Center-subcarrier compressed covariance
        Ry_c = build_Ry(alpha_c, omega_c, kappa_c_val, ...
                        m_bar, W, p_ell, N0, L);
        norm_c = norm(Ry_c, 'fro');

        % Compute mismatch at each subsampled subcarrier
        for is = 1:N_sub
            Ry_k = build_Ry(alpha_sub(is), omega_c, kappa_c_val, ...
                            m_bar, W, p_ell, N0, L);
            delta_map{ib}(is, ir) = norm(Ry_k - Ry_c, 'fro') / norm_c;
        end
    end

    fprintf('B = %d MHz: max mismatch = %.1f%%\n', ...
            B/1e6, max(delta_map{ib}(:))*100);
end

%% ---- Publication-quality figure ----------------------------------------
fig = figure('Units', 'inches', 'Position', [1 1 7.16 2.2]);

% Shared colormap limits (percentage)
c_max = max(cellfun(@(x) max(x(:)), delta_map)) * 100;
c_min = 0;

panel_labels = {'(a)', '(b)', '(c)'};

for ib = 1:N_B
    ax = subplot(1, 3, ib);

    B = B_set(ib);
    K = round(B / Delta_f);
    beta = B / fc;

    % x-axis: frequency ratio alpha_k
    % y-axis: range r [m]
    % z-axis: mismatch delta [%]
    imagesc(alpha_map{ib}, r_vec, (delta_map{ib}).' * 100);
    set(ax, 'YDir', 'normal');
    set(ax, 'YScale', 'log');

    % Axis labels
    xlabel('$\alpha_k = f_k / f_c$', ...
           'Interpreter', 'latex', 'FontSize', 16);
    if ib == 1
        ylabel('Range $r$ [m]', ...
               'Interpreter', 'latex', 'FontSize', 16);
    else
        set(ax, 'YTickLabel', []);
    end

    % Panel title (inside, no sgtitle)
    title(sprintf('%s $B = %d$ MHz', panel_labels{ib}, B/1e6), ...
          'Interpreter', 'latex', 'FontSize', 16);

    colormap(ax, parula);
    caxis([c_min, c_max]);

    set(ax, 'FontSize', 16, 'TickLabelInterpreter', 'latex');

    % Y-tick at selected values (labels shown on panel (a) only -- see
    % ib==1 branch above; panels (b)/(c) share the same range axis)
    set(ax, 'YTick', [1 2 5 10 20 50 100]);
    if ib == 1
        set(ax, 'YTickLabel', {'1','2','5','10','20','50','100'});
    end

    % Add 5% contour line
    hold on;
    [C_cont, h_cont] = contour(alpha_map{ib}, r_vec, ...
                                (delta_map{ib}).' * 100, ...
                                [5 5], 'w-', 'LineWidth', 1.0);
    hold off;
end

% Shared colorbar on the right
cb = colorbar('Position', [0.92 0.18 0.015 0.72]);
cb.FontSize = 14;
cb.TickLabelInterpreter = 'latex';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 16;
cb.Label.String = 'Mismatch $\delta$ [\%]';

% Tighten subplots
for ib = 1:N_B
    ax = subplot(1, 3, ib);
    pos = ax.Position;
    % Adjust widths to leave room for colorbar
    ax.Position = [0.07 + (ib-1)*0.28, 0.18, 0.25, 0.72];
end

%% ---- Export as PDF (vector) --------------------------------------------
% T-13b fix: exportgraphics's tight-crop auto-expands the bounding box to
% accommodate the larger fonts/colorbar label introduced by this task,
% which was silently reopening the aspect ratio (Gate B). Pin the figure's
% own Position back to the declared 7.16 x 2.2 in canvas immediately
% before export so the exported box matches the canvas, not the tight
% content extent.
set(fig, 'Units', 'inches', 'Position', [1 1 7.16 2.2]);
%disp(fig.Position)
%disp(get(gcf,'PaperPosition'))
exportgraphics(fig, 'fig1_mismatch_heatmap.pdf', ...
               'ContentType', 'vector', 'Resolution', 300);
fprintf('\nExported: fig1_mismatch_heatmap.pdf\n');
fprintf('Figure width: 7.16 inches (double-column IEEE)\n');

%% ---- Export mismatch data to CSV for reproducibility -------------------
fprintf('\n--- Exporting CSV data for reproducibility ---\n');

for ib = 1:N_B
    B = B_set(ib);
    data_matrix = (delta_map{ib}).' * 100;   % N_r x N_sub, in percent

    col_names = cell(1, N_sub + 1);
    col_names{1} = 'range_m';
    for is = 1:N_sub
        col_names{is+1} = sprintf('alpha_%03d', is);
    end

    T = array2table([r_vec(:), data_matrix], 'VariableNames', col_names);
    fname = sprintf('fig1_mismatch_B%dMHz.csv', round(B/1e6));
    writetable(T, fname);
    fprintf('  Exported: %s (%d rows x %d cols)\n', ...
            fname, size(T,1), size(T,2));
end

T_summary = table(B_set(:)/1e6, ...
    cellfun(@(x) max(x(:))*100, delta_map), ...
    'VariableNames', {'Bandwidth_MHz', 'Max_Mismatch_Percent'});
writetable(T_summary, 'fig1_mismatch_summary.csv');
fprintf('  Exported: fig1_mismatch_summary.csv\n');

for ib = 1:N_B
    B = B_set(ib);
    T_alpha = table(alpha_map{ib}(:), 'VariableNames', {'alpha_k'});
    fname = sprintf('fig1_alpha_B%dMHz.csv', round(B/1e6));
    writetable(T_alpha, fname);
end
fprintf('  Exported: alpha_k reference files\n');

% =========================================================================
%% LOCAL FUNCTION
% =========================================================================
function Ry = build_Ry(alpha_k, omega_c, kappa_c, m_bar, W, p_ell, N0, L)
% BUILD_RY  Compressed covariance at frequency ratio alpha_k.
%
%   Ry = sum_l p_l d_l d_l^H + N0 W^H W
%   where d_l = W^H a_NF(alpha_k)

    N_RF = size(W, 2);
    Ry = N0 * (W' * W);

    for ell = 1:L
        phase_lin  = alpha_k * omega_c(ell) * m_bar;
        phase_quad = alpha_k * kappa_c(ell) * m_bar.^2;
        a_nf = exp(1j * phase_lin - 1j * phase_quad);
        d_ell = W' * a_nf;
        Ry = Ry + p_ell(ell) * (d_ell * d_ell');
    end
end
