% =========================================================================
% ctA2_ctA_figure.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-03 (CT-A2): THE CT-A FIGURE.
%
% Reads ctA2_sweep_summary.csv and renders it. Computes nothing: every
% number plotted is P-RUN, produced by ctA2_sweep.m. If a value on the
% figure is questioned, it is traceable to a row of that CSV.
%
% -------------------------------------------------------------------------
% DESIGN, locked at PF-3 and extended by the second-opinion consultation
% -------------------------------------------------------------------------
%   * ABSOLUTE plot, log y: sqrt(CRB_r) versus SNR plus TWO RMSE curves,
%     matched and narrowband-mismatched. Three curves. The bound does not
%     depend on the processor, so there is only one of it.
%   * 95 percent BOOTSTRAP ERROR BARS on both RMSE curves. This is the
%     honest fix for the OPEN-4 problem and costs no page space: a point
%     rendering below the bound whose interval straddles it reads as
%     agreement rather than as a mistake. At +10 dB the matched omega ratio
%     is 0.9917, so this is not hypothetical.
%   * OPEN MARKERS where THAT PROCESSOR's capture rate is below 0.99,
%     pre-specified in ctA2_sweep.m before the sweep ran. Per-processor, so
%     the mismatched curve opens one point earlier than matched -- which is
%     the visual form of the robustness result, not a blemish.
%   * The JOINT STATISTIC IS NOT PLOTTED. 0.80 col will not take a second
%     panel. It is exported at every point and carries the argument in the
%     prose, where it leads: it is invariant to the coordinate rotation
%     that makes either marginal look high or low.
%   * NO SMOOTHING. N_MC is never raised for cosmetic reasons.
%   * FULL Y RANGE, no clipping. The two threshold points sit about four
%     decades above the bound, which compresses the region where the
%     matched curve and the bound nearly coincide. Clipping them and
%     marking them out of range would recover that detail but reads as
%     concealing the breakdown. On a log axis, two curves lying on top of
%     one another across three decades of SNR-driven decrease IS the
%     "correct scale and SNR dependence" claim and needs no magnification.
%     Set CLIP = true below to render the alternative for comparison.
%
% -------------------------------------------------------------------------
% CLAIM DISCIPLINE (R3-1) -- applies to the caption as much as the prose
% -------------------------------------------------------------------------
%   PERMITTED : the bound has the correct scale and SNR dependence and is
%               not vacuous.
%   FORBIDDEN : attainment, efficiency, tightness.
% The measured matched joint gap is +0.043 dB at +10 dB, far better than
% R3-1's calibration anticipated. That makes the forbidden wording MORE
% tempting, not less. The table carries the point without it.
%
% Input : ctA2_sweep_summary.csv
% Output: ctA_fig.pdf   (vector, for \includegraphics)
%         ctA_fig.png   (300 dpi, for on-screen review)
%         ctA2_figure_console.txt
%
% MATLAB R2025b. 7-bit ASCII. Provenance class P-RUN (rendering only).
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA2_figure_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

CLIP = false;          % false = full range (locked). true = clipped variant.

fprintf('=====================================================================\n');
fprintf('  CT-A FIGURE -- rendering ctA2_sweep_summary.csv\n');
fprintf('=====================================================================\n\n');

% --- Locate input CSV relative to this script's own file location -------
% (T-13c fix: previously a bare readtable('ctA2_sweep_summary.csv') call,
% which required the caller's pwd to contain the file directly and broke
% when running the script from its own folder, matlab/ctA2/, since the
% CSV lives at csv/ctA2/. Resolving via mfilename('fullpath') makes the
% script correct regardless of the caller's pwd.)
script_dir = fileparts(mfilename('fullpath'));
csv_path = fullfile(script_dir, '..', '..', 'csv', 'ctA2', ...
                     'ctA2_sweep_summary.csv');
assert(exist(csv_path, 'file') == 2, ...
       'ctA2_sweep_summary.csv not found at %s', csv_path);
T = readtable(csv_path);
T.processor = string(T.processor);

Tm = sortrows(T(T.processor == "matched",    :), 'SNR_dB');
Tx = sortrows(T(T.processor == "mismatched", :), 'SNR_dB');
assert(height(Tm) == height(Tx), 'the two processors have different point counts');
assert(isequal(Tm.SNR_dB, Tx.SNR_dB), 'SNR grids differ between processors');
assert(max(abs(Tm.sqrt_CRB_r_m - Tx.sqrt_CRB_r_m)) == 0, ...
       'the bound must be identical for both processors');

x = Tm.SNR_dB;

%% ========================================================================
%  FIGURE
% =========================================================================
C_BND = [0 0 0];
C_MAT = [0.0000 0.4470 0.7410];
C_MIS = [0.8500 0.3250 0.0980];

fig = figure('Units','inches','Position',[1 1 3.5 2.5], ...
             'Color','w','PaperPositionMode','auto');
ax = axes(fig); hold(ax,'on'); box(ax,'on');
set(ax,'YScale','log','FontName','Times New Roman','FontSize',13.5, ...
       'LineWidth',0.6,'TickDir','in','XMinorTick','off');

% ---- Bound. Plotted FIRST so the RMSE curves sit above it. --------------
hB = plot(ax, x, Tm.sqrt_CRB_r_m, '-', 'Color', C_BND, 'LineWidth', 1.2);

% ---- RMSE curves --------------------------------------------------------
hM = loc_curve(ax, x, Tm, C_MAT, 'o');
hX = loc_curve(ax, x, Tx, C_MIS, 's');

xlabel(ax, 'SNR (dB)', 'FontName','Times New Roman','FontSize',13.5);
ylabel(ax, 'RMSE in range (m)', 'FontName','Times New Roman','FontSize',13.5);
xlim(ax, [min(x)-1.5, max(x)+1.5]);
xticks(ax, [-20 -15 -10 -5 0 5 10]);

if CLIP
    ylim(ax, [1e-3 1e0]);
    yticks(ax, 10.^(-3:0));
    fprintf('CLIPPED variant: points above 1e0 m are OUT OF RANGE and are\n');
    fprintf('not rendered. This is NOT the locked design.\n\n');
else
    ylim(ax, [1e-3 1e2]);
    yticks(ax, 10.^(-3:2));
end
grid(ax,'on'); set(ax,'GridAlpha',0.15,'MinorGridAlpha',0.07);

lg = legend(ax, [hB hM hX], ...
    {'$\sqrt{\mathrm{CRB}_r}$', 'MUSIC, matched', 'MUSIC, mismatched'}, ...
    'Interpreter','latex','Location','northeast','FontSize',10);
set(lg,'ItemTokenSize',[12 8],'Box','on','EdgeColor',[0 0 0]);

exportgraphics(fig, 'ctA_fig.pdf', 'ContentType','vector','BackgroundColor','white');
exportgraphics(fig, 'ctA_fig.png', 'Resolution',300,'BackgroundColor','white');

%% ========================================================================
%  TRACEABILITY AND CAPTION DATA
% =========================================================================
fprintf('--- Plotted values (all P-RUN, from ctA2_sweep_summary.csv) ------\n');
fprintf('  %6s %12s %12s %8s %12s %8s\n', 'SNR', 'sqrtCRB_r', 'RMSE_m', ...
        'cap_m', 'RMSE_x', 'cap_x');
for i = 1:height(Tm)
    fprintf('  %6.1f %12.5e %12.5e %8.4f %12.5e %8.4f\n', x(i), ...
        Tm.sqrt_CRB_r_m(i), Tm.RMSE_r_m(i), Tm.capture(i), ...
        Tx.RMSE_r_m(i), Tx.capture(i));
end

fprintf('\n--- Open-marker points (capture below 0.99) ----------------------\n');
loc_open(Tm, 'matched');
loc_open(Tx, 'mismatched');

fprintf('\n--- Numbers the caption needs ------------------------------------\n');
i20 = find(x == -20, 1);
fprintf('  At -20 dB: matched capture %.4f / gross %.4f;\n', ...
        Tm.capture(i20), Tm.gross_rate(i20));
fprintf('             mismatched capture %.4f / gross %.4f\n', ...
        Tx.capture(i20), Tx.gross_rate(i20));
fprintf('  N_MC per point: '); fprintf('%d ', Tm.N_MC); fprintf('\n');
fprintf('  Joint-gap half-width achieved, matched: ');
fprintf('%.3f ', Tm.joint_halfwidth_dB); fprintf('dB\n');

fprintf('\n--- Caption checklist, NOT a drafted caption ---------------------\n');
fprintf('  The caption is written in the prose session. It must state:\n');
fprintf('   1. all trials are included, gross and boundary outcomes among\n');
fprintf('      them; no conditional RMSE is plotted;\n');
fprintf('   2. open markers identify the threshold region, with the -20 dB\n');
fprintf('      capture and gross rates given;\n');
fprintf('   3. that the large separation there reflects global estimator\n');
fprintf('      breakdown and is NOT interpreted as looseness of the bound;\n');
fprintf('   4. one sentence on finite-sample scatter (PF-3).\n');
fprintf('  It must NOT contain: attainment, efficiency, tightness, or the\n');
fprintf('  phrase "bound-attainability check". Use "the bound has the\n');
fprintf('  correct scale and SNR dependence".\n');
fprintf('  Call the ordinate the COMPRESSED-DOMAIN CRB derived in the paper,\n');
fprintf('  not "the stochastic CRB".\n');

fprintf('\nWritten: ctA_fig.pdf, ctA_fig.png\n');
fprintf('=====================================================================\n');
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function h = loc_curve(ax, x, Tp, col, mk)
% One RMSE curve: a connecting line through every point, then filled
% markers with error bars where capture >= 0.99 and OPEN markers where it
% is below. The line is continuous across the transition because the curve
% is continuous; only the marker face changes.
y  = Tp.RMSE_r_m;
lo = y - Tp.RMSE_r_ci_lo;
hi = Tp.RMSE_r_ci_hi - y;

plot(ax, x, y, '-', 'Color', col, 'LineWidth', 1.0, 'HandleVisibility','off');

cl = Tp.open_marker == 0;
op = ~cl;

if any(cl)
    h = errorbar(ax, x(cl), y(cl), lo(cl), hi(cl), 'LineStyle','none', ...
        'Marker', mk, 'MarkerSize', 4, 'MarkerFaceColor', col, ...
        'Color', col, 'LineWidth', 0.8, 'CapSize', 2.5);
end
if any(op)
    hOp = errorbar(ax, x(op), y(op), lo(op), hi(op), 'LineStyle','none', ...
        'Marker', mk, 'MarkerSize', 4, 'MarkerFaceColor','w', ...
        'Color', col, 'LineWidth', 0.8, 'CapSize', 2.5);
    if ~any(cl); h = hOp; else; set(hOp,'HandleVisibility','off'); end
end
end

function loc_open(Tp, name)
op = find(Tp.open_marker == 1);
if isempty(op)
    fprintf('  %-11s none\n', name);  return;
end
for i = 1:numel(op)
    k = op(i);
    fprintf('  %-11s %6.1f dB  capture %.4f, gross %.4f, N_MC %d\n', ...
            name, Tp.SNR_dB(k), Tp.capture(k), Tp.gross_rate(k), Tp.N_MC(k));
end
end
