% =========================================================================
% ctA1_e3_validation.m
% =========================================================================
% GLOBECOM 2026 camera-ready revision, task T-02 (CT-A1), block E3:
% NOISE-FREE VALIDATION. Gates G-E1 through G-E8, spec v2 Section 10.
%
% G-E8 IS BLOCKING. No RMSE-versus-CRB number may be generated anywhere
% until it passes. This script generates none: every cell is noise-free.
%
% GATE ORDER (chosen so a stop costs the least work; approved 2026-08-06):
%   1  G-E4  conventions, signs, grid, F-A1 cross-check   [stop on fail]
%   2  G-E8  Slepian-Bangs FIM validation                 [BLOCKING, stop]
%   3  G-E7  geometric coefficient extraction             [stop on fail]
%   4  G-E2  analytic (g,H) vs central differences
%      G-E2b signed directional check on the norm-variation omission
%   5  G-E1  parameter and range accuracy, both families
%      G-E6  four-point terminal certificate
%   6  G-E3  deep grid-zoom reference
%   7  G-E5  angle spot-check, explicitly NON-load-bearing
%
% Depends on: wb_nf_gen_eigvecs.m, wb_nf_music_grad.m, wb_nf_music_est.m,
%             ctA1_locals.m.
%
% Requires MATLAB R2025b. Base MATLAB only. 7-bit ASCII.
% Runtime: order one to two minutes.
%
% Author:  R. V. Senyuva (Maltepe University)
% Date:    August 2026
% =========================================================================

clear; close all; clc;

diary_file = 'ctA1_e3_console.txt';
if exist(diary_file, 'file'); delete(diary_file); end
diary(diary_file); diary on;

fprintf('=====================================================================\n');
fprintf('  CT-A1 BLOCK E3 -- NOISE-FREE VALIDATION (G-E1 .. G-E8)\n');
fprintf('=====================================================================\n\n');

t_all = tic;
L     = ctA1_locals();
G     = struct();          % gate results

%% ========================================================================
%  SETUP
% =========================================================================
fc = 28e9;  c0 = 3e8;  lam_c = c0/fc;  d_ant = lam_c/2;
M  = 256;   N_RF = 16;  Delta_f = 120e3;  N_snap = 64;
p_true = 1;  SNR_ref_dB = 10;  N0_ref = p_true/10^(SNR_ref_dB/10);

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

rng(42, 'twister');                                   % FIRST random call
W = (1/sqrt(M))*exp(1j*2*pi*rand(M, N_RF));
[Gw, Tw] = L.whiten(W);

N_OMEGA = 1536;  N_KAPPA = 288;  K_COARSE = 8;  N_CAND = 200;
om_grid = linspace(-pi, pi, N_OMEGA).';  om_grid = om_grid(2:end-1);
ka_max  = c_chirp/0.5;   ka_min = c_chirp/200;
ka_grid = linspace(ka_min, ka_max, N_KAPPA).';
idx_c   = round(linspace(1, Ks, K_COARSE));
% Grid spacings are recovered from the SPAN, not from one adjacent
% difference. om_grid neighbours are O(pi), so differencing two of them
% loses about eps(pi) = 4.4e-16 absolute -- roughly 500 ulps of h_omega
% itself. Dividing the full span by (n-1) keeps the relative error at
% about 1e-16.
h_om    = (om_grid(end) - om_grid(1))/(numel(om_grid) - 1);
h_ka    = (ka_grid(end) - ka_grid(1))/(numel(ka_grid) - 1);
ml_om   = 2*pi/M;
ml_ka   = pi/max(mb2);

GRID = struct('om_grid', om_grid, 'ka_grid', ka_grid, ...
              'idx_c', idx_c, 'N_CAND', N_CAND);
OPT  = struct('s0', s0, 'q', q_scale, 'npar', 0, 'eta_true', []);

%% ========================================================================
%  G-E4 -- conventions, signs, grid, F-A1 cross-check
% =========================================================================
fprintf('--- G-E4: conventions, signs, grid -------------------------------\n');
% Range partials: defined BEFORE the try block, because the F-A1 block
% below needs them whether or not an assertion fails.
g_om_b = 2*r_b*cot(theta_b)/(-q_scale*sin(theta_b));
g_ka_b = -r_b/kappa_b;

ok4 = true;
try
    assert(c0 == 3e8, 'c0 must be 3e8, not 299792458');
    assert(abs(lam_c - 0.0107142857142857) < 1e-16, 'lam_c');
    assert(abs(q_scale - pi) < 1e-14, 'q = pi');
    assert(abs(s0 - 8.414980322115517e-03) < 1e-17, 's0');
    assert(abs(c_chirp - 3.4768671620385386e-03) < 1e-18, 'c_chirp');
    assert(abs(omega_b - 2.406599594825865) < 1e-14, 'omega_0');
    assert(abs(kappa_b - 6.953734324077077e-04) < 1e-18, 'kappa_0');
    assert(abs(max(mb2) - 16256.25) < 1e-9, 'max(mb2)');
    assert(abs(sum(m_bar)) < 1e-9 && abs(sum(m_bar.^3)) < 1e-6, 'centring');
    assert(loc_rel(ml_om, 2.454369260617026e-02) < 1e-13, 'mainlobe_omega');
    assert(loc_rel(ml_ka, 1.932544500478150e-04) < 1e-13, 'mainlobe_kappa');
    assert(loc_rel(h_om,  4.093280330410154e-03) < 1e-12, 'h_omega');
    assert(loc_rel(h_ka,  2.416846685807277e-05) < 1e-12, 'h_kappa');
    assert(numel(om_grid) == 1534 && numel(ka_grid) == 288, 'grid sizes');
    assert(h_om/ml_om > 1/6.1 && h_om/ml_om < 1/5.9, 'omega cells per mainlobe');
    assert(h_ka/ml_ka > 1/8.1 && h_ka/ml_ka < 1/7.9, 'kappa cells per mainlobe');
    assert(abs(ka_min - 1.738433581019269e-05) < 1e-19, 'ka_min');
    assert(abs(ka_max - 6.953734324077077e-03) < 1e-18, 'ka_max');
    assert(Ks == 64, 'K_s');
    assert(abs(mean((al_ES-1).^2) - 1.753195982142857e-05) < 1e-15, ...
           'al_ES mean(delta^2)');
    assert(isequal(idx_c(:).', [1 10 19 28 37 46 55 64]), 'idx_c');
    assert(all(idx_c(1:4) + idx_c(8:-1:5) == 65), 'idx_c symmetry');
    assert(norm(Tw*Gw*Tw' - eye(N_RF), 'fro') < 1e-10, 'whitening identity');

    % 9.4 item 4: steering norm
    a_t = exp(1j*al_ES(1)*omega_b*m_bar - 1j*al_ES(1)*kappa_b*mb2);
    assert(abs(real(a_t'*a_t) - M) < 1e-8, '||a_k||^2 must be M');

    % Range-derivative signs, BOTH negative
    assert(abs(g_om_b + 5.901590894117862) < 1e-9, 'dr/domega value');
    assert(abs(g_ka_b + 7190.38112038256)  < 1e-6, 'dr/dkappa value');
    assert(g_om_b < 0 && g_ka_b < 0, 'BOTH range partials must be negative');

    % 9.4 item 2: no sample-mean removal. Structural check -- with a
    % deterministic unit-modulus row, Rhat must equal p*b*b' exactly.
    b_t  = L.bvec(W, Tw, al_ES, m_bar, mb2, omega_b, kappa_b);
    s_t  = exp(1j*2*pi*(0:N_snap-1)/N_snap);
    Y_t  = sqrt(p_true)*b_t(:,1)*s_t;
    Rh_t = (Y_t*Y_t')/N_snap;
    assert(norm(Rh_t - p_true*(b_t(:,1)*b_t(:,1)'), 'fro') < 1e-10, ...
           'mean removal detected in Rhat');

    fprintf('  Section 2 and 9.4 assertions: PASS\n');
catch ME
    ok4 = false;
    fprintf('  ASSERTION FAILED: %s\n', ME.message);
end

% F-A1 cross-check: in-script K_s=64 range variance = 8 x Ledger A-25^2
A25   = 4.87771815003594e-04;
J_b   = L.fim_wb(omega_b, kappa_b, p_true, N0_ref, al_ES, 1, 1, ...
                 m_bar, W, N_snap, 0);
Vr_b  = L.Vr_full(J_b, g_om_b, g_ka_b, q_scale, kappa_b, p_true, N0_ref);
d_FA1 = 10*log10(Vr_b/(8*A25^2));
fprintf('  sqrt(V_r) at K_s=64      = %.6e m   (P-CALC ref 1.379627e-03)\n', ...
        sqrt(Vr_b));
fprintf('  F-A1 cross-check         = %+.5f dB  (must be within 0.01)\n', d_FA1);
ok4 = ok4 && (abs(d_FA1) <= 0.01);

Cb    = L.Cinv_raw(J_b, diag([q_scale, kappa_b, p_true, N0_ref]));
fprintf('  sigma_omega = %.6e   sigma_kappa = %.6e  (P-CALC refs\n', ...
        sqrt(Cb(1,1)), sqrt(Cb(2,2)));
fprintf('                                                1.092156e-05, 1.916140e-07)\n');

G.E4 = ok4;
fprintf('  G-E4: %s\n\n', loc_vs(ok4));
if ~ok4
    fprintf('  BRANCH: a convention assertion failed. STOP.\n');
    diary off; return;
end

%% ========================================================================
%  G-E8 -- Slepian-Bangs FIM validation (BLOCKING)
% =========================================================================
fprintf('--- G-E8: Slepian-Bangs FIM validation [BLOCKING] ----------------\n');
fprintf('  Phi(eta) = N_snap sum_k [ logdet R_k(eta) + tr(R_k(eta)^-1 R0_k) ]\n');
fprintf('  differenced in SCALED coordinates x, eta = eta_0 + Dp*x, so the\n');
fprintf('  finite-difference Hessian is directly comparable to Dp'' J Dp.\n\n');

eta0_4 = [omega_b; kappa_b; p_true; N0_ref];
Dp     = diag([q_scale, kappa_b, p_true, N0_ref]);
Ju     = Dp' * ((J_b + J_b')/2) * Dp;
WtW    = W'*W;
R0     = loc_R_of_eta(eta0_4, al_ES, m_bar, mb2, W, WtW);

% Ladder sized from the round-off floor, not by habit. |Phi| ~ 6.6e4 while
% ||Ju||_F ~ 1e11, so the second difference sits about fourteen orders above
% round-off and the floor is near 4 eps |Phi| / (t^2 ||Ju||_F) = 5.9e-22/t^2.
% That does not bite until t ~ 4e-7. A ladder that stops at 1e-4 never
% leaves the truncation branch and cannot reach the gate.
tlad  = [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7];
nL    = numel(tlad);
relF  = zeros(1,nL);
sclB  = zeros(1,nL);
gnorm = zeros(1,nL);
Hall  = zeros(4,4,nL);
fprintf('  %10s %16s %14s %14s\n', 't', 'rel Frobenius', 'trace ratio', '||grad psi||');
for it = 1:nL
    [Hfd, gfd] = loc_fd_hess(@(x) loc_psi(x, eta0_4, Dp, R0, al_ES, ...
                                          m_bar, mb2, W, WtW, N_snap), ...
                             4, tlad(it));
    Hall(:,:,it) = Hfd;
    relF(it)  = norm(Hfd - Ju, 'fro')/norm(Ju, 'fro');
    sclB(it)  = trace(Hfd)/trace(Ju);
    gnorm(it) = norm(gfd)/norm(Ju, 'fro');
    fprintf('  %10.1e %16.4e %14.8f %14.3e\n', ...
            tlad(it), relF(it), sclB(it), gnorm(it));
end
[relF_best, ib] = min(relF);

% Discriminator. Truncation error falls as t^2; a STRUCTURAL error in the
% FIM is t-independent and would leave a plateau. The fitted exponent over
% the falling branch separates the two without any threshold argument.
msk = (tlad <= 1e-3) & (tlad >= tlad(ib));
if nnz(msk) >= 3
    xs = log10(tlad(msk)).';  ys = log10(relF(msk)).';
    pv = [xs, ones(size(xs))] \ ys;
    fprintf('\n  fitted exponent of relF vs t on the falling branch = %.4f\n', pv(1));
    fprintf('  (2.0 = pure truncation; a flat branch would mean the FIM\n');
    fprintf('   itself is wrong, since a structural error is t-independent)\n');
end

% Richardson extrapolation on adjacent rungs, corroboration only. For a
% t^2-accurate stencil and ratio rho, H = (rho^2 H(t/rho) - H(t))/(rho^2-1).
relR = nan(1,nL);
for it = 1:nL-1
    rho = tlad(it)/tlad(it+1);
    HR  = (rho^2*Hall(:,:,it+1) - Hall(:,:,it))/(rho^2 - 1);
    relR(it) = norm(HR - Ju, 'fro')/norm(Ju, 'fro');
end
[relR_best, ir] = min(relR);
fprintf('  best Richardson-extrapolated rel Frobenius = %.4e (pair t = %.0e/%.0e)\n', ...
        relR_best, tlad(ir), tlad(ir+1));

fprintf('\n  best rel Frobenius = %.4e at t = %.1e   (gate: < 1e-6)\n', ...
        relF_best, tlad(ib));
fprintf('  uniform scale factor at that t = %.8f = %+.4f dB\n', ...
        sclB(ib), 10*log10(sclB(ib)));
fprintf('  [a real-vs-complex Slepian-Bangs error would read exactly\n');
fprintf('   0.50000000 or 2.00000000 here, i.e. -3.0103 or +3.0103 dB]\n');
% Written HERE, before the pass check, so the ladder survives a G-E8 stop --
% it is the first thing needed to diagnose one.
Ts = table(tlad.', relF.', sclB.', gnorm.', relR.', ...
           'VariableNames', {'t','rel_frobenius','trace_ratio','grad_norm', ...
                             'rel_richardson'});
writetable(Ts, 'ctA1_e3_ge8_ladder.csv');

G.E8 = (relF_best < 1e-6);
fprintf('  G-E8: %s\n\n', loc_vs(G.E8));
if ~G.E8
    fprintf('  BRANCH (spec 10): G-E8 failed. The BOUND is wrong, not the\n');
    fprintf('  estimator. STOP. Do not proceed to E4 and do not generate any\n');
    fprintf('  RMSE-versus-CRB number.\n');
    diary off; return;
end

%% ========================================================================
%  G-E7 -- geometric coefficient extraction
% =========================================================================
fprintf('--- G-E7: geometric coefficient extraction -----------------------\n');
fprintf('  Exact spherical wave vs the second-order model coefficients.\n');
fprintf('  Raw phases are NOT compared: the model truncates at second order\n');
fprintf('  by design and the third-order term is 1.183 rad at r = 5 m.\n');
fprintf('  r_m - r is evaluated in the CANCELLATION-FREE form\n');
fprintf('    (-2 r m d cos th + (m d)^2) / (r_m + r),\n');
fprintf('  algebraically identical to the direct subtraction but without\n');
fprintf('  differencing two numbers of order r. At r = 100 m the direct\n');
fprintf('  form loses six digits before the second difference begins.\n');

r_e7  = [1 2 3 5 8 12 20 30 50 75 100];
th_e7 = [25 40 60]*pi/180;
k_e7  = [1, 32, 64];
hlad  = logspace(0, -3, 12);   % 12 log-even rungs, 1 down to 1e-3 elements
nH    = numel(hlad);
e1_h  = zeros(1,nH);  e2_h = zeros(1,nH);
e7_max1 = 0;  e7_max2 = 0;  worst7 = '';
for ith = 1:numel(th_e7)
    for ir = 1:numel(r_e7)
        for ik = 1:numel(k_e7)
            al = al_ES(k_e7(ik));
            th = th_e7(ith);  rr = r_e7(ir);
            c1_ref =  al*q_scale*cos(th);
            c2_ref = -al*s0*sin(th)^2/rr;
            [e1, e2, v1, v2] = loc_coeff_err(rr, th, al, d_ant, lam_c, ...
                                             c1_ref, c2_ref, hlad);
            e1_h = max(e1_h, v1);  e2_h = max(e2_h, v2);
            e7_max1 = max(e7_max1, e1);
            if e2 > e7_max2
                e7_max2 = e2;
                worst7  = sprintf('theta=%g deg, r=%g m, k=%d', ...
                                  th*180/pi, rr, k_e7(ik));
            end
        end
    end
end

fprintf('\n  worst-case relative error over all configurations, per step:\n');
fprintf('  %10s %18s %18s\n', 'h [elem]', 'first order', 'second order');
for ih = 1:nH
    fprintf('  %10.0e %18.3e %18.3e\n', hlad(ih), e1_h(ih), e2_h(ih));
end
fprintf('\n  best over the ladder, per configuration then worst over all:\n');
fprintf('  max relative error, first-order coefficient  = %.3e\n', e7_max1);
fprintf('  max relative error, second-order coefficient = %.3e\n', e7_max2);
fprintf('  worst second-order configuration: %s\n', worst7);
fprintf('  [a genuine convention error -- wrong sign, misplaced alpha,\n');
fprintf('   degrees for radians -- is O(1) or larger and h-INDEPENDENT.\n');
fprintf('   A V-shaped column above is numerical differentiation.]\n');
G.E7 = (e7_max1 < 1e-9) && (e7_max2 < 1e-9);
fprintf('  G-E7: %s\n\n', loc_vs(G.E7));
if ~G.E7
    fprintf('  BRANCH (spec 10): a convention error upstream of everything.\n');
    fprintf('  STOP.\n');
    diary off; return;
end

%% ========================================================================
%  TRUTH TABLE -- families (a), (b) and the G-E5 angle set
% =========================================================================
% Family (b) reading, flagged for the record: the five fractional offsets
% are applied relative to the GRID, i.e. the truth is placed at
% (nearest node) + off*h in both coordinates. The resulting distance to the
% nearest node is min(off, 1-off) = {0.137, 0.371, 0.499, 0.382, 0.117},
% which spans the range and includes the adversarial half-cell case. The
% alternative reading -- displacing from the base truth by off*h -- gives
% offsets that depend on the base's own 0.053-cell alignment and is less
% controlled. Object if the other reading was intended.
R_SWEEP  = [1 2 3 5 8 12 20 30 50 75 100];
OFFS     = [0.137, 0.371, 0.499, 0.618, 0.883];
TH_SPOT  = [25 40 60]*pi/180;

nm = {};  fam = {};  TH = [];  OM = [];  KA = [];  RR = [];
for ii = 1:numel(R_SWEEP)
    rr = R_SWEEP(ii);
    nm{end+1}  = sprintf('sweep r=%g', rr);        %#ok<SAGROW>
    fam{end+1} = 'sweep';                          %#ok<SAGROW>
    TH(end+1) = theta_b;                           %#ok<SAGROW>
    OM(end+1) = q_scale*cos(theta_b);              %#ok<SAGROW>
    KA(end+1) = s0*sin(theta_b)^2/rr;              %#ok<SAGROW>
    RR(end+1) = rr;                                %#ok<SAGROW>
end
[~, i0b] = min(abs(om_grid - omega_b));
[~, j0b] = min(abs(ka_grid - kappa_b));
for ii = 1:numel(OFFS)
    om_t = om_grid(i0b) + OFFS(ii)*h_om;
    ka_t = ka_grid(j0b) + OFFS(ii)*h_ka;
    th_t = acos(om_t/q_scale);
    nm{end+1}  = sprintf('offgrid %.3f', OFFS(ii));  %#ok<SAGROW>
    fam{end+1} = 'offgrid';                          %#ok<SAGROW>
    TH(end+1) = th_t;                                %#ok<SAGROW>
    OM(end+1) = om_t;                                %#ok<SAGROW>
    KA(end+1) = ka_t;                                %#ok<SAGROW>
    RR(end+1) = s0*sin(th_t)^2/ka_t;                 %#ok<SAGROW>
end
for ii = 1:numel(TH_SPOT)
    th_t = TH_SPOT(ii);
    nm{end+1}  = sprintf('angle %g deg', th_t*180/pi); %#ok<SAGROW>
    fam{end+1} = 'angle';                              %#ok<SAGROW>
    TH(end+1) = th_t;                                  %#ok<SAGROW>
    OM(end+1) = q_scale*cos(th_t);                     %#ok<SAGROW>
    KA(end+1) = s0*sin(th_t)^2/5;                      %#ok<SAGROW>
    RR(end+1) = 5;                                     %#ok<SAGROW>
end
nT = numel(nm);
assert(all(KA >= ka_min & KA <= ka_max), 'a truth kappa falls outside the box');

% Noise-free eigenvectors, one "trial" per truth. Trials are independent,
% so all truths share one coarse manifold build.
Ustack = zeros(N_RF, Ks, nT);
for it = 1:nT
    bt = L.bvec(W, Tw, al_ES, m_bar, mb2, OM(it), KA(it));
    Ustack(:,:,it) = wb_nf_gen_eigvecs(bt, p_true, 0, N_snap);
end

% Per-truth CRB scales, recomputed in-script at the reference SNR (P-RUN).
SIG_OM = zeros(nT,1);  SIG_KA = zeros(nT,1);
for it = 1:nT
    Jt = L.fim_wb(OM(it), KA(it), p_true, N0_ref, al_ES, 1, 1, ...
                  m_bar, W, N_snap, 0);
    Ct = L.Cinv_raw(Jt, diag([q_scale, KA(it), p_true, N0_ref]));
    SIG_OM(it) = sqrt(Ct(1,1));
    SIG_KA(it) = sqrt(Ct(2,2));
end

%% ========================================================================
%  G-E2 / G-E2b -- derivatives
% =========================================================================
fprintf('--- G-E2: analytic (g,H) vs central differences -------------------\n');
fprintf('  The analytic GRADIENT is exact everywhere. The analytic HESSIAN\n');
fprintf('  is the GAUSS-NEWTON Hessian, which equals the exact Hessian of\n');
fprintf('  Chat only where the residual vanishes (spec 6.4). Comparing GN\n');
fprintf('  against a central-difference exact Hessian AWAY from the minimum\n');
fprintf('  tests an identity that does not hold. The two are therefore\n');
fprintf('  checked at different points: g at displaced points where it is\n');
fprintf('  nonzero, H at the truth where the GN identity is exact.\n\n');

Ub    = Ustack(:,:,4);                 % sweep r = 5 m, noise-free
Dvv   = [ml_om; ml_ka];
offs2 = [0.10, 0.30];
tl2   = [3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5];

% --- gradient, at displaced points ------------------------------------
e2g = 0;  gn_gap = zeros(size(offs2));  res_c = zeros(size(offs2));
for io = 1:numel(offs2)
    ev = [OM(4) + offs2(io)*ml_om; KA(4) + offs2(io)*ml_ka];
    [ga, Ha, Ca] = wb_nf_music_grad(Ub, W, Tw, al_ES, m_bar, ev(1), ev(2));
    cf = @(x) loc_cost_at(Ub, W, Tw, al_ES, m_bar, mb2, ...
                          ev(1)+ml_om*x(1), ev(2)+ml_ka*x(2));
    bg = Inf;  bh = Inf;
    for it = 1:numel(tl2)
        [Hs_fd, gs_fd] = loc_fd_hess(cf, 2, tl2(it));
        bg = min(bg, norm(gs_fd - Dvv.*ga)/norm(Dvv.*ga));
        bh = min(bh, norm(Hs_fd - (Dvv*Dvv.').*Ha, 'fro') / ...
                     norm((Dvv*Dvv.').*Ha, 'fro'));
    end
    gn_gap(io) = bh;  res_c(io) = Ca;
    fprintf('  offset %.2f ml: rel err g = %.3e | GN-vs-exact H gap = %.3e', ...
            offs2(io), bg, bh);
    fprintf(', residual Chat = %.3e\n', Ca);
    e2g = max(e2g, bg);
end
fprintf('  GN gap ratio over a 3x offset = %.2f, residual ratio = %.2f.\n', ...
        gn_gap(2)/gn_gap(1), res_c(2)/res_c(1));
fprintf('  The gap tracks the residual, which is exactly the term Gauss-\n');
fprintf('  Newton drops. It is not an error in the analytic Hessian.\n');

% --- Hessian, at the truth, against TWO independent references --------
[~, Ha0] = wb_nf_music_grad(Ub, W, Tw, al_ES, m_bar, OM(4), KA(4));
cf0 = @(x) loc_cost_at(Ub, W, Tw, al_ES, m_bar, mb2, ...
                       OM(4)+ml_om*x(1), KA(4)+ml_ka*x(2));
e2h = Inf;
for it = 1:numel(tl2)
    Hs_fd = loc_fd_hess(cf0, 2, tl2(it));
    e2h = min(e2h, norm(Hs_fd - (Dvv*Dvv.').*Ha0, 'fro') / ...
                   norm((Dvv*Dvv.').*Ha0, 'fro'));
end
Hpop = L.hessian(W, Tw, al_ES, m_bar, mb2, OM(4), KA(4));
e2p  = norm(Ha0 - Hpop, 'fro')/norm(Hpop, 'fro');
fprintf('\n  at the truth:  H vs central differences   = %.3e\n', e2h);
fprintf('                 H vs Stage D loc_hessian  = %.3e\n', e2p);
G.E2 = (e2g < 1e-6) && (e2h < 1e-6) && (e2p < 1e-6);
fprintf('  G-E2: %s\n\n', loc_vs(G.E2));

fprintf('--- G-E2b: norm-variation omission, formula and direction ---------\n');
fprintf('  NOTE. The spec 10 wording ("terminal displacement between\n');
fprintf('  projected and unprojected variants") is DEGENERATE under the E3\n');
fprintf('  construction: the omission term carries a factor chat_k, which is\n');
fprintf('  exactly zero at a noise-free solution, so both variants converge\n');
fprintf('  to the same point and the displacement is not defined. The test\n');
fprintf('  is therefore run in two parts.\n\n');

% --- (i) Direct test of the spec 6.3 formula, noise-free, at displaced
%     points where chat_k > 0. This tests the formula AND its sign, which
%     is the disputed item, rather than a downstream consequence of it.
fprintf('  (i) formula test at displaced points, noise-free:\n');
e2b_rel = 0;  e2b_sgn = zeros(numel(offs2),1);
for io = 1:numel(offs2)
    ev = [OM(4) + offs2(io)*ml_om; KA(4) + offs2(io)*ml_ka];
    gt = wb_nf_music_grad(Ub, W, Tw, al_ES, m_bar, ev(1), ev(2), ...
                          struct('tangent', true));
    gn = wb_nf_music_grad(Ub, W, Tw, al_ES, m_bar, ev(1), ev(2), ...
                          struct('tangent', false));
    dp = loc_omission_pred(Ub, W, Tw, al_ES, m_bar, mb2, ev(1), ev(2), Dvv);
    dm = gn - gt;
    rel = norm(dm - dp)/norm(dp);
    e2b_rel = max(e2b_rel, rel);
    e2b_sgn(io) = sign(dm.'*dp);
    fprintf('      offset %.2f ml: ||(g_naive - g_tan) - (+pred)||/||pred|| = %.3e\n', ...
            offs2(io), rel);
end
if e2b_rel < 1e-6 && all(e2b_sgn > 0)
    fprintf('      => spec 6.3''s PRINTED formula sign (+) is CONFIRMED.\n');
else
    fprintf('      => printed formula sign NOT confirmed; check the minus.\n');
end

% --- (ii) Terminal displacement, which requires chat_k > 0, i.e. noise.
%     One realisation per truth at the reference SNR. This produces no
%     RMSE and no CRB comparison; it is a direction measurement only.
%
%     Run at TWO stopping tolerances. The measured displacement is the
%     difference of two separately terminated solves, so anything the
%     stopping rule leaves on the table enters it twice. Tightening
%     tol_dec by four orders separates a real second-order effect (which
%     does not move) from stopping-rule residue (which collapses).
fprintf('\n  (ii) terminal displacement, one 10 dB realisation per truth:\n');
stn = RandStream('mt19937ar', 'Seed', 20260810);
Unz = zeros(N_RF, Ks, nT);
for it = 1:nT
    bt = L.bvec(W, Tw, al_ES, m_bar, mb2, OM(it), KA(it));
    Unz(:,:,it) = wb_nf_gen_eigvecs(bt, p_true, N0_ref, N_snap, stn);
end
OPTt = OPT;  OPTt.tangent = true;
OPTn = OPT;  OPTn.tangent = false;

OPTtT = OPTt;  OPTtT.tol_dec = 1e-16;  OPTtT.tol_ml = 1e-14;  OPTtT.maxit = 100;
OPTnT = OPTn;  OPTnT.tol_dec = 1e-16;  OPTnT.tol_ml = 1e-14;  OPTnT.maxit = 100;

eta_T  = wb_nf_music_est(Unz, W, Tw, al_ES, m_bar, GRID, OPTt);
eta_N  = wb_nf_music_est(Unz, W, Tw, al_ES, m_bar, GRID, OPTn);
eta_T2 = wb_nf_music_est(Unz, W, Tw, al_ES, m_bar, GRID, OPTtT);
eta_N2 = wb_nf_music_est(Unz, W, Tw, al_ES, m_bar, GRID, OPTnT);

M1 = loc_e2b_metrics(eta_T,  eta_N,  Unz, W, Tw, al_ES, m_bar, mb2, Dvv);
M2 = loc_e2b_metrics(eta_T2, eta_N2, Unz, W, Tw, al_ES, m_bar, mb2, Dvv);
cosv = M1.cosv;  dmag = M1.dmag;  cosp = M1.cosp;  magr = M1.magr;
cosp2 = M2.cosp; magr2 = M2.magr;

fprintf('      default tol_dec = 2e-12 : cos_pred median %+.4f  min %+.4f\n', ...
        median(cosp, 'omitnan'), min(cosp));
fprintf('      tight   tol_dec = 1e-16 : cos_pred median %+.4f  min %+.4f\n', ...
        median(cosp2, 'omitnan'), min(cosp2));

% --- Mechanism diagnostics (CG Sol, 2026-08-06) ----------------------
% (a) cancellation index rho = ||sum_k chat_k grad_s ln n_k|| /
%                              sum_k chat_k ||grad_s ln n_k||.
%     A uniquely small value means the per-subcarrier contributions to
%     delta cancel, leaving a near-null effect whose direction is then
%     set by terms the first-order model omits.
% (b) refined prediction p_ref = -J_N^{-1} delta_s, with J_N the LOCAL
%     JACOBIAN OF THE NAIVE GRADIENT obtained by central differences.
%     This carries both the residual curvature that Gauss-Newton drops
%     and the J_delta term, without deriving either analytically.
fprintf('      mechanism diagnostics: rho = cancellation index,\n');
fprintf('      p_ref = -J_N^-1 delta_s with J_N differenced numerically\n');
fprintf('      %-16s %8s %10s %10s %10s\n', 'truth', 'rho', 'cos(p)', ...
        'cos(p_ref)', 'ratio_ref');
for it = 1:nT
    if M2.cosp(it) < 0.99 || M2.rho(it) < 0.5
        fprintf('      %-16s %8.4f %10.4f %10.4f %10.4f\n', nm{it}, ...
                M2.rho(it), M2.cosp(it), M2.cosr(it), M2.magrr(it));
    end
end
fprintf('      rho: median %.4f   min %.4f (%s)\n', median(M2.rho), ...
        min(M2.rho), nm{find(M2.rho == min(M2.rho), 1)});
fprintf('      cos(p_ref): median %+.4f   min %+.4f\n', ...
        median(M2.cosr, 'omitnan'), min(M2.cosr));

fprintf('      |displacement| in mainlobes: median %.3e   max %.3e\n', ...
        median(dmag), max(dmag));
fprintf('      signed cosine with grad sum_k ||b_k||^2: median %+.4f, ', ...
        median(cosv, 'omitnan'));
fprintf('range [%+.4f, %+.4f]\n', min(cosv), max(cosv));
fprintf('      magnitude ratio vs prediction: median %.4f (default), ', ...
        median(magr, 'omitnan'));
fprintf('%.4f (tight)\n', median(magr2, 'omitnan'));

% =====================================================================
%  G-E2b PASS CRITERION (revised per the CG Sol consultation, 2026-08-06)
%  The spec 10 wording -- "Aligns with grad sum_k ||b_k||^2" -- is
%  empirically false and is superseded. The theorem concerns
%  RESIDUAL-WEIGHTED PROJECTED LOG-ENERGY, not total projected energy:
%  grad sum_k ||b_k||^2 carries different weights and H^{-1} rotates the
%  displacement, so that cosine is corroboration, not the claim.
%
%   Gate A  algebraic identity g_naive - g_tangent = +(2/K_s) sum chat_k
%           grad ln||b_k||, to the derivative-check tolerance.
%   Gate B  invariant sign of the fixed-point work: delta_s' d_s <= 0.
%           Coordinate-free, follows from d = -H^{-1} delta with H PSD.
%   Gate C  quantitative first-order response with a NULL-EFFECT branch:
%           |d_s - p_s| <= tau_abs + tau_rel |p_s|. Pure cosine and
%           magnitude-ratio tests are ill-conditioned when delta nearly
%           cancels across subcarriers, which is a property of the
%           configuration and not a defect.
% =====================================================================
TAU_ABS = 1e-4;      % mainlobe widths; conservative validation threshold
TAU_REL = 0.10;

gA = (e2b_rel < 1e-6);
gB = all(M2.work(~isnan(M2.work)) <= 1e-12);
gC = all(M2.resid(~isnan(M2.resid)) <= TAU_ABS + TAU_REL*M2.pmag(~isnan(M2.resid)));

fprintf('\n      Gate A  identity          : %.3e  (< 1e-6)          %s\n', ...
        e2b_rel, loc_vs(gA));
fprintf('      Gate B  work delta_s''d_s  : max %+.3e  (<= 0)      %s\n', ...
        max(M2.work), loc_vs(gB));
fprintf('      Gate C  |d_s - p_s|        : max %.3e vs tau %.3e  %s\n', ...
        max(M2.resid), TAU_ABS + TAU_REL*max(M2.pmag), loc_vs(gC));
if median(cosv, 'omitnan') < 0
    fprintf('      READING: displacement is toward DECREASING residual-\n');
    fprintf('      weighted projected log-energy. Spec 6.3''s printed (+)\n');
    fprintf('      identity stands; its prose direction ("toward higher")\n');
    fprintf('      and G-E2b''s "Aligns with" wording are both superseded.\n');
else
    fprintf('      READING: aligned, toward HIGHER projected energy.\n');
end

G.E2b = gA && gB && gC;
fprintf('  G-E2b: %s\n\n', loc_vs(G.E2b));

%% ========================================================================
%  G-E1 / G-E6 -- accuracy and terminal certificate
% =========================================================================
fprintf('--- G-E1 / G-E6: accuracy and terminal certificate ----------------\n');
[eta_hat, info] = wb_nf_music_est(Ustack, W, Tw, al_ES, m_bar, GRID, OPTt);

dOM = (eta_hat(:,1) - OM(:))./SIG_OM;
dKA = (eta_hat(:,2) - KA(:))./SIG_KA;
dRR = abs(info.r_hat./RR(:) - 1);

CAPT = false(nT,1);  RANKV = nan(nT,1);
for it = 1:nT
    [~, i0] = min(abs(om_grid - OM(it)));
    [~, j0] = min(abs(ka_grid - KA(it)));
    hit = (abs(info.cand_iom(:,it) - i0) <= 3) & ...
          (abs(info.cand_ika(:,it) - j0) <= 3);
    CAPT(it) = any(hit);
    if CAPT(it); RANKV(it) = find(hit, 1, 'first'); end
end

fprintf('  %-16s %-8s %12s %12s %12s %6s %5s %5s %5s\n', ...
        'truth', 'family', 'd_om/sig', 'd_ka/sig', '|dr/r|', 'iters', ...
        'vrd', 'cert', 'capt');
for it = 1:nT
    fprintf('  %-16s %-8s %12.3e %12.3e %12.3e %6d %5s %5d %5d\n', ...
            nm{it}, fam{it}, dOM(it), dKA(it), dRR(it), info.n_iter(it), ...
            info.verdict{it}, info.cert_pass(it), CAPT(it));
end

isM = ~strcmp(fam, 'angle').';                 % G-E1 over families (a),(b)
G.E1 = all(abs(dOM(isM)) <= 1e-3) && all(abs(dKA(isM)) <= 1e-3) && ...
       all(dRR(isM) <= 1e-6);
G.E6 = all(info.cert_pass);
G.E5 = all(abs(dOM(~isM)) <= 1e-3) && all(abs(dKA(~isM)) <= 1e-3) && ...
       all(dRR(~isM) <= 1e-6);
fprintf('\n  worst over families (a),(b): |d_om| = %.3e sigma, ', ...
        max(abs(dOM(isM))));
fprintf('|d_ka| = %.3e sigma, |dr/r| = %.3e\n', ...
        max(abs(dKA(isM))), max(dRR(isM)));
fprintf('  capture: %d/%d   max RANK %g   iterations: min %d max %d\n', ...
        sum(CAPT), nT, max(RANKV), min(info.n_iter), max(info.n_iter));
fprintf('  G-E1: %s     G-E6: %s\n\n', loc_vs(G.E1), loc_vs(G.E6));

%% ========================================================================
%  G-E3 -- deep grid-zoom reference
% =========================================================================
fprintf('--- G-E3: deep grid-zoom reference --------------------------------\n');
fprintf('  10 levels, 11x11 spanning +/-1 current cell, cell/5 per level.\n');
dz_om = zeros(nT,1);  dz_ka = zeros(nT,1);
for it = 1:nT
    ez = loc_zoom(Ustack(:,:,it), W, Tw, al_ES, m_bar, mb2, ...
                  eta_hat(it,1), eta_hat(it,2), h_om, h_ka, 10);
    dz_om(it) = (eta_hat(it,1) - ez(1))/SIG_OM(it);
    dz_ka(it) = (eta_hat(it,2) - ez(2))/SIG_KA(it);
end
fprintf('  estimator vs zoom reference: max |d_om| = %.3e sigma, ', ...
        max(abs(dz_om)));
fprintf('max |d_ka| = %.3e sigma\n', max(abs(dz_ka)));
G.E3 = max(max(abs(dz_om)), max(abs(dz_ka))) <= 1e-2;
fprintf('  G-E3: %s\n\n', loc_vs(G.E3));

%% ========================================================================
%  G-E5 -- angle spot-check (NON-LOAD-BEARING)
% =========================================================================
fprintf('--- G-E5: angle spot-check ----------------------------------------\n');
fprintf('  NON-LOAD-BEARING. Tests for angle-dependent sign errors only.\n');
fprintf('  Carries NO licence to run Monte Carlo or claim anything at\n');
fprintf('  25 or 60 deg. S0-C ran no angle sweep.\n');
for it = find(~isM).'
    fprintf('  %-16s d_om = %+.3e sigma   d_ka = %+.3e sigma   |dr/r| = %.3e\n', ...
            nm{it}, dOM(it), dKA(it), dRR(it));
end
fprintf('  G-E5: %s\n\n', loc_vs(G.E5));

%% ========================================================================
%  SUMMARY
% =========================================================================
fprintf('=====================================================================\n');
gn = {'E1','E2','E2b','E3','E4','E5','E6','E7','E8'};
allp = true;
for ii = 1:numel(gn)
    v = G.(gn{ii});
    fprintf('  G-%-4s %s\n', gn{ii}, loc_vs(v));
    allp = allp && v;
end
fprintf('-----------------------------------------------------------------\n');
if allp
    fprintf('  E3 PASSES. G-E8 cleared: E4 may generate RMSE-versus-CRB\n');
    fprintf('  numbers. Proceed to E4 (spec v2 Section 11).\n');
else
    fprintf('  E3 DOES NOT PASS. Work the branch actions in spec 10.\n');
    fprintf('  Do NOT proceed to E4.\n');
end
fprintf('=====================================================================\n');

T = table((1:nT).', nm.', fam.', OM(:), KA(:), RR(:), eta_hat(:,1), ...
          eta_hat(:,2), info.r_hat, dOM, dKA, dRR, SIG_OM, SIG_KA, ...
          info.n_iter, info.lambda2, info.cond_Hs_max, info.cert_pass, ...
          CAPT, RANKV, dz_om, dz_ka, cosv, dmag, cosp, magr, ...
          M2.rho, M2.cosr, M2.work, M2.resid, info.verdict, ...
          'VariableNames', {'idx','truth','family','omega_0','kappa_0', ...
          'r_0_m','omega_hat','kappa_hat','r_hat_m','d_omega_sigma', ...
          'd_kappa_sigma','rel_r_err','sigma_omega','sigma_kappa', ...
          'n_iter','lambda2','cond_Hs_max','cert_pass','captured','rank', ...
          'zoom_d_omega_sigma','zoom_d_kappa_sigma','e2b_cos_energy', ...
          'e2b_disp_mainlobes','e2b_cos_predicted','e2b_mag_ratio', ...
          'e2b_rho','e2b_cos_refined','e2b_work','e2b_abs_resid','verdict'});
writetable(T, 'ctA1_e3_truths.csv');

Tg = table(gn.', cell2mat(struct2cell(orderfields(G, gn))), ...
           'VariableNames', {'gate','pass'});
writetable(Tg, 'ctA1_e3_gates.csv');

fprintf('\n  -> ctA1_e3_truths.csv, ctA1_e3_gates.csv, ctA1_e3_ge8_ladder.csv\n');
fprintf('  Total elapsed: %.1f s\n', toc(t_all));
diary off;

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function s = loc_vs(v)
if v; s = 'PASS'; else; s = 'FAIL'; end
end

% -------------------------------------------------------------------------
function e = loc_rel(x, ref)
e = abs(x/ref - 1);
end

% -------------------------------------------------------------------------
function R = loc_R_of_eta(eta, al_sub, m_bar, mb2, W, WtW)
% R_k(eta) = N0 * W^H W + p * d_k d_k^H, one page per subcarrier.
% eta = [omega; kappa; p; N0]. Single construction path, used for BOTH
% R(eta) and the frozen R_0, so eta_0 is a stationary point of Phi to
% machine precision.
om = eta(1);  ka = eta(2);  pp = eta(3);  n0 = eta(4);
Ks = numel(al_sub);
Nr = size(W,2);
R  = zeros(Nr, Nr, Ks);
for k = 1:Ks
    a = exp(1j*al_sub(k)*om*m_bar - 1j*al_sub(k)*ka*mb2);
    d = W'*a;
    R(:,:,k) = n0*WtW + pp*(d*d');
end
end

% -------------------------------------------------------------------------
function v = loc_psi(x, eta0, Dp, R0, al_sub, m_bar, mb2, W, WtW, N_snap)
% Scaled Slepian-Bangs functional. Its Hessian in x is Dp' J Dp.
R = loc_R_of_eta(eta0 + Dp*x(:), al_sub, m_bar, mb2, W, WtW);
v = 0;
for k = 1:size(R,3)
    Rk = (R(:,:,k) + R(:,:,k)')/2;
    Lc = chol(Rk, 'lower');
    v  = v + 2*sum(log(real(diag(Lc)))) + real(trace(Rk \ R0(:,:,k)));
end
v = N_snap*v;
end

% -------------------------------------------------------------------------
function [H, g] = loc_fd_hess(f, n, h)
% Central-difference Hessian and gradient of a scalar function of n
% variables, uniform step h. 3-point on the diagonal, 4-point on the
% mixed partials.
z  = zeros(n,1);
f0 = f(z);
H  = zeros(n);
g  = zeros(n,1);
fp = zeros(n,1);  fm = zeros(n,1);
for i = 1:n
    ei = z; ei(i) = h;
    fp(i) = f(ei);  fm(i) = f(-ei);
    g(i)  = (fp(i) - fm(i))/(2*h);
    H(i,i) = (fp(i) - 2*f0 + fm(i))/h^2;
end
for i = 1:n
    for j = i+1:n
        ei = z; ei(i) = h;
        ej = z; ej(j) = h;
        v = (f(ei+ej) - f(ei-ej) - f(-ei+ej) + f(-ei-ej))/(4*h^2);
        H(i,j) = v;  H(j,i) = v;
    end
end
end

% -------------------------------------------------------------------------
function C = loc_cost_at(Uk, W, Tw, alpha_model, m_bar, mb2, om, ka)
% Scalar Chat, same arithmetic as wb_nf_music_grad's cost path.
C = loc_cost_grid(Uk, W, Tw, alpha_model, m_bar, mb2, om, ka);
end

% -------------------------------------------------------------------------
function Qf = loc_cost_grid(Uk, W, Tw, alpha_model, m_bar, mb2, om_v, ka_v)
% Chat at a set of points, vectorised over the set.
Ks  = size(Uk,2);
Nc  = numel(om_v);
Phi = m_bar*om_v(:).' - mb2*ka_v(:).';
Qf  = zeros(Nc,1);
for k = 1:Ks
    A   = exp(1j*alpha_model(k)*Phi);
    Bc  = Tw*(W'*A);
    ipv = Uk(:,k)'*Bc;
    nb  = sum(abs(Bc).^2, 1);
    Qf  = Qf + (1 - (abs(ipv).^2 ./ nb)).';
end
Qf = Qf/Ks;
end

% -------------------------------------------------------------------------
function e = loc_zoom(Uk, W, Tw, alpha_model, m_bar, mb2, om0, ka0, ...
                      c_om, c_ka, n_lev)
% Independent deep grid-zoom reference. Uses only the objective: no
% derivative, no Newton step, no stopping rule. 11x11 per level spanning
% +/- one current cell, recentred on the argmin, cell/5 per level.
e = [om0; ka0];
for lv = 1:n_lev
    ov = e(1) + c_om*linspace(-1, 1, 11);
    kv = e(2) + c_ka*linspace(-1, 1, 11);
    [OG, KG] = ndgrid(ov, kv);
    Q = loc_cost_grid(Uk, W, Tw, alpha_model, m_bar, mb2, OG(:), KG(:));
    [~, im] = min(Q);
    e = [OG(im); KG(im)];
    c_om = c_om/5;  c_ka = c_ka/5;
end
end

% -------------------------------------------------------------------------
function M = loc_e2b_metrics(eta_T, eta_N, Unz, W, Tw, al_ES, m_bar, mb2, Dvv)
% G-E2b part (ii) metrics for one pair of tangent/naive solutions.
% All vectors are in mainlobe-scaled coordinates.
%   cosv   signed cosine of the displacement with grad sum_k ||b_k||^2
%          (the superseded spec 10 comparator; reported, not gated)
%   cosp   cosine with the first-order prediction p = -H_s^{-1} delta_s
%   magr   |d_s|/|p_s|
%   work   delta_s' d_s -- the invariant sign test, Gate B
%   resid  |d_s - p_s|  -- absolute residual, Gate C
%   pmag   |p_s|
%   rho    cancellation index of delta across subcarriers
%   cosr   cosine with the REFINED prediction -J_N^{-1} delta_s, where
%          J_N is the local Jacobian of the naive gradient by central
%          differences (carries the residual curvature Gauss-Newton drops
%          and the J_delta term, without deriving either)
%   magrr  |d_s|/|p_ref_s|
nT = size(Unz,3);
z  = nan(nT,1);
M  = struct('cosv',z,'dmag',z,'cosp',z,'magr',z,'work',z,'resid',z, ...
            'pmag',z,'rho',z,'cosr',z,'magrr',z);
ml_om = Dvv(1);  ml_ka = Dvv(2);
hJ = 1e-3;                       % scaled step for the Jacobian difference
for it = 1:nT
    Uk  = Unz(:,:,it);
    etT = [eta_T(it,1); eta_T(it,2)];
    d_s = [(eta_N(it,1)-etT(1))/ml_om; (eta_N(it,2)-etT(2))/ml_ka];
    M.dmag(it) = norm(d_s);

    v_s = loc_energy_grad(W, Tw, al_ES, m_bar, mb2, etT(1), etT(2), ...
                          ml_om, ml_ka);
    if M.dmag(it) > 1e-14 && norm(v_s) > 0
        M.cosv(it) = (d_s.'*v_s)/(M.dmag(it)*norm(v_s));
    end

    [~, Hn] = wb_nf_music_grad(Uk, W, Tw, al_ES, m_bar, etT(1), etT(2));
    [dlt, rho] = loc_omission_pred(Uk, W, Tw, al_ES, m_bar, mb2, ...
                                   etT(1), etT(2), Dvv);
    M.rho(it) = rho;
    dl_s = Dvv.*dlt;
    Hs   = (Dvv*Dvv.').*Hn;  Hs = (Hs + Hs.')/2;
    p_s  = -(Hs \ dl_s);
    M.pmag(it) = norm(p_s);
    M.work(it) = dl_s.'*d_s;                       % Gate B
    M.resid(it) = norm(d_s - p_s);                 % Gate C
    if M.dmag(it) > 1e-14 && norm(p_s) > 0
        M.cosp(it) = (p_s.'*d_s)/(norm(p_s)*M.dmag(it));
        M.magr(it) = M.dmag(it)/norm(p_s);
    end

    % Refined prediction: local Jacobian of the NAIVE gradient.
    Jn = zeros(2);
    for ii = 1:2
        ep = etT;  ep(ii) = ep(ii) + hJ*Dvv(ii);
        em = etT;  em(ii) = em(ii) - hJ*Dvv(ii);
        gp = wb_nf_music_grad(Uk, W, Tw, al_ES, m_bar, ep(1), ep(2), ...
                              struct('tangent', false));
        gm = wb_nf_music_grad(Uk, W, Tw, al_ES, m_bar, em(1), em(2), ...
                              struct('tangent', false));
        Jn(:,ii) = Dvv.*(gp - gm)/(2*hJ);
    end
    if rcond(Jn) > 1e-12
        pr = -(Jn \ dl_s);
        if M.dmag(it) > 1e-14 && norm(pr) > 0
            M.cosr(it)  = (pr.'*d_s)/(norm(pr)*M.dmag(it));
            M.magrr(it) = M.dmag(it)/norm(pr);
        end
    end
end
end

% -------------------------------------------------------------------------
function [dp, rho] = loc_omission_pred(Uk, W, Tw, al_sub, m_bar, mb2, ...
                                       om, ka, Dvv)
% Spec 6.3's predicted omission term, with the PRINTED sign:
%   g_naive - g_tangent = (2/K_s) sum_k chat_k * d ln||b_k|| / d eta_i
% chat_k = 1 - |uhat_k^H u_k|^2 >= 0 always, which is what makes the error
% direction determinate.
al_sub = al_sub(:);
Ks = numel(al_sub);
dp  = zeros(2,1);
den = 0;
for k = 1:Ks
    al = al_sub(k);
    a  = exp(1j*al*om*m_bar - 1j*al*ka*mb2);
    b  = Tw*(W'*a);
    n  = sqrt(real(b'*b));
    u  = b/n;
    uh = Uk(:,k);
    chat = 1 - abs(uh'*u)^2;
    d1 = Tw*(W'*( 1j*al*(m_bar .* a)));
    d2 = Tw*(W'*(-1j*al*(mb2   .* a)));
    gk = [real(u'*d1); real(u'*d2)]/n;      % grad ln||b_k||
    dp  = dp + 2*chat*gk;
    den = den + 2*chat*norm(Dvv.*gk);       % scaled, for the index
end
dp  = dp/Ks;
den = den/Ks;
% Cancellation index: 1 means every subcarrier pulls the same way, near 0
% means the contributions cancel and delta is a small difference of large
% terms. In the latter case the displacement direction is set by terms the
% first-order model omits, and cosine/ratio tests become ill-conditioned.
if den > 0
    rho = norm(Dvv.*dp)/den;
else
    rho = NaN;
end
end

% -------------------------------------------------------------------------
function v = loc_energy_grad(W, Tw, al_sub, m_bar, mb2, om, ka, ml_om, ml_ka)
% Gradient of sum_k ||b_k||^2 in mainlobe-scaled coordinates, by central
% differences. Reference direction for G-E2b.
hs = 1e-4;
f  = @(a,b) sum(sum(abs(loc_bvec_l(W,Tw,al_sub,m_bar,mb2,a,b)).^2, 1));
v  = [ (f(om+hs*ml_om, ka) - f(om-hs*ml_om, ka))/(2*hs); ...
       (f(om, ka+hs*ml_ka) - f(om, ka-hs*ml_ka))/(2*hs) ];
end

function b = loc_bvec_l(W, Tw, al_sub, m_bar, mb2, omega, kappa)
al_sub = al_sub(:);
Ks = numel(al_sub);
b  = zeros(size(W,2), Ks);
for k = 1:Ks
    a = exp(1j*al_sub(k)*omega*m_bar - 1j*al_sub(k)*kappa*mb2);
    b(:,k) = Tw * (W' * a);
end
end

% -------------------------------------------------------------------------
function [e1, e2, v1, v2] = loc_coeff_err(r, th, al, d_ant, lam_c, ...
                                          c1_ref, c2_ref, hlad)
% Extract the first- and second-order coefficients of
%   -(2 pi/lambda_k)(r_m - r),   r_m = sqrt(r^2 - 2 r m d cos th + (m d)^2)
% in m by central differences at m = 0, and compare against the model.
% 2 pi/lambda_k = al * 2 pi / lam_c is exercised separately by construction.
%
% r_m - r is formed as (r_m^2 - r^2)/(r_m + r). This is exact and avoids
% subtracting two numbers of order r: the direct form loses about
% log10(r/|r_m - r|) digits before the differencing starts, which at
% r = 100 m and m = 0.1 is six, and the second difference then amplifies
% what is left by 1/h^2.
%
% Returns the best error over the ladder (e1, e2) and the per-step vectors
% (v1, v2) so the caller can display the V and distinguish numerical
% differentiation from a genuine convention error.
kfac = al*2*pi/lam_c;
    function y = ph(m)
        num = -2*r*m*d_ant*cos(th) + (m*d_ant).^2;
        rm  = sqrt(r^2 + num);
        y   = -kfac*num./(rm + r);
    end
v1 = zeros(size(hlad));  v2 = zeros(size(hlad));
for ii = 1:numel(hlad)
    h  = hlad(ii);
    c1 = (ph(h) - ph(-h))/(2*h);
    c2 = (ph(h) - 2*ph(0) + ph(-h))/(2*h^2);
    v1(ii) = abs(c1/c1_ref - 1);
    v2(ii) = abs(c2/c2_ref - 1);
end
e1 = min(v1);
e2 = min(v2);
end
