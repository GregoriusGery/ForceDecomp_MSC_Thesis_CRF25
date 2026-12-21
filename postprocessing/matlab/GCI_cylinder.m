%% gci_cylinder.m
% Grid Convergence Index (Celik et al. 2008, ASME JFE procedure) for the
% 2D vortex-shedding cylinder, using mean Cd and Strouhal number.
%
% Folder layout (script sits in the parent directory):
%   results/coarse/edited/Cd_Monitor.csv     results/coarse/edited/lift_Monitor.csv
%   results/medium/edited/Cd_Monitor.csv     results/medium/edited/lift_Monitor.csv
%   results/fine/edited/Cd_Monitor.csv       results/fine/edited/lift_Monitor.csv
%
% Each CSV: 1 header row, column 1 = physical time (s), column 2 = value.
%
% Method
%   - Averaging window = last tWindow seconds of each run.
%   - Shedding cycles  = upward zero-crossings of (lift - mean lift) in the
%     window, located by linear interpolation. Complete cycles = crossings - 1.
%   - f_shed = complete cycles / (t_last_crossing - t_first_crossing)
%   - St     = f_shed * D / U_inf
%   - Cd     = mean over the window (also reported over the whole cycles only)
%   - sigma  = std of per-cycle Cd means / sqrt(n_cycles)  (averaging noise)
%   - GCI    = Celik et al. (2008), Fs = 1.25, iterative apparent order p.
%              A conservative GCI (Fs = 3, p = min(p_obs, p_formal), or p_formal
%              when p_obs is unusable) is also reported,
%              for use when convergence is oscillatory or p is unrealistic.
%
% Requires MATLAB R2019b+ (tiledlayout). No toolboxes.

clear; clc; close all;

% ===================== USER INPUTS =====================
cellCount.fine   = 851737;     % <-- update
cellCount.medium = 223936;     % <-- update
cellCount.coarse = 60504;      % <-- update

D        = 0.01;     % [m]   cylinder diameter (reference length)
U_inf    = NaN;    % [m/s] free-stream velocity. If NaN, the GCI is done on the shedding frequency f instead (same % errors as St).
tWindow  = 0.6;      % [s]   averaging window at the end of each run
nDim     = 2;        % [-]   mesh dimension (h = (1/N)^(1/nDim))
pFormal  = 2;        % [-]   formal order of the scheme
Fs       = 1.25;     % [-]   safety factor for 3-grid GCI (Celik/Roache)
FsFixed  = 3.0;      % [-]   safety factor for the conservative GCI

resultsDir = fullfile(fileparts(mfilename('fullpath')), 'results');
version    = 'v7';
meshes     = {'fine', 'medium', 'coarse'};       % order matters: 1 = fine
cdFile     = 'Cd_Monitor.csv';
liftFile   = 'lift_Monitor.csv';
%% =======================================================

nM = numel(meshes);
for k = 1:nM
    m      = meshes{k};
    folder = fullfile(resultsDir, version, m, 'edited');
    [tC, cd] = readMonitor(fullfile(folder, cdFile));
    [tL, L ] = readMonitor(fullfile(folder, liftFile));
    Sk.name = m;
    Sk.N    = cellCount.(m);
    Sk.h    = (1 / Sk.N)^(1 / nDim);
    Sk      = analyseRun(Sk, tC, cd, tL, L, tWindow, D, U_inf);
    if k == 1, S = Sk; else, S(k) = Sk; end %#ok<SAGROW>
    clear Sk
end

%% ---------------- Per-grid summary ----------------
useSt = ~isnan(U_inf);
if useSt, stLabel = 'St'; else, stLabel = 'f_shed (Hz)'; end

fprintf('\n================ Per-grid results (last %.2f s) ================\n', tWindow);
fprintf('%-7s %10s %11s %8s %11s %11s %11s %11s\n', 'mesh', 'cells', 'h', 'cycles', ...
    'Cd_mean', 'Cd_cycles', 'sigma_Cd', stLabel);
for k = 1:nM
    fprintf('%-7s %10d %11.4e %8d %11.5f %11.5f %11.2e %11.5f\n', S(k).name, S(k).N, S(k).h, ...
        S(k).nCycles, S(k).cdMean, S(k).cdMeanCycles, S(k).cdSigma, S(k).stOrF);
end
for k = 1:nM
    if S(k).cdTrend > 2 * S(k).cdSigma
        warning(['%s: per-cycle Cd means drift by %.2e across the window (> 2 sigma). ', ...
                 'The run may not be fully periodic yet - sigma underestimates the noise.'], ...
                 S(k).name, S(k).cdTrend);
    end
end

%% ---------------- GCI ----------------
h     = [S.h];
phiCd = [S.cdMean];
phiSt = [S.stOrF];
sigCd = [S.cdSigma];

G(1) = gciCelik('Cd',    phiCd, h, pFormal, Fs, FsFixed, sigCd);
G(2) = gciCelik(stLabel, phiSt, h, pFormal, Fs, FsFixed, [S.stSigma]);
for i = 1:numel(G), printGCI(G(i), h); end

%% ---------------- Plots ----------------
cF = [0.85 0.33 0.10]; cX = [0.93 0.63 0.00]; cL = [0.15 0.35 0.75];

figure('Name', 'GCI', 'Color', 'w', 'Position', [80 80 1200 480]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('Grid convergence (Celik et al. 2008), last %.1f s averaged', tWindow));
plotGCI(nexttile, G(1), h, 'C_d',   cF, cX, cL);
plotGCI(nexttile, G(2), h, stLabel, cF, cX, cL);

figure('Name', 'Averaging windows', 'Color', 'w', 'Position', [100 100 1200 650]);
tl2 = tiledlayout(nM, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl2, 'Averaging window: Cd (left) and lift with detected shedding cycles (right)');
for k = 1:nM
    ax = nexttile; hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, S(k).tw, S(k).cdw, '-', 'Color', cL);
    yline(ax, S(k).cdMean, '--', sprintf('mean %.5f', S(k).cdMean), 'Color', cF, 'LineWidth', 1.2);
    ylabel(ax, sprintf('%s  C_d', S(k).name));
    ax = nexttile; hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, S(k).tw, S(k).Lw, '-', 'Color', cL);
    plot(ax, S(k).tCross, zeros(size(S(k).tCross)) + S(k).Lmean, 'o', 'Color', cF, 'MarkerFaceColor', cF);
    ylabel(ax, 'lift (N)');
    title(ax, sprintf('%d complete cycles, f = %.4f Hz', S(k).nCycles, S(k).fShed), 'FontWeight', 'normal');
end
xlabel(ax, 'Physical time (s)');

%% ======================= Local functions =======================
function [t, y] = readMonitor(fname)
    if ~isfile(fname), error('File not found: %s', fname); end
    opts = delimitedTextImportOptions('NumVariables', 2, 'Delimiter', ',', ...
        'DataLines', [2 Inf], 'VariableTypes', {'double', 'double'}, ...
        'ExtraColumnsRule', 'ignore', 'EmptyLineRule', 'skip');
    opts = setvaropts(opts, 1:2, 'DecimalSeparator', '.', 'TreatAsMissing', {'nan', 'NaN'});
    A = readmatrix(fname, opts);
    keep = ~any(isnan(A), 2);
    if ~any(keep), error('%s contains no valid data.', fname); end
    if any(~keep), warning('%s: %d NaN rows removed.', fname, nnz(~keep)); end
    t = A(keep, 1); y = A(keep, 2);
end

function S = analyseRun(S, tC, cd, tL, L, tWindow, D, U_inf)
    % --- Cd window
    wC = tC > tC(end) - tWindow + 1e-9;
    S.tw = tC(wC); S.cdw = cd(wC);
    S.cdMean = mean(cd(wC));

    % --- lift window and upward zero-crossings (of lift minus its mean)
    wL = tL > tL(end) - tWindow + 1e-9;
    tw = tL(wL); Lw = L(wL);
    S.Lmean = mean(Lw);
    x = Lw - S.Lmean;
    i = find(x(1:end-1) < 0 & x(2:end) >= 0);
    if numel(i) < 2
        error('%s: fewer than 2 upward lift crossings in the window - extend the run or window.', S.name);
    end
    tc = tw(i) - x(i) .* (tw(i+1) - tw(i)) ./ (x(i+1) - x(i));   % linear interpolation
    S.tCross  = tc;
    S.Lw      = Lw;
    S.nCycles = numel(tc) - 1;
    periods   = diff(tc);
    S.fShed   = S.nCycles / (tc(end) - tc(1));
    fSigma    = S.fShed * std(periods) / mean(periods) / sqrt(S.nCycles);   % approx.

    % --- Cd over whole shedding cycles + per-cycle means (averaging noise)
    wCyc = tC >= tc(1) & tC < tc(end);
    S.cdMeanCycles = mean(cd(wCyc));
    pc = zeros(S.nCycles, 1);
    for k = 1:S.nCycles
        pc(k) = mean(cd(tC >= tc(k) & tC < tc(k+1)));
    end
    S.cdCycleMeans = pc;
    S.cdSigma = std(pc) / sqrt(S.nCycles);
    S.cdTrend = abs(pc(end) - pc(1));

    % --- Strouhal (or frequency if U_inf is not set)
    if isnan(U_inf)
        S.stOrF = S.fShed;  S.stSigma = fSigma;
    else
        S.stOrF = S.fShed * D / U_inf;  S.stSigma = fSigma * D / U_inf;
    end
end

function G = gciCelik(name, phi, h, pFormal, Fs, FsFixed, sig)
    % phi, h ordered [fine, medium, coarse]
    G.name = name; G.phi = phi; G.sig = sig;
    r21 = h(2) / h(1);  r32 = h(3) / h(2);
    e21 = phi(2) - phi(1);  e32 = phi(3) - phi(2);
    G.r21 = r21; G.r32 = r32; G.e21 = e21; G.e32 = e32;
    G.R = e21 / e32;
    if e21 == 0,                G.type = 'NO CHANGE (fine = medium)';
    elseif G.R > 0 && G.R < 1,  G.type = 'MONOTONIC';
    elseif G.R < 0,             G.type = 'OSCILLATORY';
    else,                       G.type = 'DIVERGENT';
    end

    % apparent order p (fixed-point iteration, Celik et al. 2008 eq. 3)
    s = sign(e32 / e21);  p = pFormal;  G.iter = 0;
    if e21 == 0 || e32 == 0
        p = NaN;
    else
        for it = 1:200
            q  = log((r21^p - s) / (r32^p - s));
            pn = abs(log(abs(e32 / e21)) + q) / log(r21);
            G.iter = it;
            if ~isfinite(pn), p = NaN; break; end
            if abs(pn - p) < 1e-10, p = pn; break; end
            p = pn;
        end
    end
    G.p = p;

    G.phiExt21 = (r21^p * phi(1) - phi(2)) / (r21^p - 1);
    G.phiExt32 = (r32^p * phi(2) - phi(3)) / (r32^p - 1);
    G.ea21     = abs(e21 / phi(1));
    G.ea32     = abs(e32 / phi(2));
    G.eext21   = abs((G.phiExt21 - phi(1)) / G.phiExt21);
    G.GCI21    = Fs * G.ea21 / (r21^p - 1);
    G.GCI32    = Fs * G.ea32 / (r32^p - 1);
    G.asym     = G.GCI32 / (r21^p * G.GCI21);

    % conservative fallback (Roache): Fs = 3 and p = min(p_obs, p_formal).
    % Using p_formal when p_obs < p_formal would UNDER-estimate the error,
    % because the grids are converging more slowly than the formal order.
    if isfinite(p) && p > 0 && p < pFormal && ~strcmp(G.type, 'OSCILLATORY')
        G.pUsed = p;
    else
        G.pUsed = pFormal;
    end
    G.GCI21fix = FsFixed * G.ea21 / (r21^G.pUsed - 1);

    % noise check: is the fine-medium change resolvable above averaging noise?
    G.noise21  = 2 * sqrt(sig(1)^2 + sig(2)^2);
    G.inNoise  = abs(e21) < G.noise21;
    G.pOK      = isfinite(p) && p > 0.5 && p < 2 * pFormal;
    G.pFormal  = pFormal; G.Fs = Fs; G.FsFixed = FsFixed;
end

function printGCI(G, h)
    fprintf('\n================ %s ================\n', G.name);
    fprintf('phi (fine, med, coarse)   : %.6g, %.6g, %.6g\n', G.phi);
    fprintf('Averaging sigma (f,m,c)   : %.2e, %.2e, %.2e\n', G.sig);
    fprintf('h (fine, med, coarse)     : %.4e, %.4e, %.4e\n', h);
    fprintf('Refinement ratios         : r21 = %.4f, r32 = %.4f\n', G.r21, G.r32);
    fprintf('Convergence ratio R       : %.4f  (%s)\n', G.R, G.type);
    fprintf('Apparent order p          : %.4f  (formal = %g, %d iterations)\n', G.p, G.pFormal, G.iter);
    fprintf('Extrapolated phi_ext21    : %.6g\n', G.phiExt21);
    fprintf('Extrapolated phi_ext32    : %.6g\n', G.phiExt32);
    fprintf('Approx. rel. error e_a21  : %.4f %%\n', 100 * G.ea21);
    fprintf('Extrap. rel. error e_ext21: %.4f %%\n', 100 * G.eext21);
    fprintf('GCI_fine21  (Fs = %.2f)   : %.4f %%  (= +/- %.3e)\n', G.Fs, 100 * G.GCI21, G.GCI21 * abs(G.phi(1)));
    fprintf('GCI_medium32              : %.4f %%\n', 100 * G.GCI32);
    fprintf('Asymptotic range check    : %.4f  (should be close to 1)\n', G.asym);
    fprintf('GCI_fine21 conservative (p = %.3g, Fs = %.1f): %.4f %%  (= +/- %.3e)\n', G.pUsed, G.FsFixed, ...
        100 * G.GCI21fix, G.GCI21fix * abs(G.phi(1)));
    fprintf('|fine - medium| vs 2*sigma: %.3e vs %.3e\n', abs(G.e21), G.noise21);

    if G.inNoise
        fprintf(['>> VERDICT: fine-medium change is inside the time-averaging noise.\n', ...
                 '   Report "converged within averaging uncertainty"; quote the conservative GCI.\n']);
    elseif ~strcmp(G.type, 'MONOTONIC') || ~G.pOK
        if strcmp(G.type, 'MONOTONIC') && isfinite(G.p) && G.p <= 0.5
            fprintf(['>> VERDICT: monotonic but very low p (%.2f) - grids not in the asymptotic range.\n', ...
                     '   Extrapolation is long and uncertain; quote the conservative GCI (p = p_obs, Fs = 3)\n', ...
                     '   or add a finer grid.\n'], G.p);
        else
            fprintf(['>> VERDICT: %s convergence and/or unrealistic p.\n', ...
                     '   Richardson extrapolation not reliable; quote the conservative GCI.\n'], G.type);
        end
    else
        fprintf('>> VERDICT: monotonic, p plausible - 3-grid GCI is usable.\n');
    end
end

function plotGCI(ax, G, h, ylab, cF, cX, cL)
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    reliable = strcmp(G.type, 'MONOTONIC') && G.pOK && ~G.inNoise;

    % Dotted Richardson curve phi(h) = phi_ext + C*h^p, drawn from h = 0 (the
    % extrapolated value) out past the coarse grid. Passes exactly through fine
    % and medium; through coarse as well when convergence is monotonic.
    % Drawn in every case; the legend says whether it is reliable.
    if isfinite(G.p) && isfinite(G.phiExt21)
        hh = linspace(0, 1.05 * max(h), 400);
        C  = (G.phi(1) - G.phiExt21) / h(1)^G.p;
        yy = G.phiExt21 + C * hh.^G.p;
        phi0 = G.phiExt21;
        if reliable
            fitLbl = sprintf('Richardson fit (p = %.2f)', G.p);
            extLbl = sprintf('\\phi_{ext} = %.5g', phi0);
        else
            fitLbl = sprintf('Richardson fit (p = %.2f, NOT reliable)', G.p);
            extLbl = sprintf('\\phi_{ext} = %.5g (not reliable)', phi0);
        end
    else
        % No usable p (e.g. fine = medium): join the three points and extend
        % flat from the fine grid to h = 0.
        hh = [0, h];
        yy = [G.phi(1), G.phi];
        phi0 = G.phi(1);
        fitLbl = 'linear joins, flat to h = 0 (no p)';
        extLbl = sprintf('h \\rightarrow 0: %.5g (= fine)', phi0);
    end
    plot(ax, hh, yy, ':', 'Color', cL, 'LineWidth', 1.6, 'DisplayName', fitLbl);
    if reliable, mFace = cX; else, mFace = 'w'; end
    plot(ax, 0, phi0, 'p', 'MarkerSize', 14, 'Color', cX, 'MarkerFaceColor', mFace, ...
        'LineWidth', 1.2, 'DisplayName', extLbl);

    if reliable
        band = G.GCI21 * abs(G.phi(1));
        bandLbl = sprintf('GCI_{fine} = %.3f%%', 100 * G.GCI21);
    else
        band = G.GCI21fix * abs(G.phi(1));
        bandLbl = sprintf('conservative GCI_{fine} = %.3f%% (p = %.2g, F_s = 3)', 100 * G.GCI21fix, G.pUsed);
    end
    errorbar(ax, h, G.phi, 2 * G.sig, 'o', 'Color', cF, 'MarkerFaceColor', 'w', ...
        'MarkerSize', 8, 'LineWidth', 1.3, 'CapSize', 6, 'DisplayName', 'grids \pm2\sigma (averaging)');
    errorbar(ax, h(1), G.phi(1), band, 'k', 'LineWidth', 1.5, 'CapSize', 10, 'DisplayName', bandLbl);
    names = {'fine', 'medium', 'coarse'};
    for k = 1:3
        text(ax, h(k), G.phi(k), ['  ' names{k}], 'VerticalAlignment', 'bottom', 'FontSize', 9);
    end
    xlim(ax, [-0.04 * max(h), 1.1 * max(h)]);   % small margin so the h = 0 star is not clipped
    xlabel(ax, sprintf('Representative cell size h = (1/N)^{1/2}'));
    ylabel(ax, ylab);
    title(ax, sprintf('%s: %s, p = %.2f', ylab, G.type, G.p), 'Interpreter', 'tex');
    legend(ax, 'Location', 'best');
end