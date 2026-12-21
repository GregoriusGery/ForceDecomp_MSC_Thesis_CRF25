%% compareDecomp_STAR_3D_tab_v1.m
% Far-field drag decomposition of the 3D vortex-shedding cylinder
%   Method 1 - energy balance
%   Method 2 - exergy balance
%   Method 3 - total-enthalpy balance
%
% Reads the report-monitor CSVs created by simSetup_v8_3D.java (after star_editor.py):
%   file  : '<report name>_Monitor.csv'
%   cols  : Physical Time (s), then one column per SLAB (slab1..slabN)
%
% simSetup_v8_3D uses CONTIGUOUS slabs in x, not nested CVs. The nested CV_k
% (same meaning as 2D CV_k) is rebuilt here from slabs 1..k:
%   volume terms : sum of slabs 1..k
%   bot / top    : sum of slab strips 1..k
%   right        : right face of slab k only (inner faces cancel)
%   left         : the single upstream face at x = X_EDGES(1)
%   spanwise     : periodic -> net flux zero, not reported
% The time base may be non-uniform (URANS -> IDDES timestep change); every
% time derivative and mean below handles that.

clear; clc; close all;

%% ============================ USER SETTINGS ============================
regime = 're5000';                    % 're140' | 're5000'

switch regime
    case 're140'
        folder_name  = '6. re 140 STAR 3D\report_v1\edited';     % <-- set to your folder
        Vinf         = 0.2196;        % m/s
        t_eval_start = 5;             % s
    case 're5000'
        folder_name  = 'runs\unstructured\cyl3D_Re5000\edited';    % <-- set to your folder
        Vinf         = 7.844;         % m/s
        t_eval_start = 0.6;           % s
    otherwise
        error('Unknown regime ''%s''. Use ''re140'' or ''re5000''.', regime);
end

% --- Must match simSetup_v8_3D ---
x_edges      = [-0.1, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5];   % X_EDGES (m)
D_ref        = 0.01;      % m, D_REF
span         = pi * D_ref;% m, Z_MAX - Z_MIN   -> A_ref = D_ref * span
rho_fallback = 1.1766;    % kg/m^3, only used if FreestreamDensity_Monitor.csv is missing
num_cvs      = numel(x_edges) - 1;

% --- Signal windows ---
n_mean_cycles = 10;        % means over the LAST n complete shedding periods
num_cycles    = 5;        % plots show the LAST n periods (capped at n_mean_cycles)
freq_signal   = 'lift';   % 'lift' (oscillates at f_shed) or 'drag' (at 2*f_shed)
n_step        = 1;        % use every n-th time step (1 = all)

% --- Styling ---
C.Baseline = 'k';  C.Sum = [1 0.647 0];  C.SumK = [0.5 0 0.5];  C.Visc = 'r';
C.Mech = [0 0.5 0];  C.Therm = 'c';  C.Vol = 'b';  C.Anablat = 'm';
W.line = 1.6;
FS.label = 16;  FS.legend = 16;

%% 1. check data
% every monitor the decomposition needs, also check column counts
sides        = {'bot', 'top', 'left', 'right'};
vol_reports  = {'ek_vol', 'massspec_vol', 'theta_vol', 'phi_vol', 'aphi_vol', ...
                'anabla_vol', 'enth_storage_vol'};
% vol_reports  = {'ek_vol', 'massspec_vol', 'theta_vol', 'phi_vol', 'aphi_vol', ...
%                 'anabla_vol', 'enth_storage_vol', 'phi_alt_vol', 'aphi_alt_vol'};  % --- volume-based
flux_reports = {'etp_flux', 'xth_flux', 'phi_flux', 'aphi_flux', ...
                'enth_flux_enthalpy', 'enth_flux_pressure', 'enth_flux_viscous'};

flux_files = {};
for k = 1:numel(flux_reports)
    for s = 1:numel(sides)
        flux_files{end+1} = [flux_reports{k} '_' sides{s}]; %#ok<SAGROW>
    end
end
cv_files = [vol_reports, flux_files];

missing = [{'drag'}, cv_files];
missing = missing(~cellfun(@(n) isfile(monitor_file(folder_name, n)), missing));
if ~isempty(missing)
    error('Missing %d monitor file(s) in "%s":\n  %s', numel(missing), folder_name, ...
          strjoin(strcat(missing, '_Monitor.csv'), sprintf('\n  ')));
end


%% 2. Reference time base, freestream and normalisation
[time, drag] = read_monitor(folder_name, 'drag');
time = time(1:n_step:end);
drag = drag(1:n_step:end, 1);

[~, rho_hist] = read_monitor(folder_name, 'FreestreamDensity');
if isempty(rho_hist)
    rho = rho_fallback;
    warning('FreestreamDensity_Monitor.csv not found -- using rho = %.5g kg/m^3.', rho);
else
    rho = rho_hist(end, 1);
end

A_ref   = D_ref * span;
q       = 0.5 * rho * Vinf^2 * A_ref;    % N
cf      = @(P) P / (Vinf * q);           % power (W) -> drag coefficient
cd_base = drag / q;

% Load every slab monitor ONCE onto the drag time base, check column counts,
% then convert slabs -> nested CVs (column k of M = nested CV_k)
M = containers.Map();
bad = {};
for k = 1:numel(cv_files)
    name = cv_files{k};
    Y = load_on_grid(folder_name, name, time);
    if endsWith(name, '_left'), n_exp = 1; else, n_exp = num_cvs; end
    if size(Y, 2) ~= n_exp
        bad{end+1} = sprintf('%s: %d columns, expected %d', name, size(Y, 2), n_exp); %#ok<SAGROW>
    end
    if endsWith(name, '_vol') || endsWith(name, '_bot') || endsWith(name, '_top')
        Y = cumsum(Y, 2);        % sum of slabs 1..k
    end                          % _right: face of slab k as is; _left: single face
    M(name) = Y;
end
if ~isempty(bad)
    error(['Slab column count mismatch (check x_edges; if every count is one short, ', ...
           'star_editor.py deleted slab 1):\n  %s'], strjoin(bad, sprintf('\n  ')));
end
cv_col = @(name, c) pick_col(M, name, c);


%% 3. Shedding frequency and averaging / plotting windows
if strcmpi(freq_signal, 'lift') && isfile(monitor_file(folder_name, 'lift'))
    sig = load_on_grid(folder_name, 'lift', time);  sig = sig(:, 1);
    harmonic = 1;  sig_name = 'lift';
else
    if ~strcmpi(freq_signal, 'drag')
        warning(['%s_Monitor.csv not found -- using drag (2*f_shed, corrected). ', ...
                 't/T = 0 may land on either drag peak of the cycle.'], freq_signal);
    end
    sig = drag;  harmonic = 2;  sig_name = 'drag';
end

t_up   = detect_crossings(time, sig, t_eval_start);
n_need = n_mean_cycles * harmonic;
if numel(t_up) < n_need + 1
    error(['Only %d stable oscillations after t = %.4g s; need %d for %d shedding ', ...
           'periods. Run longer or lower n_mean_cycles.'], ...
          numel(t_up) - 1, t_eval_start, n_need, n_mean_cycles);
end

t_mean_start = t_up(end - n_need);
t_mean_end   = t_up(end);
T_shed   = (t_mean_end - t_mean_start) / n_mean_cycles;
f_shed   = 1 / T_shed;
T_each   = diff(t_up(end - n_need:harmonic:end));
T_spread = (max(T_each) - min(T_each)) / T_shed * 100;

num_cycles   = min(num_cycles, n_mean_cycles);
t_plot_start = t_up(end - num_cycles * harmonic);
plot_mask    = (time >= t_plot_start) & (time <= t_mean_end);
tn           = (time(plot_mask) - t_plot_start) / T_shed;

wmean     = @(y) window_mean(time, y, t_mean_start, t_mean_end);
mean_base = wmean(cd_base);
pct_err   = @(y) (wmean(y) - mean_base) / mean_base * 100;   % signed: + = over-predicts

fprintf('--- Shedding detection (from %s) ---\n', sig_name);
fprintf('f_shed = %.4f Hz | T_shed = %.5f s | St = %.4f\n', f_shed, T_shed, f_shed * D_ref / Vinf);
fprintf('Mean window: t = %.5f -> %.5f s (%d periods), period spread = %.2f%%\n', ...
        t_mean_start, t_mean_end, n_mean_cycles, T_spread);
fprintf('Plot window: t = %.5f -> %.5f s (%d periods)\n', t_plot_start, t_mean_end, num_cycles);
fprintf('rho = %.5g kg/m^3, q = %.5g N, mean near-field Cd = %.4f\n', rho, q, mean_base);

% Consistency check against STAR's own Cd report
if isfile(monitor_file(folder_name, 'Cd'))
    cd_star = load_on_grid(folder_name, 'Cd', time);
    dev = (mean_base - wmean(cd_star(:, 1))) / wmean(cd_star(:, 1)) * 100;
    fprintf('Cd check: drag/q vs STAR Cd report = %+.3f%%\n', dev);
    if abs(dev) > 0.1
        warning('drag/q and STAR Cd differ by %.2f%% -- check rho, Vinf or span.', dev);
    end
end

% Pressure / shear split of the near-field drag (optional reports)
if isfile(monitor_file(folder_name, 'drag_p')) && isfile(monitor_file(folder_name, 'drag_tau'))
    cd_p   = wmean(load_on_grid(folder_name, 'drag_p',   time) / q);
    cd_tau = wmean(load_on_grid(folder_name, 'drag_tau', time) / q);
    fprintf('Near-field split: Cd_p = %.4f (%.1f%%), Cd_tau = %.4f (%.1f%%)\n', ...
            cd_p, cd_p / mean_base * 100, cd_tau, cd_tau / mean_base * 100);
end

% Timestep(s) inside the mean window (URANS / IDDES check)
dts = diff(time(time >= t_mean_start & time <= t_mean_end));
fprintf('dt in mean window: %.4g -> %.4g s\n', min(dts), max(dts));
if max(dts) > 1.01 * min(dts)
    warning(['The mean window contains more than one timestep (URANS and IDDES?). ', ...
             'Lower n_mean_cycles or run longer so it lies entirely in one phase.']);
end


%% 4. Decomposition per CV (all terms as drag coefficients)
R = cell(1, num_cvs);
for c = 1:num_cvs
    ld  = @(name) cv_col(name, c);
    fx  = @(base) ld([base '_bot']) + ld([base '_top']) + ld([base '_left']) + ld([base '_right']);
    ddt = @(name) gradient(ld(name), time);

    % Raw powers (W, over the full span)
    dEk   = ddt('ek_vol');
    dXv   = ddt('massspec_vol');
    Etp   = fx('etp_flux');
    Xth   = fx('xth_flux');
    Theta = ld('theta_vol');
    ANab  = ld('anabla_vol');
    dH0   = ddt('enth_storage_vol');
    Hf    = fx('enth_flux_enthalpy');
    Pf    = fx('enth_flux_pressure');
    Tf    = fx('enth_flux_viscous');
    % -- Flux-based formulation ---
    Phi   = ddt('phi_vol')  + fx('phi_flux');    % storage + flux of rho*de
    Aphi  = ddt('aphi_vol') + fx('aphi_flux');   % storage + flux of (Tinf/T0)*rho*de
    % % -- Volume-based formulation ---
    % Phi   = ld('phi_alt_vol');
    % Aphi  = ld('aphi_alt_vol');

    % Method 1: energy
    r.phi    = cf(Phi);
    r.etp    = cf(Etp);
    r.theta  = cf(Theta);
    r.dek    = cf(dEk);
    r.energy = cf(dEk + Etp + Theta + Phi);

    % Method 2: exergy
    r.aphi   = cf(Aphi);
    r.xm     = cf(Etp);
    r.xth    = cf(Xth);
    r.anabla = cf(ANab);
    r.xstore = cf(dEk + dXv);
    r.xkin   = cf(dEk + dXv + Etp);
    r.exergy = cf(dEk + dXv + Xth + Etp + Aphi + ANab);

    % Method 3: total enthalpy
    r.dh0      = cf(dH0);
    r.hflux    = cf(Hf);
    r.pflux    = cf(Pf);
    r.tflux    = cf(Tf);
    r.enthalpy = cf(dH0 + Hf + Pf + Tf);

    % Errors and window means
    r.err_energy   = pct_err(r.energy);
    r.err_exergy   = pct_err(r.exergy);
    r.err_enthalpy = pct_err(r.enthalpy);
    r.mean_xkin    = wmean(r.xkin);
    r.mean_aphi    = wmean(r.aphi);

    R{c} = r;
end

% Summary table
Summary = table((1:num_cvs).', cellfun(@(x) x.err_energy, R).', ...
                cellfun(@(x) x.err_exergy, R).', cellfun(@(x) x.err_enthalpy, R).', ...
                'VariableNames', {'CV', 'Energy_err_pct', 'Exergy_err_pct', 'Enthalpy_err_pct'});
fprintf('\nMean Cd error vs near field (signed, %%):\n');
disp(Summary);


%% 5. Time histories (tabbed, last num_cycles periods)
spec_energy = {
    'phi',    '$C_\Phi$',            C.Visc,  '-'
    'etp',    '$C_{\dot{E}_{TP}}$',  C.Mech,  '-'
    'theta',  '$C_\Theta$',          C.Therm, '-'
    'dek',    '$C_{dE_k/dt}$',       C.Vol,   '-'
    'energy', '$\Sigma C_D$',        C.Sum,   '-' };

spec_exergy = {
    'aphi',   '$C_{\dot{A}_\Phi}$',    C.Visc,    '-'
    'xm',     '$C_{\dot{X}_m}$',       C.Mech,    '-'
    'xth',    '$C_{\dot{X}_{th}}$',    C.Therm,   '-'
    'anabla', '$C_{A_{\nabla T}}$',    C.Anablat, '-'
    'xstore', '$C_{\dot{X}_{v(t)}}$',  C.Vol,     '-'
    'xkin',   '$\Sigma X_k$',          C.SumK,    '--'
    'exergy', '$\Sigma C_{\dot{X}}$',  C.Sum,     '-' };

spec_enthalpy = {
    'dh0',      '$C_{dH_0/dt}$',              C.Vol,   '-'
    'hflux',    '$C_{\Delta\dot{H}_0}$',      C.Therm, '-'
    'pflux',    '$C_{\Delta\dot{W}_p}$',      C.Mech,  '-'
    'tflux',    '$C_{\Delta\dot{W}_\tau}$',   C.Visc,  '-'
    'enthalpy', '$\Sigma C_D$',               C.Sum,   '-' };

P = struct('tn', tn, 'mask', plot_mask, 'cd_base', cd_base, 'n_cyc', num_cycles, ...
           'W', W, 'FS', FS, 'base_col', C.Baseline);
P.x_max = x_edges(2:end);      % right edge of each nested CV (tab labels)

plot_method('Method 1: Energy Balance', 'Energy Balance Drag Decomposition', ...
            'Energy Coefficient', spec_energy, 'err_energy', R, P, [100 100 750 520]);
plot_method('Method 2: Exergy Balance', 'Far-Field Exergy Balance', ...
            'Exergy Coefficient', spec_exergy, 'err_exergy', R, P, [200 100 750 520]);
plot_method('Method 3: Enthalpy Balance', 'Enthalpy Balance Drag Decomposition', ...
            'Enthalpy Coefficient', spec_enthalpy, 'err_enthalpy', R, P, [300 100 750 520]);


%% 6. Energy transfer between consecutive CVs
mean_xkin = cellfun(@(x) x.mean_xkin, R);
mean_aphi = cellfun(@(x) x.mean_aphi, R);
dKE   = mean_xkin(1:end-1) - mean_xkin(2:end);    % kinetic exergy lost
dAphi = mean_aphi(2:end)   - mean_aphi(1:end-1);  % anergy gained
label_names = arrayfun(@(i) sprintf('CV%d \\rightarrow CV%d', i, i+1), 1:num_cvs-1, ...
                       'UniformOutput', false);
labels = reordercats(categorical(label_names), label_names);

figure('Name', 'Energy Transfer Imbalance', 'Position', [500 100 900 520], 'Color', 'w');
hold on; box on;
b = bar(labels, [dKE.' dAphi.'], 'LineWidth', 1.0, 'BarWidth', 1);
b(1).FaceColor = [0.2 0.2 0.2];  b(2).FaceColor = [0.8 0.2 0.2];
b(1).EdgeColor = 'k';            b(2).EdgeColor = 'k';

ylabel('$\Delta C_{[]}$', 'Interpreter', 'latex', 'FontSize', 14);
title(sprintf('Energy transfer between CVs (mean of last %d periods)', n_mean_cycles), ...
      'FontWeight', 'bold');
ax = gca;  ax.FontSize = 14;  grid on;  ax.GridAlpha = 0.3;
legend({'$\Delta X_{KE}$ lost', '$\Delta A_{\Phi}$ gained'}, 'Interpreter', 'latex', ...
       'FontSize', 11, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');

x_mid = (b(1).XEndPoints + b(2).XEndPoints) / 2;
y_top = max(b(1).YEndPoints, b(2).YEndPoints);
for i = 1:numel(dKE)
    pct = (dAphi(i) - dKE(i)) / abs(dKE(i)) * 100;
    if isfinite(pct), txt = sprintf('%+.1f%%', pct); else, txt = 'n/a'; end
    text(x_mid(i), y_top(i), txt, 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontSize', 12, 'FontWeight', 'bold');
end
all_y = [b(1).YEndPoints, b(2).YEndPoints];
yl = [min(0, 1.15 * min(all_y)), max(0, 1.15 * max(all_y))];
if diff(yl) == 0, yl = yl + [-1 1]; end
ylim(yl);


%% ======================= LOCAL FUNCTIONS =======================

function f = monitor_file(folder, name)
    f = fullfile(folder, [name '_Monitor.csv']);
end

function [t, Y] = read_monitor(folder, name)
% Time column located by its header ('Physical Time ...'); every other column is data.
% Returns empty if the file does not exist. Rows are sorted, duplicates removed.
    t = [];  Y = [];
    f = monitor_file(folder, name);
    if ~isfile(f), return; end

    fid = fopen(f, 'r');  hdr = fgetl(fid);  fclose(fid);
    cols = textscan(hdr, '%q', 'Delimiter', ',');
    it = find(startsWith(strtrim(cols{1}), 'Physical Time', 'IgnoreCase', true), 1);
    if isempty(it)
        warning('%s: no "Physical Time" header found -- assuming column 1.', f);
        it = 1;
    end

    data = readmatrix(f, 'NumHeaderLines', 1);
    t = data(:, it);
    Y = data(:, [1:it-1, it+1:size(data, 2)]);
    Y = Y(:, any(isfinite(Y), 1));              % drop empty trailing columns
    ok = isfinite(t);
    [t, iu] = unique(t(ok));
    Y = Y(ok, :);  Y = Y(iu, :);
end

function Yi = load_on_grid(folder, name, t_ref)
% Read a monitor and interpolate all its columns onto the reference time base.
    [t, Y] = read_monitor(folder, name);
    if isempty(t), error('Monitor %s_Monitor.csv not found.', name); end
    if t(1) > t_ref(1) + 1e-12 || t(end) < t_ref(end) - 1e-12
        warning('%s covers t = %.5g -> %.5g s, drag covers %.5g -> %.5g s; gaps are NaN.', ...
                name, t(1), t(end), t_ref(1), t_ref(end));
    end
    Yi = interp1(t, Y, t_ref, 'linear', NaN);
    if isrow(Yi), Yi = Yi(:); end
end

function y = pick_col(M, name, c)
% Column for nested CV c (the single left face is shared by every CV).
    Y = M(name);
    if endsWith(name, '_left'), y = Y(:, 1); else, y = Y(:, c); end
end

function plot_method(fig_name, ttl, ylab, spec, err_field, R, P, pos)
    fig = figure('Name', fig_name, 'Position', pos, 'Color', 'w');
    tg  = uitabgroup(fig);
    for c = 1:numel(R)
        ax = axes('Parent', uitab(tg, 'Title', sprintf('CV %d (x <= %g)', c, P.x_max(c))));
        hold(ax, 'on');
        for k = 1:size(spec, 1)
            y = R{c}.(spec{k, 1});
            plot(ax, P.tn, y(P.mask), 'Color', spec{k, 3}, 'LineStyle', spec{k, 4}, ...
                 'LineWidth', P.W.line, 'DisplayName', spec{k, 2});
        end
        plot(ax, P.tn, P.cd_base(P.mask), 'Color', P.base_col, 'LineStyle', '--', ...
             'LineWidth', P.W.line, 'DisplayName', 'Near Field $C_d$');

        title(ax, sprintf('%s (3D) -- CV%d (Error: %+.2f%%)', ttl, c, R{c}.(err_field)));
        xlabel(ax, '$t/T$', 'Interpreter', 'latex', 'FontSize', P.FS.label);
        ylabel(ax, ylab, 'FontSize', P.FS.label);
        xlim(ax, [0, P.n_cyc]);  ax.XTick = 0:P.n_cyc;
        grid(ax, 'on');  ax.GridAlpha = 0.3;
        legend(ax, 'Location', 'southoutside', 'Interpreter', 'latex', 'NumColumns', 4, ...
               'FontSize', P.FS.legend, 'Box', 'off');
    end
end

function t_up = detect_crossings(time, sig, t_start)
% Upward mean-crossings of sig for time >= t_start (one per oscillation), linearly
% interpolated. A Hann-windowed FFT estimate rejects noise-induced double crossings.
    m = (time >= t_start) & isfinite(sig);
    t = time(m);  s = sig(m);
    if numel(t) < 20
        error('Not enough samples after t_eval_start = %.4g s to detect f_shed.', t_start);
    end

    dt = median(diff(t));
    tu = (t(1):dt:t(end)).';
    su = interp1(t, s, tu, 'linear');
    su = su - mean(su);
    n  = numel(su);
    w  = 0.5 * (1 - cos(2*pi*(0:n-1).' / (n-1)));
    N  = 2^nextpow2(8*n);
    S  = abs(fft(su .* w, N));
    f  = (0:N-1).' / (N*dt);
    k  = 2:floor(N/2);
    [~, imax] = max(S(k));
    f_est = f(k(imax));

    s0  = s - mean(s);
    idx = find(s0(1:end-1) < 0 & s0(2:end) >= 0);
    if isempty(idx)
        error('No oscillation detected after t_eval_start = %.4g s.', t_start);
    end
    t_up = t(idx) - s0(idx) .* (t(idx+1) - t(idx)) ./ (s0(idx+1) - s0(idx));

    keep = true(size(t_up));  last = t_up(1);
    for i = 2:numel(t_up)
        if t_up(i) - last < 0.5 / f_est
            keep(i) = false;
        else
            last = t_up(i);
        end
    end
    t_up = t_up(keep);
end

function m = window_mean(t, y, t0, t1)
% Time-weighted (trapezoidal) mean over [t0, t1], end points interpolated so the
% window spans exactly an integer number of periods.
    msk = (t > t0) & (t < t1) & isfinite(y);
    tt = [t0; t(msk); t1];
    yy = [interp1(t, y, t0); y(msk); interp1(t, y, t1)];
    m = trapz(tt, yy) / (t1 - t0);
end