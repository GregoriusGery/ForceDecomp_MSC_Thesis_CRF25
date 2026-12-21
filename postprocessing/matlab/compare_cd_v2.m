clear; clc; close all;

%% --- 1. Configuration ----------------------------------------------------
t_start = 0.2;          % plot from (s)
t_end   = 1.0;          % end of data (s)
t_win   = 0.4;          % statistics window = last t_win seconds

% Monitor files (one pair per case folder)
cd_file   = 'Cd_Monitor';     % already a coefficient
lift_file = 'lift_Monitor';   % lift FORCE in N (set lift_is_force = false if it is already Cl)
lift_is_force = true;

% Reference values (Re = 5000)
% Each row: {short label, value, line style}. Set a value to NaN to hide it.
% NOTE: these are 3D / experimental references - 2D URANS is not expected to match them.
ref.Cd = { 'Exp (Massey/Wieselsberger)', 1.00,   '--'    % scatter ~ +/-5%
           'duPlessis 2025 IDDES',      0.9971, '-.'    % last 100 shedding cycles
           'Extrap. (PLACEHOLDER)',      1.01,   ':' };  % <-- NOT a real value yet
ref.St = { 'Exp (Roshko/Williamson)',    0.21,   ''
           'duPlessis 2025 IDDES',      0.2085, '' };
ref.Clrms = { 'Norberg 2003 fit',        0.15,   '' };   % experimental scatter large

% Flow / geometry constants
Vinf = 7.844;   % freestream velocity (m/s)
rho  = 1.1766;   % density (kg/m^3)
D    = 0.01;     % cylinder diameter (m)
span = 1.0;      % depth used by STAR for 2D forces (m) -> reference area = D*span
qA   = 0.5 * rho * Vinf^2 * D * span;   % dynamic pressure x reference area (N)

% Case folders
folders.small = 'results\small\edited';
folders.small_out = 'results\small_out\edited';
folders.wide = 'results\wide\edited';
folders.wide_out = 'results\wide_out\edited';

%% --- 2. Load data -------------------------------------------------------
case_names = fieldnames(folders);
Data = struct();
for i = 1:numel(case_names)
    c = case_names{i};
    [tc, cdv] = load_cfd_data(folders.(c), cd_file);
    [tl, lv ] = load_cfd_data(folders.(c), lift_file);
    if isempty(tc) || isempty(tl)
        error('Missing %s or %s in %s', cd_file, lift_file, folders.(c));
    end
    [tc, k] = unique(tc); cdv = cdv(k);          % remove duplicate time steps
    [tl, k] = unique(tl); lv  = lv(k);
    if lift_is_force, clv = lv / qA; else, clv = lv; end
    Data.(c).t_cd = tc;  Data.(c).cd = cdv;
    Data.(c).t_cl = tl;  Data.(c).cl = clv;
end

%% --- 3. Statistics ------------------------------------------------------
eval_start = t_end - t_win;
S = struct();
for i = 1:numel(case_names)
    c = case_names{i};
    S.(c) = case_stats(Data.(c), eval_start, t_end, D, Vinf);
end

%% --- 4. Plot ------------------------------------------------------------
cols = lines(numel(case_names));
fig = figure('Name', 'Re 5000 comparison: Cd, Cl, St', 'Color', 'w', ...
             'Position', [80, 60, 1250, 760]);

% Cd history
ax1 = axes(fig, 'Position', [0.06, 0.56, 0.60, 0.38]); hold(ax1, 'on');
h = gobjects(0);
for i = 1:numel(case_names)
    c = case_names{i};
    h(end+1) = plot(ax1, Data.(c).t_cd, Data.(c).cd, 'LineWidth', 1.4, ...
        'Color', cols(i,:), 'DisplayName', c); %#ok<SAGROW>
end
refCols = [0.10 0.60 0.40; 0.45 0.45 0.45; 0 0 0];
for r = 1:size(ref.Cd, 1)
    if isnan(ref.Cd{r,2}), continue; end
    h(end+1) = yline(ax1, ref.Cd{r,2}, ref.Cd{r,3}, 'Color', refCols(min(r,3),:), ...
        'LineWidth', 1.6, 'DisplayName', sprintf('%s: %.4f', ref.Cd{r,1}, ref.Cd{r,2})); %#ok<SAGROW>
end
xline(ax1, eval_start, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
ylabel(ax1, '$C_d$', 'Interpreter', 'latex');
xlim(ax1, [t_start, t_end]); grid(ax1, 'on'); box(ax1, 'on');
legend(ax1, h, 'Location', 'southeast', 'Interpreter', 'none');
title(ax1, 'Drag coefficient (grey line = start of statistics window)');

% Cl history
ax2 = axes(fig, 'Position', [0.06, 0.08, 0.60, 0.38]); hold(ax2, 'on');
for i = 1:numel(case_names)
    c = case_names{i};
    plot(ax2, Data.(c).t_cl, Data.(c).cl, 'LineWidth', 1.2, 'Color', cols(i,:), ...
        'DisplayName', c);
end
xline(ax2, eval_start, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
xlabel(ax2, 'Time (s)', 'Interpreter', 'latex');
ylabel(ax2, '$C_l$', 'Interpreter', 'latex');
xlim(ax2, [t_start, t_end]); grid(ax2, 'on'); box(ax2, 'on');
legend(ax2, 'Location', 'southeast');
title(ax2, 'Lift coefficient');
linkaxes([ax1, ax2], 'x');

% Statistics box
str = {sprintf('--- Statistics (t = %g to %g s) ---', eval_start, t_end)};
str = [str, ref_lines('Ref Cd', ref.Cd), ref_lines('Ref St', ref.St), ...
       ref_lines('Ref Cl'' (rms)', ref.Clrms), {''}];
for i = 1:numel(case_names)
    c = case_names{i}; s = S.(c);
    str{end+1} = sprintf('%s  (%d shedding cycles)', upper(c), s.nCyc); %#ok<SAGROW>
    str{end+1} = sprintf('  Cd mean : %.5f  %s', s.cd_mean, ref_pct(s.cd_mean, ref.Cd));
    str{end+1} = sprintf('  Cd std  : %.5f   amp: %.5f', s.cd_std, s.cd_amp);
    str{end+1} = sprintf('  Cl mean : %+.5f', s.cl_mean);
    str{end+1} = sprintf('  Cl std (rms): %.4f  %s', s.cl_std, ref_pct(s.cl_std, ref.Clrms));
    str{end+1} = sprintf('  Cl amp  : %.4f', s.cl_amp);
    str{end+1} = sprintf('  f_shed  : %.3f Hz  (std %.2e)', s.f, s.f_std);
    str{end+1} = sprintf('  St      : %.5f  %s', s.St, ref_pct(s.St, ref.St));
    str{end+1} = '';
end
annotation(fig, 'textbox', [0.69, 0.08, 0.30, 0.86], 'String', str, ...
    'BackgroundColor', '#f9f9f9', 'FontName', 'Consolas', 'FontSize', 8.5, ...
    'Interpreter', 'none', 'FitBoxToText', 'off');

% Same table in the Command Window
fprintf('\n%s\n', strjoin(str, newline));

%% --- Helper functions ---------------------------------------------------
function [time, val] = load_cfd_data(folder_path, target_var)
    filename = fullfile(folder_path, [target_var, '.csv']);
    if exist(filename, 'file')
        raw  = readtable(filename, 'VariableNamingRule', 'preserve');
        time = raw{:, 1};
        val  = raw{:, 2};
        ok   = ~isnan(time) & ~isnan(val);
        time = time(ok); val = val(ok);
    else
        time = []; val = [];
    end
end

function s = case_stats(d, t0, t1, D, Vinf)
    % Drag and lift statistics over [t0, t1]; frequency from upward
    % zero-crossings of (Cl - mean Cl), located by linear interpolation.
    mc = d.t_cd >= t0 & d.t_cd <= t1;
    ml = d.t_cl >= t0 & d.t_cl <= t1;
    cd = d.cd(mc);  tl = d.t_cl(ml);  cl = d.cl(ml);

    s.cd_mean = mean(cd);
    s.cd_std  = std(cd);
    s.cd_amp  = (max(cd) - min(cd)) / 2;
    s.cl_mean = mean(cl);
    s.cl_std  = std(cl);              % = Cl rms about its mean (C_L')
    s.cl_amp  = (max(cl) - min(cl)) / 2;

    x  = cl - s.cl_mean;
    k  = find(x(1:end-1) < 0 & x(2:end) >= 0);
    tc = tl(k) - x(k) .* (tl(k+1) - tl(k)) ./ (x(k+1) - x(k));
    s.nCyc = numel(tc) - 1;
    if s.nCyc >= 1
        P       = diff(tc);
        s.f     = s.nCyc / (tc(end) - tc(1));
        s.f_std = std(1 ./ P);         % cycle-to-cycle scatter of frequency
    else
        s.f = NaN; s.f_std = NaN;
    end
    s.St = s.f * D / Vinf;
end

function p = pct(val, ref)
    p = (val - ref) / ref * 100;
end

function out = ref_lines(name, R)
    % One line per reference value, e.g. 'Ref Cd : Exp (...) 1.0000'
    out = {};
    for r = 1:size(R, 1)
        if isnan(R{r,2}), continue; end
        out{end+1} = sprintf('%s : %s %.4f', name, R{r,1}, R{r,2}); %#ok<AGROW>
    end
end

function txt = ref_pct(val, R)
    % '(Exp +1.2%, du Plessis -0.3%, ...)' using the first word of each label
    parts = {};
    for r = 1:size(R, 1)
        if isnan(R{r,2}), continue; end
        tag = strtok(R{r,1});
        parts{end+1} = sprintf('%s %+.2f%%', tag, pct(val, R{r,2})); %#ok<AGROW>
    end
    txt = ['(' strjoin(parts, ', ') ')'];
end