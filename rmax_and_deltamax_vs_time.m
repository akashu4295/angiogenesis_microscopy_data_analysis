%% plot_tip_kinematics.m
% Generates publication-ready time-series plots across four experiments:
%   1. Maximum tip radius (r_max)
%   2. Maximum step displacement (delta_max)
%   3. Per-frame median step displacement (delta_50)
%   4. Per-frame 90th-percentile step displacement (delta_90)

clear; clc; close all;

%% 1. Configuration & Experiment Metadata
filenames = [
    "data_at_tips_03_10.mat";
    "data_at_tips_03_24.mat";
    "data_at_tips_03_31.mat";
    "data_at_tips_02_24.mat"
];

exp_labels     = ["exp1", "exp2", "exp3", "exp4"];
cal_xy         = [1.255, 1.255 * 2, 1.255, 0.7357];  % Spatial calibration [um/px]
dt             = 0.5;                                 % Frame interval [hr]
smooth_win     = 1;                                   % Moving-average window [frames]
upper_pct      = 90;                                  % Upper percentile threshold [%]

% Per-experiment valid frame ranges [start_frame, end_offset_from_end]
% e.g., [10, 4] corresponds to frames 10:(N - 4)
trim_bounds = [
    10, 4;
     1, 0;
    10, 0;
    20, 0
];

n_exp        = numel(filenames);
r_max        = cell(n_exp, 1);
delta_max    = cell(n_exp, 1);
delta_median = cell(n_exp, 1);
delta_p90    = cell(n_exp, 1);

%% 2. Load Data & Compute Per-Frame Statistics
for i = 1:n_exp
    data = load(filenames(i), 'x', 'y', 'u', 'v');
    
    % Radial distance from origin [um]
    r_field  = hypot(data.x, data.y) * cal_xy(i);
    r_max{i} = max(r_field, [], 2, 'omitnan');
    
    % Step displacement magnitude [um] (dt = 0.5 hr)
    disp_field      = 0.5 * hypot(data.u, data.v);
    delta_max{i}    = max(disp_field, [], 2, 'omitnan');
    delta_median{i} = median(disp_field, 2, 'omitnan');
    delta_p90{i}    = prctile(disp_field, upper_pct, 2);
end

%% 3. Generate & Export Publication Figures
plot_time_series( ...
    r_max, trim_bounds, dt, smooth_win, exp_labels, ...
    '$r_{\max}\ [\mu\mathrm{m}]$', ...
    'r_max_vs_t', ...
    true, ... % Apply 10^3 y-axis exponent scaling
    [0 70], [150 600] ...
);

plot_time_series( ...
    delta_max, trim_bounds, dt, smooth_win, exp_labels, ...
    '$\delta_{\max}\ [\mu\mathrm{m}]$', ...
    'delta_max_vs_t', ...
    false, ...
    [0 70], [0 1] ...
);

plot_time_series( ...
    delta_median, trim_bounds, dt, smooth_win, exp_labels, ...
    '$\delta_{median}\ [\mu\mathrm{m}]$', ...
    'delta_median_vs_t', ...
    false, ...
    [0 70], [] ... % Auto-scaled y-axis; adjust e.g. [0 0.5] once inspected
);

plot_time_series( ...
    delta_p90, trim_bounds, dt, smooth_win, exp_labels, ...
    '$\delta_{90}\ [\mu\mathrm{m}]$', ...
    'delta_p90_vs_t', ...
    false, ...
    [0 70], [] ... % Auto-scaled y-axis; adjust e.g. [0 0.8] once inspected
);

%% Local Helper Functions
function plot_time_series(series_cell, trim_bounds, dt, smooth_win, labels, y_label, out_prefix, use_sci_y, xlim_vals, ylim_vals)
    % Colorblind-safe Okabe-Ito palette + distinct line styles
    colors = [
        0.00, 0.00, 0.00;  % Black
        0.84, 0.37, 0.00;  % Vermilion
        0.00, 0.45, 0.70;  % Blue
        0.00, 0.62, 0.45   % Bluish green
    ];
    line_styles = {':', '--', '-.', '-'};

    fig = figure();
    ax  = axes(fig);
    hold(ax, 'on');

    for i = 1:numel(series_cell)
        raw_series = series_cell{i};
        idx_start  = trim_bounds(i, 1);
        idx_end    = numel(raw_series) - trim_bounds(i, 2);

        y_trimmed = raw_series(idx_start:idx_end);
        y_smooth  = movmean(y_trimmed, smooth_win, 'omitnan');
        t_hr      = (1:numel(y_smooth))' * dt;

        plot(ax, t_hr, y_smooth, ...
            'LineStyle',   line_styles{i}, ...
            'Color',       colors(i, :), ...
            'LineWidth',   1.8, ...
            'DisplayName', labels(i));
    end

    % Axes formatting
    box(ax, 'on');
    grid(ax, 'on');
    ax.GridAlpha      = 0.15;
    ax.MinorGridAlpha = 0.08;
    ax.TickDir        = 'out';
    ax.LineWidth      = 1.0;
    ax.FontSize       = 12;

    if use_sci_y
        ax.YAxis.Exponent = 3;
    end

    xlabel(ax, 'Time, $t\ [\mathrm{hr}]$', 'Interpreter', 'latex', 'FontSize', 13);
    ylabel(ax, y_label, 'Interpreter', 'latex', 'FontSize', 13);

    if ~isempty(xlim_vals)
        xlim(ax, xlim_vals);
    end
    if ~isempty(ylim_vals)
        ylim(ax, ylim_vals);
    end

    lgd = legend(ax, 'Location', 'best', 'FontSize', 11);
    lgd.ItemTokenSize = [22, 12];

    % Export high-res raster (PNG) and vector (PDF)
    exportgraphics(fig, out_prefix + ".png", 'Resolution', 600);
    exportgraphics(fig, out_prefix + ".pdf", 'ContentType', 'vector');
end
