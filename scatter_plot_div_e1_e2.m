clc;
close all;

filenames = ["data_at_tips_03_10_lagrangian.mat"];
r_inner_all = [102, 50, 105, 190];

for i = 1:length(filenames)
    load(filenames(i), 'x', 'y', 'e1', 'e2', 'divu');

    % Spatial mask
    r = hypot(x, y);
    r(isnan(r)) = 0;
    spatial_mask = r > r_inner_all(i);

    % Time grid (0.5 hr per row)
    [n, m] = size(e1);
    time_hr = repmat((1:n)', 1, m) * 0.5;
    tvals = time_hr(spatial_mask);
    c_limits = [1, n * 0.5];

    % 1. Plot Divergence vs E2
    plot_scatter(divu(spatial_mask), e2(spatial_mask), tvals, c_limits, ...
        "$\nabla \cdot \mathbf{u}$", "$E_2$", false, ...
        "div_vs_e2_exp" + i + ".png");

    % 2. Plot E1 vs E2 (with 45-degree E1 = E2 dashed line)
    plot_scatter(e1(spatial_mask), e2(spatial_mask), tvals, c_limits, ...
        "$E_1$", "$E_2$", true, ...
        "e1_vs_e2_exp" + i + ".png");
end

%% Helper Function
function plot_scatter(xvals, yvals, tvals, c_limits, x_lbl, y_lbl, draw_diagonal, out_filename)
    % Filter NaNs
    valid = ~isnan(xvals) & ~isnan(yvals);
    xvals = xvals(valid);
    yvals = yvals(valid);
    tvals = tvals(valid);

    % Normalize time for marker size scaling
    t_norm = (tvals - min(tvals)) / (max(tvals) - min(tvals));
    sizes = 5 + (25 - 5) * t_norm;

    figure; 
    hold on;

    scatter(xvals, yvals, sizes, tvals, 'filled', ...
            'MarkerFaceAlpha', 0.7, 'MarkerEdgeAlpha', 0.7);

    colormap(parula);
    cb = colorbar;
    cb.Label.String = 'Time [hr]';
    caxis(c_limits);

    % Zero reference lines
    plot([-2 2], [0 0], 'k--');
    plot([0 0], [-2 2], 'k--');
    
    % Optional 45-degree line (E1 = E2)
    if draw_diagonal
        plot([-2 2], [-2 2], 'k--');
    end

    xlim([-0.06 0.06]);
    ylim([-0.2 0.06]);

    grid on; 
    box on;
    xlabel(x_lbl, 'Interpreter', 'latex', 'FontSize', 12, 'FontName', 'TimesNewRoman');
    ylabel(y_lbl, 'Interpreter', 'latex', 'FontSize', 12, 'FontName', 'TimesNewRoman');
    set(gca, 'FontName', 'TimesNewRoman', 'FontSize', 12);

    exportgraphics(gca, out_filename, 'Resolution', 600);
end