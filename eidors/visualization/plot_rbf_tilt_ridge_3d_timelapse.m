%% plot_rbf_tilt_ridge_3d_timelapse.m
% 3D time-lapse visualization of the RBF tilt-ridge inversion result.
%
% Uses only reconstructed EIDORS values. COMSOL truth is not used.

clear;
clc;

filepath1 = 'D:\new_modle\';
out_dir = fullfile(filepath1, 'figures');
result_name = 'eidors_diff_result_rbf_tilt_ridge_hp2e-3_l1p1e-2.mat';

if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

cd(filepath1)

mode_type = 'cumulative';

nxg = 90;
nyg = 90;
nzg = 58;

iso_percentile = 72;
core_percentile = 88;
cap_percentile = 99;
smooth_window = 3;

xin = 1.0;
yin = 1.0;
zin = -0.30;

make_gif = true;
gif_name = fullfile(out_dir, 'rbf_tilt_ridge_3d_timelapse.gif');

load(fullfile(filepath1, result_name), ...
    'fmdl', 'dsigma_cum', 'dsigma_inc', 'sigma0', 'variant_name');

nodes = fmdl.nodes;
elems = fmdl.elems;
elem_center = ...
    (nodes(elems(:,1), :) + ...
     nodes(elems(:,2), :) + ...
     nodes(elems(:,3), :) + ...
     nodes(elems(:,4), :)) / 4;

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

x_all = [min(x), max(x)];
y_all = [min(y), max(y)];
z_all = [min(z), max(z)];

switch lower(mode_type)
    case 'cumulative'
        dsigma_all = dsigma_cum;
        n_time = size(dsigma_all, 2);
        time_list = 2:n_time;
        time_labels = arrayfun(@(t) sprintf('t%d - t1', t), time_list, 'UniformOutput', false);
    case 'incremental'
        dsigma_all = dsigma_inc;
        n_time = size(dsigma_all, 2);
        time_list = 2:n_time;
        time_labels = arrayfun(@(t) sprintf('t%d - t%d', t, t-1), time_list, 'UniformOutput', false);
    otherwise
        error('mode_type must be cumulative or incremental.');
end

drho_all = -dsigma_all ./ (sigma0^2);
neg_all = max(-drho_all, 0);

xq = linspace(x_all(1), x_all(2), nxg);
yq = linspace(y_all(1), y_all(2), nyg);
zq = linspace(z_all(1), z_all(2), nzg);
[Xq, Yq, Zq] = meshgrid(xq, yq, zq);

fprintf('Preparing 3D grids...\n');
V_all = cell(numel(time_list), 1);
all_vals = [];

for k = 1:numel(time_list)
    tt = time_list(k);
    neg = neg_all(:,tt);
    F = scatteredInterpolant(x, y, z, neg, 'natural', 'none');
    V = F(Xq, Yq, Zq);
    V = smooth3_nan(V, smooth_window);
    V_all{k} = V;
    vals = V(isfinite(V) & V > 0);
    all_vals = [all_vals; vals(:)]; %#ok<AGROW>
end

if isempty(all_vals)
    error('No positive low-resistivity anomaly values to plot.');
end

v_cap = prctile(all_vals, cap_percentile);
iso_level = prctile(all_vals, iso_percentile);
core_level = prctile(all_vals, core_percentile);

fprintf('global iso_level = %.6e, core_level = %.6e, cap = %.6e\n', ...
    iso_level, core_level, v_cap);

%% Figure 1: panel overview
n_plot = numel(time_list);
n_cols = 5;
n_rows = ceil(n_plot / n_cols);

fig = figure('Color','w','Position',[20 30 1600 820]);

for k = 1:n_plot
    V = V_all{k};
    Vcap = V;
    Vcap(Vcap > v_cap) = v_cap;

    subplot(n_rows, n_cols, k);
    hold on;

    draw_one_isosurface(Xq, Yq, Zq, Vcap, iso_level, core_level);
    plot3(xin, yin, zin, 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'y');
    draw_box(x_all, y_all, z_all);

    xlabel('x');
    ylabel('y');
    zlabel('z');
    xlim(x_all);
    ylim(y_all);
    zlim(z_all);
    grid on;
    box on;
    axis vis3d;
    daspect([1 1 0.65]);
    view(38, 22);
    camlight headlight;
    lighting gouraud;
    title(time_labels{k});
    hold off;
end

sgtitle(sprintf('3D time-lapse EIDORS low-resistivity anomaly: %s', variant_name), ...
    'Interpreter', 'none');

out_panel = fullfile(out_dir, 'rbf_tilt_ridge_3d_timelapse_panels.png');
print(fig, out_panel, '-dpng', '-r300');
fprintf('Saved figure: %s\n', out_panel);

%% Individual frames and GIF
frame_files = strings(n_plot, 1);

for k = 1:n_plot
    V = V_all{k};
    Vcap = V;
    Vcap(Vcap > v_cap) = v_cap;

    figk = figure('Color','w','Position',[100 80 950 780]);
    hold on;

    draw_one_isosurface(Xq, Yq, Zq, Vcap, iso_level, core_level);
    plot3(xin, yin, zin, 'kp', 'MarkerSize', 16, 'MarkerFaceColor', 'y');
    text(xin+0.03, yin+0.03, zin+0.02, 'injection', 'FontSize', 10, 'FontWeight', 'bold');
    draw_box(x_all, y_all, z_all);

    if isfield(fmdl, 'electrode')
        for i = 1:numel(fmdl.electrode)
            en = fmdl.electrode(i).nodes;
            if ~isempty(en)
                ep = mean(nodes(en,:), 1);
                plot3(ep(1), ep(2), ep(3), 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'w');
            end
        end
    end

    xlabel('x / m');
    ylabel('y / m');
    zlabel('z / m');
    xlim(x_all);
    ylim(y_all);
    zlim(z_all);
    grid on;
    box on;
    axis vis3d;
    daspect([1 1 0.65]);
    view(38, 22);
    camlight headlight;
    lighting gouraud;
    title(sprintf('3D EIDORS low-resistivity anomaly: %s', time_labels{k}));
    hold off;

    frame_files(k) = fullfile(out_dir, sprintf('rbf_tilt_ridge_3d_t%02d.png', time_list(k)));
    print(figk, char(frame_files(k)), '-dpng', '-r220');

    if make_gif
        frame = getframe(figk);
        [A, map] = rgb2ind(frame2im(frame), 256);
        if k == 1
            imwrite(A, map, gif_name, 'gif', 'LoopCount', inf, 'DelayTime', 0.7);
        else
            imwrite(A, map, gif_name, 'gif', 'WriteMode', 'append', 'DelayTime', 0.7);
        end
    end

    close(figk);
end

if make_gif
    fprintf('Saved GIF: %s\n', gif_name);
end

save(fullfile(filepath1, 'rbf_tilt_ridge_3d_timelapse.mat'), ...
    'V_all', 'Xq', 'Yq', 'Zq', 'iso_level', 'core_level', 'v_cap', ...
    'xq', 'yq', 'zq', 'time_list', 'time_labels', ...
    'variant_name', 'out_panel', 'frame_files', 'gif_name', '-v7.3');

fprintf('Saved: %s\n', fullfile(filepath1, 'rbf_tilt_ridge_3d_timelapse.mat'));

function draw_one_isosurface(Xq, Yq, Zq, Vcap, iso_level, core_level)
    p = patch(isosurface(Xq, Yq, Zq, Vcap, iso_level));
    if ~isempty(p.Vertices)
        isonormals(Xq, Yq, Zq, Vcap, p);
        set(p, 'FaceColor', [0.00 0.45 0.95], ...
               'EdgeColor', 'none', ...
               'FaceAlpha', 0.72);
    end

    p2 = patch(isosurface(Xq, Yq, Zq, Vcap, core_level));
    if ~isempty(p2.Vertices)
        isonormals(Xq, Yq, Zq, Vcap, p2);
        set(p2, 'FaceColor', [0.00 0.95 0.85], ...
                'EdgeColor', 'none', ...
                'FaceAlpha', 0.55);
    end
end

function B = smooth3_nan(A, n)
    if nargin < 2
        n = 3;
    end
    K = ones(n, n, n);
    ok = isfinite(A);
    A0 = A;
    A0(~ok) = 0;
    W = convn(double(ok), K, 'same');
    B = convn(A0, K, 'same') ./ max(W, eps);
    B(W == 0) = NaN;
end

function draw_box(x_all, y_all, z_all)
    x1 = x_all(1); x2 = x_all(2);
    y1 = y_all(1); y2 = y_all(2);
    z1 = z_all(1); z2 = z_all(2);

    plot3([x1 x2 x2 x1 x1], [y1 y1 y2 y2 y1], [z1 z1 z1 z1 z1], 'k-', 'LineWidth', 0.6);
    plot3([x1 x2 x2 x1 x1], [y1 y1 y2 y2 y1], [z2 z2 z2 z2 z2], 'k-', 'LineWidth', 0.6);
    plot3([x1 x1], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.6);
    plot3([x2 x2], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.6);
    plot3([x2 x2], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.6);
    plot3([x1 x1], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.6);
end
