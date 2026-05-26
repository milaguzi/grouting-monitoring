%% plot_rbf_tilt_ridge_3d_anomaly.m
% 3D visualization of the current RBF tilt-ridge inversion result.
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
time_to_plot = [];  % [] means use final time

nxg = 110;
nyg = 110;
nzg = 70;

iso_percentile = 72;   % lower = larger anomaly body
cap_percentile = 99;
smooth_window = 3;

xin = 1.0;
yin = 1.0;
zin = -0.30;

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
        if isempty(time_to_plot)
            tt = size(dsigma_all, 2);
        else
            tt = time_to_plot;
        end
        time_label = sprintf('t%d - t1', tt);
    case 'incremental'
        dsigma_all = dsigma_inc;
        if isempty(time_to_plot)
            tt = size(dsigma_all, 2);
        else
            tt = time_to_plot;
        end
        time_label = sprintf('t%d - t%d', tt, tt-1);
    otherwise
        error('mode_type must be cumulative or incremental.');
end

drho = -dsigma_all(:,tt) ./ (sigma0^2);
neg = max(-drho, 0);

fprintf('Variant: %s\n', variant_name);
fprintf('Plotting %s\n', time_label);
fprintf('negative drho magnitude range = %.6e ~ %.6e\n', min(neg), max(neg));

xq = linspace(x_all(1), x_all(2), nxg);
yq = linspace(y_all(1), y_all(2), nyg);
zq = linspace(z_all(1), z_all(2), nzg);
[Xq, Yq, Zq] = meshgrid(xq, yq, zq);

F = scatteredInterpolant(x, y, z, neg, 'natural', 'none');
V = F(Xq, Yq, Zq);
V = smooth3_nan(V, smooth_window);

vals = V(isfinite(V) & V > 0);
if isempty(vals)
    error('No positive low-resistivity anomaly values to plot.');
end

v_cap = prctile(vals, cap_percentile);
Vcap = V;
Vcap(Vcap > v_cap) = v_cap;

iso_level = prctile(vals, iso_percentile);
fprintf('iso_level = %.6e, cap = %.6e\n', iso_level, v_cap);

fig = figure('Color','w','Position',[60 40 1100 850]);
hold on;

p = patch(isosurface(Xq, Yq, Zq, Vcap, iso_level));
isonormals(Xq, Yq, Zq, Vcap, p);
set(p, 'FaceColor', [0.00 0.45 0.95], ...
       'EdgeColor', 'none', ...
       'FaceAlpha', 0.78);

% Add a stronger core surface.
core_level = prctile(vals, 88);
p2 = patch(isosurface(Xq, Yq, Zq, Vcap, core_level));
isonormals(Xq, Yq, Zq, Vcap, p2);
set(p2, 'FaceColor', [0.00 0.95 0.85], ...
        'EdgeColor', 'none', ...
        'FaceAlpha', 0.55);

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
title(sprintf('3D EIDORS low-resistivity anomaly: %s, %s', variant_name, time_label), ...
    'Interpreter', 'none');

hold off;

out_png = fullfile(out_dir, 'rbf_tilt_ridge_3d_anomaly.png');
print(fig, out_png, '-dpng', '-r300');
fprintf('Saved figure: %s\n', out_png);

save(fullfile(filepath1, 'rbf_tilt_ridge_3d_anomaly.mat'), ...
    'V', 'Vcap', 'Xq', 'Yq', 'Zq', 'iso_level', 'core_level', ...
    'xq', 'yq', 'zq', 'tt', 'time_label', 'variant_name', 'out_png', '-v7.3');

fprintf('Saved: %s\n', fullfile(filepath1, 'rbf_tilt_ridge_3d_anomaly.mat'));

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
