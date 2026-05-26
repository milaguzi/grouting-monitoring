%% plot_comsol_truth_vs_eidors_sections.m
% Compare COMSOL truth fields with EIDORS inversion on the same sections.
%
% This script does not use the fracture path as an inversion prior. It uses
% COMSOL R or dl.Se only as ground truth for validation after inversion.
%
% Figures:
%   each section has 2 rows x N columns
%   row 1: COMSOL truth change
%   row 2: EIDORS reconstructed drho

clear;
clc;

filepath1 = 'D:\new_modle\';
model_name = 'zy_1_1new.mph';
% Change this to compare a parameter-test result, for example:
%   'eidors_diff_result_laplace_hp1e-3.mat'
%   'eidors_diff_result_laplace_hp5e-4.mat'
%   'eidors_diff_result_noser_hp1e-3.mat'
eidors_result_name = 'eidors_diff_result_laplace_hp1e-3.mat';

cd(filepath1)

%% 1. Settings

truth_expr = 'R';       % use 'R' for resistivity truth, or 'dl.Se' for effective saturation
mode_type = 'cumulative';
negative_focus = true;  % compare grouting low-resistivity zones with a negative-focused color scale

x0 = 1.0;
y0 = 1.0;
z0 = -0.30;

nxg = 180;
nyg = 180;
nzg = 150;

tol_x = 0.06;
tol_y = 0.06;
tol_z = 0.05;

%% 2. Load COMSOL model and EIDORS result

fprintf('Loading COMSOL model: %s\n', fullfile(filepath1, model_name));
model = mphload(fullfile(filepath1, model_name), 'Model');

fprintf('Loading EIDORS result: %s\n', fullfile(filepath1, eidors_result_name));
load(fullfile(filepath1, eidors_result_name), ...
    'fmdl', 'dsigma_cum', 'dsigma_inc', 'sigma0', 'rho0');

switch lower(mode_type)
    case 'cumulative'
        dsigma_all = dsigma_cum;
        n_time = size(dsigma_all, 2);
        time_list = 2:n_time;
        time_labels = arrayfun(@(t) sprintf('t%d - t1', t), ...
                               time_list, 'UniformOutput', false);
    case 'incremental'
        dsigma_all = dsigma_inc;
        n_time = size(dsigma_all, 2);
        time_list = 2:n_time;
        time_labels = arrayfun(@(t) sprintf('t%d - t%d', t, t-1), ...
                               time_list, 'UniformOutput', false);
    otherwise
        error('mode_type must be cumulative or incremental.');
end

n_plot = numel(time_list);

%% 3. Prepare EIDORS element-center data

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

drho_all = -dsigma_all ./ (sigma0^2);

fprintf('EIDORS elem center range:\n');
fprintf('x %.4f ~ %.4f, y %.4f ~ %.4f, z %.4f ~ %.4f\n', ...
    x_all(1), x_all(2), y_all(1), y_all(2), z_all(1), z_all(2));
fprintf('EIDORS drho range = %.6e ~ %.6e Ohm*m\n', ...
    min(drho_all(:)), max(drho_all(:)));

%% 4. Common section grids

% x = x0 section: y-z plane
yq1 = linspace(y_all(1), y_all(2), nyg);
zq1 = linspace(z_all(1), z_all(2), nzg);
[Yq1, Zq1] = meshgrid(yq1, zq1);
Xq1 = x0 + zeros(size(Yq1));

% y = y0 section: x-z plane
xq2 = linspace(x_all(1), x_all(2), nxg);
zq2 = linspace(z_all(1), z_all(2), nzg);
[Xq2, Zq2] = meshgrid(xq2, zq2);
Yq2 = y0 + zeros(size(Xq2));

% z = z0 section: x-y plane
xq3 = linspace(x_all(1), x_all(2), nxg);
yq3 = linspace(y_all(1), y_all(2), nyg);
[Xq3, Yq3] = meshgrid(xq3, yq3);
Zq3 = z0 + zeros(size(Xq3));

sections = struct([]);
sections(1).name = sprintf('x = %.2f m', x0);
sections(1).coord = [Xq1(:)'; Yq1(:)'; Zq1(:)'];
sections(1).A = Yq1;
sections(1).B = Zq1;
sections(1).xlabel = 'y / m';
sections(1).ylabel = 'z / m';
sections(1).eidors_idx = abs(x - x0) <= tol_x;
sections(1).eidors_x = y;
sections(1).eidors_y = z;
sections(1).grid_x = Yq1;
sections(1).grid_y = Zq1;

sections(2).name = sprintf('y = %.2f m', y0);
sections(2).coord = [Xq2(:)'; Yq2(:)'; Zq2(:)'];
sections(2).A = Xq2;
sections(2).B = Zq2;
sections(2).xlabel = 'x / m';
sections(2).ylabel = 'z / m';
sections(2).eidors_idx = abs(y - y0) <= tol_y;
sections(2).eidors_x = x;
sections(2).eidors_y = z;
sections(2).grid_x = Xq2;
sections(2).grid_y = Zq2;

sections(3).name = sprintf('z = %.2f m', z0);
sections(3).coord = [Xq3(:)'; Yq3(:)'; Zq3(:)'];
sections(3).A = Xq3;
sections(3).B = Yq3;
sections(3).xlabel = 'x / m';
sections(3).ylabel = 'y / m';
sections(3).eidors_idx = abs(z - z0) <= tol_z;
sections(3).eidors_x = x;
sections(3).eidors_y = y;
sections(3).grid_x = Xq3;
sections(3).grid_y = Yq3;

%% 5. Read COMSOL truth fields and plot comparisons

comparison = struct();

for s = 1:numel(sections)
    sec = sections(s);
    fprintf('\nSection %s\n', sec.name);

    truth_raw = mphinterp(model, truth_expr, ...
        'coord', sec.coord, ...
        'solnum', 1:n_time);

    truth_raw = orient_interp_result(truth_raw, size(sec.coord, 2));
    truth0 = reshape(truth_raw(:,1), size(sec.A));

    truth_change = nan([size(sec.A), n_plot]);
    eidors_grid = nan([size(sec.A), n_plot]);

    for k = 1:n_plot
        tt = time_list(k);

        truth_t = reshape(truth_raw(:,tt), size(sec.A));

        if strcmpi(truth_expr, 'R')
            truth_change(:,:,k) = truth_t - truth0;
            truth_label = 'COMSOL \DeltaR';
        else
            truth_change(:,:,k) = truth_t - truth0;
            truth_label = ['COMSOL \Delta', truth_expr];
        end

        idx = sec.eidors_idx & ~isnan(drho_all(:,tt));
        if sum(idx) >= 10
            F = scatteredInterpolant(sec.eidors_x(idx), sec.eidors_y(idx), ...
                                     drho_all(idx,tt), 'natural', 'none');
            eidors_grid(:,:,k) = F(sec.grid_x, sec.grid_y);
        end

        fprintf('%s: truth %.3e~%.3e, eidors %.3e~%.3e, EIDORS points=%d\n', ...
            time_labels{k}, ...
            min(truth_change(:,:,k), [], 'all', 'omitnan'), ...
            max(truth_change(:,:,k), [], 'all', 'omitnan'), ...
            min(eidors_grid(:,:,k), [], 'all', 'omitnan'), ...
            max(eidors_grid(:,:,k), [], 'all', 'omitnan'), ...
            sum(idx));
    end

    comparison(s).section = sec.name;
    comparison(s).truth_expr = truth_expr;
    comparison(s).truth_change = truth_change;
    comparison(s).eidors_drho = eidors_grid;
    comparison(s).time_labels = time_labels;

    truth_vals = truth_change(~isnan(truth_change));
    eidors_vals = eidors_grid(~isnan(eidors_grid));

    if negative_focus
        truth_clim = percentile_negative(truth_vals, 2);
        eidors_clim = percentile_negative(eidors_vals, 2);
    else
        truth_clim = percentile_symmetric(truth_vals, 98);
        eidors_clim = percentile_symmetric(eidors_vals, 98);
    end

    plots_per_page = 5;
    n_pages = ceil(n_plot / plots_per_page);

    for page = 1:n_pages
        k1 = (page - 1) * plots_per_page + 1;
        k2 = min(page * plots_per_page, n_plot);
        page_ids = k1:k2;
        n_page = numel(page_ids);

        fig_w = max(1300, 310 * n_page);
        figure('Color','w','Position',[40 40 fig_w 760]);

        for kk = 1:n_page
            k = page_ids(kk);

            subplot(2, n_page, kk);
            imagesc(sec.A(1,:), sec.B(:,1), truth_change(:,:,k));
            axis xy equal tight;
            colormap(gca, parula);
            caxis(truth_clim);
            colorbar;
            xlabel(sec.xlabel);
            ylabel(sec.ylabel);
            title([truth_label, ', ', time_labels{k}]);

            hold on;
            mark_inlet_on_section(sec.name, x0, y0, z0);
            hold off;

            subplot(2, n_page, n_page + kk);
            imagesc(sec.A(1,:), sec.B(:,1), eidors_grid(:,:,k));
            axis xy equal tight;
            colormap(gca, parula);
            caxis(eidors_clim);
            colorbar;
            xlabel(sec.xlabel);
            ylabel(sec.ylabel);
            title(['EIDORS \Delta\rho, ', time_labels{k}]);

            hold on;
            mark_inlet_on_section(sec.name, x0, y0, z0);
            hold off;
        end

        sgtitle(sprintf('Truth vs EIDORS: %s, page %d/%d', sec.name, page, n_pages));
    end
end

save(fullfile(filepath1, 'comsol_truth_vs_eidors_sections.mat'), ...
    'comparison', 'truth_expr', 'mode_type', 'time_list', 'time_labels', ...
    'x0', 'y0', 'z0', '-v7.3');

fprintf('\nSaved: %s\n', fullfile(filepath1, 'comsol_truth_vs_eidors_sections.mat'));

%% Local helpers

function data = orient_interp_result(raw, n_points)
    if isvector(raw)
        data = raw(:);
    elseif size(raw, 1) == n_points
        data = raw;
    elseif size(raw, 2) == n_points
        data = raw';
    else
        error('Unexpected mphinterp result size: %d x %d for %d points.', ...
              size(raw,1), size(raw,2), n_points);
    end
end

function clim = percentile_symmetric(vals, pct)
    vals = vals(isfinite(vals));
    if isempty(vals)
        clim = [-1, 1];
        return;
    end

    vmax = prctile(abs(vals), pct);
    if ~isfinite(vmax) || vmax <= 0
        vmax = max(abs(vals));
    end

    if ~isfinite(vmax) || vmax <= 0
        vmax = 1;
    end

    clim = [-vmax, vmax];
end

function clim = percentile_negative(vals, pct)
    vals = vals(isfinite(vals));
    neg_vals = vals(vals < 0);

    if isempty(neg_vals)
        clim = percentile_symmetric(vals, 98);
        return;
    end

    vmin = prctile(neg_vals, pct);

    if ~isfinite(vmin) || vmin >= 0
        vmin = min(neg_vals);
    end

    clim = [vmin, 0];
end

function mark_inlet_on_section(section_name, x0, y0, z0)
    if startsWith(section_name, 'x =')
        plot(y0, z0, 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'y');
    elseif startsWith(section_name, 'y =')
        plot(x0, z0, 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'y');
    elseif startsWith(section_name, 'z =')
        plot(x0, y0, 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'y');
    end
end
