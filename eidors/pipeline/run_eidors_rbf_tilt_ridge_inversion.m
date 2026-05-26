%% run_eidors_rbf_tilt_ridge_inversion.m
% Tilted ridge RBF inversion.
%
% This is an algorithmic variant designed to recover an inclined grouting
% path from inversion values, not a plotting trick.
%
% Difference from local tilted RBF dictionary:
%   Previous bases were local blobs on candidate tilted planes, so many blobs
%   could still combine into a nearly horizontal line.
%   Here each basis is an inclined ridge segment in the y-z section:
%
%       z = z0 + slope_y * (y-y0) + slope_x * (x-x0)
%
%   with long support along the inclined path and thin support normal to it.
%
% No COMSOL truth is used in the inversion. The candidate positive slopes
% are a directional prior on possible upward migration from the injection
% horizon; adjust slope_y_list if the expected migration direction differs.

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

variant_name = 'rbf_tilt_ridge_hp2e-3_l1p1e-2';
output_name = ['eidors_diff_result_', variant_name, '.mat'];

%% Algorithm parameters
lambda_rel = 2e-3;
alpha_rel = 1.1e-2;
max_iter = 2000;
tol = 1e-6;

nx_basis = 12;
ny_basis = 10;

sigma_x = 0.16;       % lateral width across x
sigma_y_len = 0.34;   % length along y direction
sigma_z_norm = 0.040; % thickness normal to inclined ridge
rbf_cutoff = 0.08;

% Injection/monitoring horizon, not COMSOL truth.
x0 = 1.0;
y0 = 1.0;
z0 = -0.27;
z_allowed = [-0.42, -0.08];

% Candidate upward-in-y inclined paths. Removing 0 prevents the solution from
% falling back to a purely horizontal layer.
slope_x_list = [-0.06, 0, 0.06];
slope_y_list = [0.10, 0.18, 0.26, 0.34];

%% Load data
load(fullfile(filepath1, 'small_fmdl_with_stim.mat'), ...
    'fmdl', 'meas_info', 'd_aU');
load(fullfile(filepath1, 'small_jacobian.mat'), 'J', 'sigma0');

rho0 = 1 / sigma0;
n_time = size(d_aU, 2);
n_elem = size(fmdl.elems, 1);

nodes = fmdl.nodes;
elems = fmdl.elems;
elem_center = ...
    (nodes(elems(:,1), :) + ...
     nodes(elems(:,2), :) + ...
     nodes(elems(:,3), :) + ...
     nodes(elems(:,4), :)) / 4;

fprintf('Variant: %s\n', variant_name);
fprintf('J size = %d x %d\n', size(J,1), size(J,2));
fprintf('d_aU size = %d x %d\n', size(d_aU,1), size(d_aU,2));
fprintf('allowed z = %.3f ~ %.3f m\n', z_allowed(1), z_allowed(2));
fprintf('slope_y candidates: '); fprintf('%.2f ', slope_y_list); fprintf('\n');

if size(J,1) ~= size(d_aU,1) || size(J,2) ~= n_elem
    error('J size is inconsistent with d_aU or fmdl.');
end

%% Build tilted ridge dictionary
[M, basis_info] = build_tilt_ridge_dictionary( ...
    elem_center, nx_basis, ny_basis, ...
    sigma_x, sigma_y_len, sigma_z_norm, rbf_cutoff, ...
    x0, y0, z0, z_allowed, slope_x_list, slope_y_list);

n_basis = size(M, 2);
fprintf('Tilted ridge basis count = %d\n', n_basis);
fprintf('M size = %d x %d, nnz = %d\n', size(M,1), size(M,2), nnz(M));

Jb = J * M;

col_scale = sqrt(sum(Jb.^2, 1))';
col_scale(col_scale <= eps) = 1;
Jbn = Jb ./ col_scale';

lambda = lambda_rel * normest(Jbn);
alpha_base = max(abs(Jbn' * (d_aU(:,end) - d_aU(:,1))));
alpha = alpha_rel * alpha_base;

fprintf('lambda_rel = %.6e, lambda = %.6e\n', lambda_rel, lambda);
fprintf('alpha_rel = %.6e, alpha = %.6e\n', alpha_rel, alpha);

%% Cumulative inversion
coef_cum = zeros(n_basis, n_time);
dsigma_cum = zeros(n_elem, n_time);
img_cum = cell(n_time, 1);
fit_info_cum = repmat(struct('time', [], 'sign_used', [], 'residual', [], ...
                             'rel_residual', [], 'iterations', [], 'nnz_coef', [], ...
                             'mean_slope_x', [], 'mean_slope_y', []), n_time, 1);

vh = d_aU(:,1);

for t = 2:n_time
    dv = d_aU(:,t) - vh;

    fprintf('\nTilt-ridge RBF cumulative inversion: t%d - t1\n', t);

    [c, info] = solve_sparse_nonnegative_with_sign_check( ...
        Jbn, dv, col_scale, lambda, alpha, max_iter, tol);

    dm = M * c;

    coef_cum(:,t) = c;
    dsigma_cum(:,t) = dm;
    fit_info_cum(t).time = t;
    fit_info_cum(t).sign_used = info.sign_used;
    fit_info_cum(t).residual = info.residual;
    fit_info_cum(t).rel_residual = info.rel_residual;
    fit_info_cum(t).iterations = info.iterations;
    fit_info_cum(t).nnz_coef = nnz(c > 0);

    [msx, msy] = weighted_slopes(c, basis_info);
    fit_info_cum(t).mean_slope_x = msx;
    fit_info_cum(t).mean_slope_y = msy;

    img = mk_image(fmdl, sigma0);
    img.elem_data = dm;
    img_cum{t} = img;

    fprintf('sign_used = %+d, rel_residual = %.6e, iterations = %d, nnz_coef = %d\n', ...
        info.sign_used, info.rel_residual, info.iterations, nnz(c > 0));
    fprintf('mean slopes: sx = %.3f, sy = %.3f\n', msx, msy);
    fprintf('coef range = %.6e ~ %.6e, dsigma range = %.6e ~ %.6e S/m\n', ...
        min(c), max(c), min(dm), max(dm));
end

%% Incremental inversion
coef_inc = zeros(n_basis, n_time);
dsigma_inc = zeros(n_elem, n_time);
img_inc = cell(n_time, 1);
fit_info_inc = fit_info_cum;

for t = 2:n_time
    dv = d_aU(:,t) - d_aU(:,t-1);

    fprintf('\nTilt-ridge RBF incremental inversion: t%d - t%d\n', t, t-1);

    [c, info] = solve_sparse_nonnegative_with_sign_check( ...
        Jbn, dv, col_scale, lambda, alpha, max_iter, tol);

    dm = M * c;

    coef_inc(:,t) = c;
    dsigma_inc(:,t) = dm;
    fit_info_inc(t).time = t;
    fit_info_inc(t).sign_used = info.sign_used;
    fit_info_inc(t).residual = info.residual;
    fit_info_inc(t).rel_residual = info.rel_residual;
    fit_info_inc(t).iterations = info.iterations;
    fit_info_inc(t).nnz_coef = nnz(c > 0);

    [msx, msy] = weighted_slopes(c, basis_info);
    fit_info_inc(t).mean_slope_x = msx;
    fit_info_inc(t).mean_slope_y = msy;

    img = mk_image(fmdl, sigma0);
    img.elem_data = dm;
    img_inc{t} = img;

    fprintf('sign_used = %+d, rel_residual = %.6e, iterations = %d, nnz_coef = %d\n', ...
        info.sign_used, info.rel_residual, info.iterations, nnz(c > 0));
    fprintf('mean slopes: sx = %.3f, sy = %.3f\n', msx, msy);
end

save(fullfile(filepath1, output_name), ...
    'fmdl', 'img_cum', 'img_inc', ...
    'dsigma_cum', 'dsigma_inc', ...
    'coef_cum', 'coef_inc', ...
    'sigma0', 'rho0', 'd_aU', 'meas_info', ...
    'J', 'Jb', 'Jbn', 'M', 'basis_info', ...
    'lambda', 'lambda_rel', 'alpha', 'alpha_rel', 'col_scale', ...
    'nx_basis', 'ny_basis', ...
    'sigma_x', 'sigma_y_len', 'sigma_z_norm', 'rbf_cutoff', ...
    'x0', 'y0', 'z0', 'z_allowed', 'slope_x_list', 'slope_y_list', ...
    'fit_info_cum', 'fit_info_inc', ...
    'variant_name', 'max_iter', 'tol', '-v7.3');

fprintf('\nSaved tilt-ridge RBF inversion result:\n%s\n', fullfile(filepath1, output_name));

%% Local functions

function [M, info] = build_tilt_ridge_dictionary(xyz, nx, ny, sigma_x, sigma_y_len, sigma_z_norm, cutoff, x0, y0, z0, z_allowed, slope_x_list, slope_y_list)
    x = xyz(:,1);
    y = xyz(:,2);
    z = xyz(:,3);

    margin_x = 0.06 * range(x);
    margin_y = 0.06 * range(y);
    cx = linspace(min(x)+margin_x, max(x)-margin_x, nx);
    cy = linspace(min(y)+margin_y, max(y)-margin_y, ny);

    rows = {};
    cols = {};
    vals = {};

    info = struct('cx', [], 'cy', [], 'slope_x', [], 'slope_y', []);
    col_id = 0;

    for isx = 1:numel(slope_x_list)
        slope_x = slope_x_list(isx);
        for isy = 1:numel(slope_y_list)
            slope_y = slope_y_list(isy);
            for ix = 1:numel(cx)
                for iy = 1:numel(cy)
                    z_plane_at_center = z0 + slope_x * (cx(ix)-x0) + slope_y * (cy(iy)-y0);
                    if z_plane_at_center < z_allowed(1) || z_plane_at_center > z_allowed(2)
                        continue;
                    end

                    z_plane = z0 + slope_x * (x-x0) + slope_y * (y-y0);
                    dx = (x - cx(ix)) / sigma_x;
                    dy = (y - cy(iy)) / sigma_y_len;
                    dz = (z - z_plane) / sigma_z_norm;

                    v = exp(-0.5 * (dx.^2 + dy.^2 + dz.^2));
                    keep = v >= cutoff & z_plane >= z_allowed(1) & z_plane <= z_allowed(2);

                    if ~any(keep)
                        continue;
                    end

                    col_id = col_id + 1;
                    v = v / max(v);

                    rows{end+1} = find(keep); %#ok<AGROW>
                    cols{end+1} = col_id * ones(nnz(keep), 1); %#ok<AGROW>
                    vals{end+1} = v(keep); %#ok<AGROW>

                    info.cx(col_id,1) = cx(ix);
                    info.cy(col_id,1) = cy(iy);
                    info.slope_x(col_id,1) = slope_x;
                    info.slope_y(col_id,1) = slope_y;
                end
            end
        end
    end

    M = sparse(vertcat(rows{:}), vertcat(cols{:}), vertcat(vals{:}), size(xyz,1), col_id);
end

function [sx, sy] = weighted_slopes(c, info)
    w = c(:);
    if sum(w) <= eps
        sx = NaN;
        sy = NaN;
        return;
    end
    sx = sum(info.slope_x(:) .* w) / sum(w);
    sy = sum(info.slope_y(:) .* w) / sum(w);
end

function [dm, info] = solve_sparse_nonnegative_with_sign_check(A, dv, col_scale, lambda, alpha, max_iter, tol)
    [x1, info1] = projected_fista_elastic_net(A, dv, lambda, alpha, max_iter, tol);
    res1 = norm(A * x1 - dv);

    [x2, info2] = projected_fista_elastic_net(-A, dv, lambda, alpha, max_iter, tol);
    res2 = norm((-A) * x2 - dv);

    if res2 < res1
        x = x2;
        info = info2;
        info.sign_used = -1;
        info.residual = res2;
    else
        x = x1;
        info = info1;
        info.sign_used = 1;
        info.residual = res1;
    end

    dm = x ./ col_scale;
    dm(dm < 0) = 0;
    info.rel_residual = info.residual / max(norm(dv), eps);
end

function [x, info] = projected_fista_elastic_net(A, b, lambda, alpha, max_iter, tol)
    n = size(A, 2);
    x = zeros(n, 1);
    y = x;
    tk = 1;

    L = normest(A)^2 + lambda^2;
    step = 1 / max(L, eps);
    prev_obj = inf;

    for iter = 1:max_iter
        grad = A' * (A * y - b) + lambda^2 * y;
        x_new = max(0, y - step * grad - step * alpha);

        tk_new = (1 + sqrt(1 + 4 * tk^2)) / 2;
        y = x_new + ((tk - 1) / tk_new) * (x_new - x);

        r = A * x_new - b;
        obj = 0.5 * (r' * r) + 0.5 * lambda^2 * (x_new' * x_new) + alpha * sum(x_new);

        if abs(prev_obj - obj) <= tol * max(1, prev_obj)
            x = x_new;
            break;
        end

        x = x_new;
        tk = tk_new;
        prev_obj = obj;
    end

    info.iterations = iter;
    info.objective = obj;
end
