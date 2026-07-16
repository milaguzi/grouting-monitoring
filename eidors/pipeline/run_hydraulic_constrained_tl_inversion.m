function result = run_hydraulic_constrained_tl_inversion(config)
%RUN_HYDRAULIC_CONSTRAINED_TL_INVERSION Hydraulic-prior soft constrained TL ERT.
%
% This implementation does NOT use COMSOL saturation as an inversion prior.
% Hydraulic influence is estimated from engineering parameters, converted to
% spatial weights, and applied as a soft regularization term:
%
%   min ||dv - J*P*dm||^2 + lambda^2 ||W_fine(t)*P*dm||^2
%
% where P is a fixed coarse2fine parameter map and W_fine(t) comes from the
% hydraulic influence probability field.
%
% 本函数对应你的最终反演主线：
%   1. 固定 COMSOL/EIDORS 细正演网格，保证电场计算精度；
%   2. 使用 fixed-54 二极装置的电位差响应做相邻时刻差分；
%   3. 用工程水力半径和裂隙几何构造 P_h(t)，而不是直接使用 dl.Se；
%   4. 每个时刻动态构造 coarse2fine=P(t)，把反演未知量降到几十个；
%   5. 求解少量参数 dm，再映射回 35912 个细单元显示。

if nargin < 1 || isempty(config)
    config = default_config();
else
    config = merge_defaults(config, default_config());
end

ensure_eidors();
addpath(fileparts(mfilename('fullpath')));

F = load(config.eidors_file, 'fmdl', 'elec_dom_all');
S = load(config.forward_file, 'd_aU', 'meas_info', 'remote_B0');
[fmdl, elec_dom_all] = build_polepole_protocol(F.fmdl, F.elec_dom_all, S);

% data_all 每一列是一个时间点的固定 B=54 二极装置电位响应。
% 后面不直接反演绝对电位，而是反演相邻时刻的电位差变化。
data_all = S.d_aU;
time_vec = config.time_vec(:)';
if size(data_all, 2) ~= numel(time_vec)
    error('data_all has %d time columns, but time_vec has %d values.', ...
        size(data_all,2), numel(time_vec));
end

elem_centers = calc_elem_centers(fmdl);
n_elem = size(elem_centers, 1);
P_fixed = build_fixed_parameter_map(elem_centers, config.coarse_dims);

% r_t 是每个时刻的水力影响半径，后续用于决定前缘环带位置。
r_t = calc_hydraulic_radius(config.hydraulic, time_vec);
sigma0 = estimate_uniform_background(fmdl, data_all(:,1));
img0 = mk_image(fmdl, sigma0);
v0 = get_measurements(fwd_solve(img0));
J0 = calc_jacobian(img0);
lambda_fixed = config.lambda_rel * normest(J0 * P_fixed);

time_indices = config.time_indices(:)';
if any(time_indices < 2 | time_indices > numel(time_vec))
    error('time_indices must be between 2 and %d.', numel(time_vec));
end

fprintf('Hydraulic-prior softly constrained time-lapse ERT inversion\n');
fprintf('fine elements=%d, measurements=%d\n', n_elem, size(data_all,1));
fprintf('time_indices=%s, sigma0=%.6e S/m\n', mat2str(time_indices), sigma0);

dm_all = cell(numel(time_vec), 1);
dsigma_all = zeros(n_elem, numel(time_vec));
sigma_all = sigma0 * ones(n_elem, numel(time_vec));
P_h_all = zeros(n_elem, numel(time_vec));
w_all = zeros(n_elem, numel(time_vec));
P_all = cell(numel(time_vec), 1);
n_param_by_time = nan(numel(time_vec), 1);
lambda_by_time = nan(numel(time_vec), 1);
img_all = cell(numel(time_vec), 1);
history = cell(numel(time_vec), 1);

for t = time_indices
    % 相邻时刻差分：t2-t1, t3-t2, t4-t3, t5-t4。
    % 因此反演结果代表“这一时间段新增的电性变化”。
    dv = data_all(:,t) - data_all(:,t-1);
    prior_options_t = config.prior_options;
    prior_options_t.r_prev = r_t(t-1);
    [P_h, w] = build_hydraulic_prior(elem_centers, config.inj_point, ...
        r_t(t), prior_options_t);
    P_h_all(:,t) = P_h;
    w_all(:,t) = w;
    if config.dynamic_parameterization
        % 根据 P_h(t) 构造当前时刻的参数映射矩阵 P(t)。
        % front_locked 情况下，P(t) 只覆盖前缘环带，环带外没有自由度。
        [P, pinfo] = build_hydraulic_dynamic_parameter_map( ...
            elem_centers, P_h, r_t(t), config.dynamic_options);
    else
        P = P_fixed;
        pinfo = struct('n_inside_param', [], 'n_outside_param', [], ...
            'roi_count', [], 'threshold', []);
    end
    P_all{t} = P;
    n_param = size(P, 2);
    n_param_by_time(t) = n_param;
    [R, ~] = build_weighted_prior(P, w);
    % lambda 按当前 J*P 的谱范数缩放，使不同参数数量下正则化量级可比。
    lambda = config.lambda_rel * normest(J0 * P);
    if ~isfinite(lambda) || lambda <= 0
        lambda = lambda_fixed;
    end
    lambda_by_time(t) = lambda;

    c = zeros(n_param, 1);
    hist = repmat(empty_iteration(), config.max_outer, 1);
    fprintf('\nHydraulic TL inversion t%d-t%d, r=%.4g m, params=%d', ...
        t, t-1, r_t(t), n_param);
    if config.dynamic_parameterization
        fprintf(' (inside=%d, outside=%d, roi=%d, threshold=%.3g)', ...
            pinfo.n_inside_param, pinfo.n_outside_param, ...
            pinfo.roi_count, pinfo.threshold);
    end
    fprintf('\n');

    for iter = 1:config.max_outer
        % 当前粗参数 c 通过 P 映射成细单元电导率变化。
        % EIDORS 正演始终在细网格上完成。
        sigma = sigma0 + P * c;
        img = mk_image(fmdl, sigma);
        pred = get_measurements(fwd_solve(img)) - v0;
        residual = dv - pred;
        rel_residual = norm(residual) / max(norm(dv), eps);

        jac_tic = tic;
        J = calc_jacobian(img);
        JP = J * P;
        jac_seconds = toc(jac_tic);

        Aaug = [JP; lambda * R];
        rhs = [residual; -lambda * R * c];
        % 增广最小二乘：
        %   [J*P; lambda*R] step = [residual; -lambda*R*c]
        % 既拟合电位差数据，又惩罚不符合水力先验的参数变化。
        [step, flag, relres, lsqr_iter] = lsqr(Aaug, rhs, ...
            config.lsqr_tol, config.lsqr_max_iter);

        objective = 0.5 * (residual' * residual) + 0.5 * lambda^2 * norm(R * c)^2;
        step_scale = 1;
        accepted = false;
        trial_objective = objective;
        trial_rel_residual = rel_residual;
        for ls = 1:config.max_line_search
            % 线搜索保证每次更新不会让电导率变成非物理负值，
            % 同时要求目标函数下降。
            c_trial = c + step_scale * step;
            sigma_trial = sigma0 + P * c_trial;
            if min(sigma_trial) <= config.min_conductivity
                step_scale = step_scale * 0.5;
                continue;
            end
            trial_img = mk_image(fmdl, sigma_trial);
            trial_pred = get_measurements(fwd_solve(trial_img)) - v0;
            trial_residual = dv - trial_pred;
            trial_objective = 0.5 * (trial_residual' * trial_residual) + ...
                0.5 * lambda^2 * norm(R * c_trial)^2;
            trial_rel_residual = norm(trial_residual) / max(norm(dv), eps);
            if trial_objective < objective
                accepted = true;
                break;
            end
            step_scale = step_scale * 0.5;
        end

        if accepted
            relative_step = norm(P * (step_scale * step)) / max(norm(sigma), eps);
            relative_objective_change = abs(objective - trial_objective) / max(objective, eps);
            c = c_trial;
        else
            relative_step = 0;
            relative_objective_change = 0;
        end

        hist(iter) = pack_iteration(iter, objective, trial_objective, ...
            rel_residual, trial_rel_residual, relative_step, step_scale, ...
            accepted, jac_seconds, flag, relres, lsqr_iter);
        fprintf(['iter %d: rel_res=%.4e -> %.4e, obj=%.4e -> %.4e, ' ...
            'step=%.4e, scale=%.3f, J=%.2fs\n'], iter, rel_residual, ...
            trial_rel_residual, objective, trial_objective, relative_step, ...
            step_scale, jac_seconds);

        if ~accepted || rel_residual <= config.tol_residual || ...
                relative_step <= config.tol_step || ...
                relative_objective_change <= config.tol_objective
            break;
        end
    end

    dm_all{t} = c;
    % 保存细网格结果，后续三维绘图时再把电导率变化换算成电阻率变化。
    dsigma_all(:,t) = P * c;
    sigma_all(:,t) = sigma0 + dsigma_all(:,t);
    img_all{t} = mk_image(fmdl, sigma_all(:,t));
    history{t} = hist(1:iter);
end

result = struct('dm_all', {dm_all}, 'dsigma_all', dsigma_all, ...
    'sigma_all', sigma_all, 'img_all', {img_all}, 'history', {history}, ...
    'P_h_all', P_h_all, 'w_all', w_all, 'r_t', r_t, 'time_vec', time_vec, ...
    'time_indices', time_indices, 'P_all', {P_all}, ...
    'n_param_by_time', n_param_by_time, 'sigma0', sigma0, ...
    'lambda_by_time', lambda_by_time, ...
    'config', config, 'fmdl', fmdl, 'data_all', data_all, ...
    'meas_info', S.meas_info, 'remote_B0', S.remote_B0, ...
    'elec_dom_all', elec_dom_all);
save(config.output_file, '-v7.3', '-struct', 'result');
fprintf('\nSaved hydraulic constrained TL inversion:\n%s\n', config.output_file);
end

function config = default_config()
base_dir = 'D:\new_modle\bottom_connected_fixed54';
config = struct();
config.eidors_file = fullfile(base_dir, 'fine_mesh_fixed54_eidors.mat');
config.forward_file = fullfile(base_dir, 'forward_parametric_fixed54_polepole_cached_flow.mat');
config.output_file = fullfile(base_dir, 'eidors_fixed54_hydraulic_prior_tl.mat');
config.time_vec = [0 5 10 15 20];
config.time_indices = 2:5;
config.inj_point = [1.0 1.0 -0.16];
config.coarse_dims = [6 4 4];
config.dynamic_parameterization = true;
config.dynamic_options = struct('prob_threshold', 0.25, ...
    'outside_dims', [4 4 2], ...
    'small_inside_dims', [4 3 2], ...
    'medium_inside_dims', [5 4 2], ...
    'large_inside_dims', [6 5 2], ...
    'r_small', 0.18, ...
    'r_large', 0.32);
config.lambda_rel = 1e-2;
config.max_outer = 4;
config.max_line_search = 10;
config.lsqr_tol = 1e-5;
config.lsqr_max_iter = 200;
config.tol_residual = 1e-4;
config.tol_step = 1e-4;
config.tol_objective = 1e-5;
config.min_conductivity = 1e-6;
config.hydraulic = struct('model', 'volume_balance', ...
    'bf', 0.005, 'Q', [0 2e-4 5e-4 8e-4 1.2e-3], ...
    'eta', 0.6, 'r_min', 0.05, 'r_max', 1.2);
config.prior_options = struct('type', 'fracture_anisotropic', ...
    'frac_normal', [0 0 1], 'hf', 0.10, ...
    'eps', 0.05, 'w_min', 1, 'w_max', 15);
end

function config = merge_defaults(config, defaults)
names = fieldnames(defaults);
for i = 1:numel(names)
    name = names{i};
    if ~isfield(config, name) || isempty(config.(name))
        config.(name) = defaults.(name);
    end
end
end

function P = build_fixed_parameter_map(xyz, dims)
lo = min(xyz, [], 1);
hi = max(xyz, [], 1);
span = max(hi - lo, eps);
ijk = floor(bsxfun(@rdivide, bsxfun(@minus, xyz, lo), span) .* dims) + 1;
ijk = min(max(ijk, 1), dims);
raw = sub2ind(dims, ijk(:,1), ijk(:,2), ijk(:,3));
[~, ~, group] = unique(raw, 'stable');
P = sparse((1:size(xyz,1))', group, 1, size(xyz,1), max(group));
end

function [P, info] = build_hydraulic_dynamic_parameter_map(xyz, P_h, r_t, options)
threshold = get_opt(options, 'prob_threshold', 0.25);
roi = P_h >= threshold;
if ~any(roi)
    roi = P_h >= max(P_h) * 0.5;
end
group_xyz = parameter_group_coordinates(xyz, options);

outside_dims = get_opt(options, 'outside_dims', [4 4 2]);
if r_t < get_opt(options, 'r_small', 0.18)
    inside_dims = get_opt(options, 'small_inside_dims', [4 3 2]);
elseif r_t < get_opt(options, 'r_large', 0.32)
    inside_dims = get_opt(options, 'medium_inside_dims', [5 4 2]);
else
    inside_dims = get_opt(options, 'large_inside_dims', [6 5 2]);
end

n = size(xyz, 1);
group = zeros(n, 1);
next_id = 0;
outside = ~roi;
fix_outside_roi = get_opt(options, 'fix_outside_roi', false);
if any(outside) && ~fix_outside_roi
    [g_out, n_out] = grid_groups(group_xyz(outside,:), outside_dims);
    group(outside) = g_out;
    next_id = n_out;
else
    n_out = 0;
end

if any(roi)
    [g_in, n_in] = grid_groups(group_xyz(roi,:), inside_dims);
    group(roi) = next_id + g_in;
else
    n_in = 0;
end

active = group > 0;
if ~any(active)
    error('Dynamic parameter map has no active parameters.');
end
[~, ~, group_active] = unique(group(active), 'stable');
P = sparse(find(active), group_active, 1, n, max(group_active));
info = struct('roi_count', nnz(roi), 'threshold', threshold, ...
    'n_inside_param', n_in, 'n_outside_param', n_out, ...
    'inside_dims', inside_dims, 'outside_dims', outside_dims, ...
    'fix_outside_roi', fix_outside_roi);
end

function group_xyz = parameter_group_coordinates(xyz, options)
space = get_opt(options, 'group_space', 'global');
if ~strcmpi(space, 'fracture')
    group_xyz = xyz;
    return;
end

origin = get_opt(options, 'origin', mean(xyz, 1));
origin = reshape(double(origin), 1, 3);
n = get_opt(options, 'frac_normal', [0 0 1]);
n = normalize_row(n);

dir1 = get_opt(options, 'frac_dir1', []);
if isempty(dir1)
    helper = [1 0 0];
    if abs(dot(helper, n)) > 0.9
        helper = [0 1 0];
    end
    dir1 = helper - dot(helper, n) * n;
end
dir1 = normalize_row(dir1);
dir1 = normalize_row(dir1 - dot(dir1, n) * n);

dir2 = get_opt(options, 'frac_dir2', []);
if isempty(dir2)
    dir2 = cross(n, dir1);
end
dir2 = normalize_row(dir2);

rel = bsxfun(@minus, xyz, origin);
group_xyz = [rel * dir1(:), rel * dir2(:), rel * n(:)];
end

function v = normalize_row(v)
v = reshape(double(v), 1, 3);
nv = norm(v);
if nv <= eps
    error('Cannot normalize a zero direction vector.');
end
v = v ./ nv;
end

function [g, n_groups] = grid_groups(xyz, dims)
lo = min(xyz, [], 1);
hi = max(xyz, [], 1);
span = max(hi - lo, eps);
ijk = floor(bsxfun(@rdivide, bsxfun(@minus, xyz, lo), span) .* dims) + 1;
ijk = min(max(ijk, 1), dims);
raw = sub2ind(dims, ijk(:,1), ijk(:,2), ijk(:,3));
[~, ~, g] = unique(raw, 'stable');
n_groups = max(g);
end

function value = get_opt(options, name, default_value)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
end

function [fmdl, elec_dom_all] = build_polepole_protocol(fmdl, elec_dom_all, S)
dom_to_eid = zeros(max(elec_dom_all), 1);
for i = 1:numel(elec_dom_all), dom_to_eid(elec_dom_all(i)) = i; end
n_meas = size(S.meas_info, 1);
n_elec = numel(fmdl.electrode);
stim = repmat(struct('stim_pattern', [], 'meas_pattern', []), n_meas, 1);
for i = 1:n_meas
    A = dom_to_eid(S.meas_info(i, 2));
    B = dom_to_eid(S.meas_info(i, 3));
    M = dom_to_eid(S.meas_info(i, 4));
    N = dom_to_eid(S.meas_info(i, 5));
    sp = sparse(n_elec, 1); sp(A) = 1; sp(B) = -1;
    mp = sparse(1, n_elec); mp(M) = 1; mp(N) = -1;
    stim(i).stim_pattern = sp;
    stim(i).meas_pattern = mp;
end
fmdl.stimulation = stim;
end

function sigma0 = estimate_uniform_background(fmdl, measured_background)
sigma_ref = 0.015;
v_ref = get_measurements(fwd_solve(mk_image(fmdl, sigma_ref)));
scale = (v_ref' * measured_background) / max(v_ref' * v_ref, eps);
sigma0 = sigma_ref / max(scale, eps);
sigma0 = min(max(sigma0, 1e-4), 1);
fitted = v_ref * (sigma_ref / sigma0);
fprintf('Uniform background calibration: sigma0=%.6e S/m, relerr=%.6e, corr=%.6f\n', ...
    sigma0, norm(fitted-measured_background)/norm(measured_background), ...
    corr(fitted, measured_background));
end

function out = empty_iteration()
out = pack_iteration([], [], [], [], [], [], [], [], [], [], [], []);
end

function out = pack_iteration(iteration, objective, trial_objective, ...
        rel_residual, trial_rel_residual, relative_step, step_scale, ...
        accepted, jacobian_seconds, lsqr_flag, lsqr_relres, lsqr_iter)
out = struct('iteration', iteration, 'objective', objective, ...
    'trial_objective', trial_objective, 'rel_residual', rel_residual, ...
    'trial_rel_residual', trial_rel_residual, ...
    'relative_step', relative_step, 'step_scale', step_scale, ...
    'accepted', accepted, 'jacobian_seconds', jacobian_seconds, ...
    'lsqr_flag', lsqr_flag, 'lsqr_relres', lsqr_relres, ...
    'lsqr_iter', lsqr_iter);
end

function measurements = get_measurements(data)
if isfield(data, 'meas'), measurements = data.meas;
elseif isfield(data, 'volt'), measurements = data.volt;
else, error('EIDORS forward solution contains neither meas nor volt.');
end
measurements = measurements(:);
end

function ensure_eidors()
if exist('eidors_obj', 'file') == 2, return; end
run('D:\eidors\eidors-v3.12\eidors\eidors_startup.m');
end
