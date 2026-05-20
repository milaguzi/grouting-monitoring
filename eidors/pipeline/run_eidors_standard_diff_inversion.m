%% run_eidors_standard_diff_inversion.m
% 使用 EIDORS 内置差分反演 inv_solve
% 对 COMSOL 正演得到的 d_aU 进行时移差分反演
%
% 输出：
%   eidors_standard_diff_result.mat

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取 EIDORS fmdl 和 COMSOL 测量数据
load(fullfile(filepath1, 'small_fmdl_with_stim.mat'), ...
    'fmdl', 'meas_info', 'd_aU');

fprintf('fmdl nodes = %d\n', size(fmdl.nodes,1));
fprintf('fmdl elems = %d\n', size(fmdl.elems,1));
fprintf('fmdl electrodes = %d\n', numel(fmdl.electrode));
fprintf('fmdl stimulation = %d\n', numel(fmdl.stimulation));
fprintf('d_aU size = %d × %d\n', size(d_aU,1), size(d_aU,2));

%% 2. 设置背景电导率
% 与之前保持一致
sigma0 = 0.015;   % S/m
rho0 = 1 / sigma0;

fprintf('背景电导率 sigma0 = %.6e S/m\n', sigma0);
fprintf('背景电阻率 rho0 = %.6f Ohm·m\n', rho0);

%% 3. 构建 EIDORS inverse model
imdl = eidors_obj('inv_model', 'standard EIDORS difference inversion');

imdl.fwd_model = fmdl;

% 差分反演
imdl.reconst_type = 'difference';

% 一步 Gauss-Newton 差分反演
imdl.solve = @inv_solve_diff_GN_one_step;

% 背景模型
imdl.jacobian_bkgnd.value = sigma0;

% 正则化先验
% 可选：@prior_laplace, @prior_noser, @prior_gaussian_HPF
imdl.RtR_prior = @prior_laplace;

% 超参数，越大越平滑，越小越容易出现细节和噪声
imdl.hyperparameter.value = 1e-2;

% 不归一化测量，保持和 fmdl 一致
imdl.fwd_model.normalize_measurements = 0;

fprintf('\nEIDORS inverse model 设置完成。\n');
fprintf('prior = prior_laplace\n');
fprintf('hyperparameter = %.3e\n', imdl.hyperparameter.value);

%% 4. 执行累计差分反演
% 累计差分：
%   t2 - t1
%   t3 - t1
%   t4 - t1

n_time = size(d_aU,2);
Nelem = size(fmdl.elems,1);

img_cum = cell(n_time,1);
dsigma_cum = zeros(Nelem, n_time);

vh = d_aU(:,1);

for t = 2:n_time

    vi = d_aU(:,t);

    fprintf('\n开始 EIDORS 累计差分反演：t%d - t1\n', t);

    img_rec = inv_solve(imdl, vi, vh);

    img_cum{t} = img_rec;
    dsigma_cum(:,t) = img_rec.elem_data;

    fprintf('t%d - t1 完成。\n', t);
    fprintf('Δsigma 范围 = %.6e ~ %.6e S/m\n', ...
        min(img_rec.elem_data), max(img_rec.elem_data));
end

%% 5. 执行相邻差分反演
% 相邻差分：
%   t2 - t1
%   t3 - t2
%   t4 - t3

img_inc = cell(n_time,1);
dsigma_inc = zeros(Nelem, n_time);

for t = 2:n_time

    vh_i = d_aU(:,t-1);
    vi_i = d_aU(:,t);

    fprintf('\n开始 EIDORS 相邻差分反演：t%d - t%d\n', t, t-1);

    img_rec = inv_solve(imdl, vh_i, vi_i);

    img_inc{t} = img_rec;
    dsigma_inc(:,t) = img_rec.elem_data;

    fprintf('t%d - t%d 完成。\n', t, t-1);
    fprintf('Δsigma 范围 = %.6e ~ %.6e S/m\n', ...
        min(img_rec.elem_data), max(img_rec.elem_data));
end

%% 6. 保存结果
save(fullfile(filepath1, 'eidors_standard_diff_result.mat'), ...
    'imdl', 'fmdl', ...
    'img_cum', 'img_inc', ...
    'dsigma_cum', 'dsigma_inc', ...
    'sigma0', 'rho0', ...
    'd_aU', 'meas_info', '-v7.3');

fprintf('\n已保存：%s\n', ...
    fullfile(filepath1, 'eidors_standard_diff_result.mat'));