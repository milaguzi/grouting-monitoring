%% run_small_fast_timelapse_inversion_multiscale.m
% 小模型全域多尺度粗化时移差分反演
% 注浆区域加密，背景区域粗化
% 输入：
%   small_jacobian.mat
%   small_multiscale_coarse_map.mat
% 输出：
%   small_fast_timelapse_result_multiscale.mat

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取数据
load(fullfile(filepath1, 'small_jacobian.mat'), ...
    'J', 'fmdl', 'sigma0', 'd_aU', 'meas_info');

load(fullfile(filepath1, 'small_multiscale_coarse_map.mat'), ...
    'M', 'Jc', 'coarse_id', 'coarse_type', 'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'x_ref', 'y_ref', 'z_ref', ...
    'nx_ref', 'ny_ref', 'nz_ref', ...
    'nx_bg', 'ny_bg', 'nz_bg', ...
    'inside_ref', 'inside_bg', ...
    'num_ref_valid', 'num_bg_valid');

fprintf('d_aU size = %d × %d\n', size(d_aU,1), size(d_aU,2));
fprintf('J size    = %d × %d\n', size(J,1), size(J,2));
fprintf('Jc size   = %d × %d\n', size(Jc,1), size(Jc,2));
fprintf('M size    = %d × %d\n', size(M,1), size(M,2));

n_meas   = size(d_aU,1);
n_time   = size(d_aU,2);
n_coarse = size(Jc,2);
Nelem    = size(fmdl.elems,1);

if size(M,1) ~= Nelem
    error('M 行数与 fmdl 单元数不一致。');
end

if size(Jc,2) ~= n_coarse
    error('Jc 列数异常。');
end

fprintf('\n多尺度映射信息：\n');
fprintf('精细单元数 = %d\n', Nelem);
fprintf('粗参数总数 = %d\n', n_coarse);
fprintf('加密区粗参数数 = %d\n', num_ref_valid);
fprintf('背景区粗参数数 = %d\n', n_coarse - num_ref_valid);

%% 2. 构造累计时移差分数据
% 当前仍采用相对于第一个时刻的累计差分：
% t2-t1, t3-t1, t4-t1

U0 = d_aU(:,1);

if any(U0 == 0)
    warning('U0 中存在 0，使用 eps 替代。');
    U0(U0 == 0) = eps;
end

D = zeros(n_meas, n_time);

for t = 1:n_time
    Ut = d_aU(:,t);

    if any(Ut == 0)
        warning('第 %d 个时刻 Ut 中存在 0，使用 eps 替代。', t);
        Ut(Ut == 0) = eps;
    end

    D(:,t) = log(abs(Ut ./ U0));
end

fprintf('\n时移差分数据 D 构建完成。\n');
for t = 1:n_time
    fprintf('D(:,%d) 范围 = %.6e ~ %.6e\n', ...
        t, min(D(:,t)), max(D(:,t)));
end

%% 3. 正则化
lambda = 1e-2;

RtR = speye(n_coarse);
A = Jc' * Jc + lambda^2 * RtR;

fprintf('\n正则化参数 lambda = %.3e\n', lambda);
fprintf('反演矩阵 A size = %d × %d\n', size(A,1), size(A,2));

%% 4. 逐时刻反演
dm_coarse_all = zeros(n_coarse, n_time);
dm_fine_all   = zeros(Nelem, n_time);

for t = 2:n_time

    d = D(:,t);

    % 去均值，削弱整体漂移
    d = d - mean(d);

    dm_coarse = A \ (Jc' * d);

    % 映射回全模型精细单元
    dm_fine = M * dm_coarse;

    dm_coarse_all(:,t) = dm_coarse;
    dm_fine_all(:,t)   = dm_fine;

    fprintf('\n时刻 t%d - t1 反演完成：\n', t);
    fprintf('dm_coarse 范围 = %.6e ~ %.6e\n', min(dm_coarse), max(dm_coarse));
    fprintf('dm_fine   范围 = %.6e ~ %.6e\n', min(dm_fine), max(dm_fine));
end

%% 5. 保存结果
save(fullfile(filepath1, 'small_fast_timelapse_result_multiscale.mat'), ...
    'dm_coarse_all', 'dm_fine_all', ...
    'D', 'lambda', ...
    'Jc', 'M', 'coarse_id', 'coarse_type', 'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'x_ref', 'y_ref', 'z_ref', ...
    'nx_ref', 'ny_ref', 'nz_ref', ...
    'nx_bg', 'ny_bg', 'nz_bg', ...
    'inside_ref', 'inside_bg', ...
    'num_ref_valid', 'num_bg_valid', ...
    'fmdl', 'sigma0', 'd_aU', 'meas_info', '-v7.3');

fprintf('\n已保存：%s\n', ...
    fullfile(filepath1, 'small_fast_timelapse_result_multiscale.mat'));