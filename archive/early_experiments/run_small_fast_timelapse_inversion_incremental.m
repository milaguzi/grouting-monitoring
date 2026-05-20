%% run_small_fast_timelapse_inversion_incremental.m
% 小模型相邻时刻差分反演
% 反演形式：
%   t2 - t1
%   t3 - t2
%   t4 - t3
%
% 使用全域多尺度映射：
%   注浆区加密，背景区粗化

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

fprintf('\n多尺度映射信息：\n');
fprintf('精细单元数 = %d\n', Nelem);
fprintf('粗参数总数 = %d\n', n_coarse);
fprintf('加密区粗参数数 = %d\n', num_ref_valid);
fprintf('背景区粗参数数 = %d\n', n_coarse - num_ref_valid);

%% 2. 构造相邻时刻差分数据
% D(:,2) = log(U2 / U1)
% D(:,3) = log(U3 / U2)
% D(:,4) = log(U4 / U3)

D = zeros(n_meas, n_time);

for t = 2:n_time

    U_prev = d_aU(:,t-1);
    U_curr = d_aU(:,t);

    if any(U_prev == 0)
        warning('第 %d 个背景时刻 U_prev 中存在 0，使用 eps 替代。', t-1);
        U_prev(U_prev == 0) = eps;
    end

    if any(U_curr == 0)
        warning('第 %d 个当前时刻 U_curr 中存在 0，使用 eps 替代。', t);
        U_curr(U_curr == 0) = eps;
    end

    D(:,t) = log(abs(U_curr ./ U_prev));
end

fprintf('\n相邻时刻差分数据 D 构建完成。\n');
fprintf('D(:,1) 为 0，仅占位。\n');

for t = 2:n_time
    fprintf('D(:,%d) = t%d - t%d, 范围 = %.6e ~ %.6e\n', ...
        t, t, t-1, min(D(:,t)), max(D(:,t)));
end

%% 3. 正则化参数
% 如果结果过噪，增大 lambda；
% 如果结果过弱，减小 lambda。
lambda = 1e-2;

RtR = speye(n_coarse);
A = Jc' * Jc + lambda^2 * RtR;

fprintf('\n正则化参数 lambda = %.3e\n', lambda);
fprintf('反演矩阵 A size = %d × %d\n', size(A,1), size(A,2));

%% 4. 逐相邻时刻反演
dm_coarse_all = zeros(n_coarse, n_time);
dm_fine_all   = zeros(Nelem, n_time);

for t = 2:n_time

    d = D(:,t);

    % 去除均值，削弱整体漂移或系统比例偏移
    d = d - mean(d);

    % 粗参数反演
    dm_coarse = A \ (Jc' * d);

    % 映射回全模型精细单元
    dm_fine = M * dm_coarse;

    dm_coarse_all(:,t) = dm_coarse;
    dm_fine_all(:,t)   = dm_fine;

    fprintf('\n相邻时刻 t%d - t%d 反演完成：\n', t, t-1);
    fprintf('dm_coarse 范围 = %.6e ~ %.6e\n', min(dm_coarse), max(dm_coarse));
    fprintf('dm_fine   范围 = %.6e ~ %.6e\n', min(dm_fine), max(dm_fine));
end

%% 5. 保存结果
save(fullfile(filepath1, 'small_fast_timelapse_result_incremental.mat'), ...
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
    fullfile(filepath1, 'small_fast_timelapse_result_incremental.mat'));