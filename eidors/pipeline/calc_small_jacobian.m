%% calc_small_jacobian.m
% 计算小模型 EIDORS 雅可比矩阵 J
% 输入：small_fmdl_with_stim.mat
% 输出：small_jacobian.mat

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取带 stimulation 的 fmdl
load(fullfile(filepath1, 'small_fmdl_with_stim.mat'), ...
    'fmdl', 'meas_info', 'd_aU');

fprintf('fmdl nodes = %d\n', size(fmdl.nodes,1));
fprintf('fmdl elems = %d\n', size(fmdl.elems,1));
fprintf('fmdl electrodes = %d\n', numel(fmdl.electrode));
fprintf('fmdl stimulation = %d\n', numel(fmdl.stimulation));
fprintf('d_aU size = %d × %d\n', size(d_aU,1), size(d_aU,2));

%% 2. 设置背景电导率
% 这里先用均匀背景电导率
% 你之前 R 大约在 42~82 ohm.m 左右时，sigma 大约 0.012~0.024 S/m
% 先取 0.015 S/m 作为背景
sigma0 = 0.015;

img = mk_image(fmdl, sigma0);

fprintf('\n背景电导率 sigma0 = %.6e S/m\n', sigma0);
fprintf('img.elem_data size = %d × %d\n', size(img.elem_data,1), size(img.elem_data,2));

%% 3. 计算雅可比矩阵
fprintf('\n开始计算雅可比矩阵 J，请等待...\n');

J = calc_jacobian(img);

fprintf('J 计算完成。\n');
fprintf('J size = %d × %d\n', size(J,1), size(J,2));

%% 4. 检查 J 是否和测量数量、单元数量一致
n_meas = size(d_aU,1);
n_elem = size(fmdl.elems,1);

if size(J,1) ~= n_meas
    warning('J 行数与 d_aU 测量数不一致：J=%d, d_aU=%d', size(J,1), n_meas);
else
    fprintf('J 行数与 d_aU 测量数一致：%d\n', n_meas);
end

if size(J,2) ~= n_elem
    warning('J 列数与 fmdl 单元数不一致：J=%d, elems=%d', size(J,2), n_elem);
else
    fprintf('J 列数与 fmdl 单元数一致：%d\n', n_elem);
end

fprintf('J NaN 数量 = %d\n', sum(isnan(J(:))));
fprintf('J Inf 数量 = %d\n', sum(isinf(J(:))));
fprintf('J 范围 = %.6e ~ %.6e\n', min(J(:)), max(J(:)));

%% 5. 保存
save(fullfile(filepath1, 'small_jacobian.mat'), ...
    'J', 'sigma0', 'fmdl', 'meas_info', 'd_aU', '-v7.3');

fprintf('\n已保存：%s\n', fullfile(filepath1, 'small_jacobian.mat'));