%% build_small_wenner_stimulation.m
% 根据 COMSOL 正演数据 meas_info 构建 EIDORS 160 组温纳测量协议
% 输入：
%   fine_mesh_complex_eidors_fixed.mat
%   forward_fine_Wenner_fixed53_superposition_data.mat
% 输出：
%   small_fmdl_with_stim.mat

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取 fmdl 和正演测量信息
load(fullfile(filepath1, 'fine_mesh_complex_eidors_fixed.mat'), ...
    'fmdl', 'elec_dom_all', 'elec_nodes', 'elec_pos', 'lines');

S = load(fullfile(filepath1, 'forward_fine_Wenner_fixed53_superposition_data.mat'));

meas_info = S.meas_info;
d_aU      = S.d_aU;

fprintf('fmdl 电极数量 = %d\n', numel(fmdl.electrode));
fprintf('meas_info 大小 = %d × %d\n', size(meas_info,1), size(meas_info,2));
fprintf('d_aU 大小 = %d × %d\n', size(d_aU,1), size(d_aU,2));

n_meas = size(meas_info,1);
n_elec = numel(fmdl.electrode);

%% 2. 建立 COMSOL point id 到 EIDORS electrode id 的映射
% elec_dom_all 是 COMSOL point id
% EIDORS 电极编号是 elec_dom_all 排序后的 1:Nelec

max_dom = max(elec_dom_all);
dom_to_eid = zeros(max_dom,1);

for i = 1:numel(elec_dom_all)
    dom_to_eid(elec_dom_all(i)) = i;
end

%% 3. 检查 meas_info 中的电极列
% 你之前正演脚本中 meas_info 格式为：
% [col, k, m, A, M, N, B, K_m, a_m]
% 其中 A/B 为供电电极，M/N 为测量电极

A_dom = meas_info(:,4);
M_dom = meas_info(:,5);
N_dom = meas_info(:,6);
B_dom = meas_info(:,7);

fprintf('\nmeas_info 电极编号范围：\n');
fprintf('A_dom: %d ~ %d\n', min(A_dom), max(A_dom));
fprintf('B_dom: %d ~ %d\n', min(B_dom), max(B_dom));
fprintf('M_dom: %d ~ %d\n', min(M_dom), max(M_dom));
fprintf('N_dom: %d ~ %d\n', min(N_dom), max(N_dom));

% 检查这些 COMSOL point id 是否都在 elec_dom_all 中
all_dom_used = unique([A_dom; B_dom; M_dom; N_dom]);

missing_dom = setdiff(all_dom_used, elec_dom_all);

if ~isempty(missing_dom)
    fprintf('以下 meas_info 中的电极没有出现在 elec_dom_all 中：\n');
    disp(missing_dom(:)');
    error('电极编号映射失败，请检查 cx1~cx4 是否和正演脚本一致。');
end

%% 4. 构建 EIDORS stimulation
stim = repmat(struct('stim_pattern', [], 'meas_pattern', []), n_meas, 1);

for i = 1:n_meas

    A = dom_to_eid(A_dom(i));
    B = dom_to_eid(B_dom(i));
    M = dom_to_eid(M_dom(i));
    N = dom_to_eid(N_dom(i));

    if any([A B M N] <= 0)
        error('第 %d 组测量存在非法电极映射。', i);
    end

    % 供电模式：A 注入 +1，B 流出 -1
    stim_pattern = sparse(n_elec, 1);
    stim_pattern(A) =  1;
    stim_pattern(B) = -1;

    % 测量模式：测量 V_M - V_N
    meas_pattern = sparse(1, n_elec);
    meas_pattern(M) =  1;
    meas_pattern(N) = -1;

    stim(i).stim_pattern = stim_pattern;
    stim(i).meas_pattern = meas_pattern;
end

fmdl.stimulation = stim;

fprintf('\nEIDORS stimulation 构建完成。\n');
fprintf('刺激/测量组数 = %d\n', length(fmdl.stimulation));

%% 5. 简单检查前 5 组
fprintf('\n前 5 组测量对应关系：\n');
for i = 1:min(5,n_meas)
    A = dom_to_eid(A_dom(i));
    B = dom_to_eid(B_dom(i));
    M = dom_to_eid(M_dom(i));
    N = dom_to_eid(N_dom(i));

    fprintf('%3d: COMSOL A=%d B=%d M=%d N=%d  --> EIDORS A=%d B=%d M=%d N=%d\n', ...
        i, A_dom(i), B_dom(i), M_dom(i), N_dom(i), A, B, M, N);
end

%% 6. 保存带 stimulation 的 fmdl
save(fullfile(filepath1, 'small_fmdl_with_stim.mat'), ...
    'fmdl', 'meas_info', 'd_aU', ...
    'elec_dom_all', 'elec_nodes', 'elec_pos', 'lines', ...
    '-v7.3');

fprintf('\n已保存：%s\n', fullfile(filepath1, 'small_fmdl_with_stim.mat'));