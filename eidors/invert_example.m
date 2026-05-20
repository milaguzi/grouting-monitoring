% invert_example.m
% 演示如何在 EIDORS 中做 time-lapse 差分反演（伪代码）

% 加载 EIDORS（确保已在 MATLAB 路径）
% addpath('/path/to/eidors');

% 加载基线模型与测量数据
load('data/synthetic/sample_001_eidors.mat','fwd_model'); % baseline mesh + electrodes
base_data = load('data/synthetic/sample_001.mat'); % voltages baseline
treat_data = load('data/synthetic/sample_002.mat'); % 有注浆的时间点

% 生成 EIDORS 的 stimulation/measurement pattern（视具体测量阵列）
% stim = mk_stim_patterns(...);

% 构建 EIDORS image model
% img = mk_image(fwd_model, background_conductivity);

% 计算差分数据（voltages 为向量）
dV = treat_data.voltages - base_data.voltages;

% 差分反演（使用 inv_solve 或 inv_image_differential）
% inv_model = eidors_default_inv_model();
% img_diff = inv_solve(inv_model, [], dV);

% 可视化（伪代码）
% show_slices(img_diff);
