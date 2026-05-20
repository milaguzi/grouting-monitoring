%% build_small_fracture_guided_coarse_map.m
% 裂缝导向多尺度粗化映射矩阵
% 目标：
%   1. 整个模型都参与映射
%   2. 裂缝附近带状区域加密
%   3. 裂缝外背景区域粗化
%   4. 生成 M 和 Jc
%
% 输入：
%   small_jacobian.mat
%
% 输出：
%   small_fracture_guided_coarse_map.mat

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取 fmdl 和 J
load(fullfile(filepath1, 'small_jacobian.mat'), ...
    'J', 'fmdl', 'sigma0', 'd_aU', 'meas_info');

nodes = fmdl.nodes;
elems = fmdl.elems;

Nelem = size(elems,1);

fprintf('小模型精细网格单元数量 Nelem = %d\n', Nelem);
fprintf('J size = %d × %d\n', size(J,1), size(J,2));

if size(J,2) ~= Nelem
    error('J 列数与单元数量不一致。');
end

%% 2. 计算单元中心
elem_center = ...
    (nodes(elems(:,1), :) + ...
     nodes(elems(:,2), :) + ...
     nodes(elems(:,3), :) + ...
     nodes(elems(:,4), :)) / 4;

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

fprintf('\n单元中心范围：\n');
fprintf('x 范围：%.6f ~ %.6f\n', min(x), max(x));
fprintf('y 范围：%.6f ~ %.6f\n', min(y), max(y));
fprintf('z 范围：%.6f ~ %.6f\n', min(z), max(z));

%% 3. 全模型范围
x_all = [min(x), max(x)];
y_all = [min(y), max(y)];
z_all = [min(z), max(z)];

%% 4. 设置裂缝中心线
% 根据你的正演图，裂缝大致是斜向通道。
% 这里先给一个估计值，后面可以根据 COMSOL 裂缝真实坐标微调。
%
% P1, P2 是裂缝中心线两端点。
% 坐标格式：[x, y, z]

P1 = [0.45, 1.25, -0.30];
P2 = [1.45, 0.85, -0.30];

% 如果你的正演图显示裂缝方向相反或位置偏移，可以调这两个点。
% 例如：
% P1 = [0.45, 1.30, -0.30];
% P2 = [1.45, 0.80, -0.30];

v = P2 - P1;
L = norm(v);
e1 = v / L;   % 沿裂缝方向单位向量

% 构造水平面内垂直裂缝方向
e2 = [-e1(2), e1(1), 0];
e2 = e2 / norm(e2);

% 垂向方向
e3 = [0, 0, 1];

fprintf('\n裂缝中心线：\n');
fprintf('P1 = [%.3f, %.3f, %.3f]\n', P1(1), P1(2), P1(3));
fprintf('P2 = [%.3f, %.3f, %.3f]\n', P2(1), P2(2), P2(3));
fprintf('裂缝长度 L = %.3f m\n', L);

%% 5. 把单元中心转换到裂缝局部坐标系
P = elem_center;

dP = P - P1;

% s：沿裂缝方向坐标，范围大致 0~L
% n：水平横向距离
% h：相对于裂缝中心面的垂向距离
s = dP * e1';
n = dP * e2';
h = P(:,3) - P1(3);

%% 6. 定义裂缝带状加密区
% 裂缝带长度允许稍微超出 P1-P2
s_margin = 0.15;

% 裂缝横向半宽，越小越贴近裂缝，越大越容易包含异常
band_half_width = 0.12;

% 垂向半厚度
vertical_half_thick = 0.15;

inside_frac = ...
    s >= -s_margin & s <= L + s_margin & ...
    abs(n) <= band_half_width & ...
    abs(h) <= vertical_half_thick;

inside_bg = ~inside_frac;

fprintf('\n裂缝导向加密区：\n');
fprintf('沿裂缝 s 范围：%.3f ~ %.3f\n', -s_margin, L+s_margin);
fprintf('横向半宽：%.3f m\n', band_half_width);
fprintf('垂向半厚：%.3f m\n', vertical_half_thick);
fprintf('裂缝带内精细单元数量 = %d / %d\n', sum(inside_frac), Nelem);
fprintf('背景区精细单元数量 = %d / %d\n', sum(inside_bg), Nelem);

%% 7. 裂缝带内粗化参数
% 沿裂缝方向多分几段，横向和垂向少分几段。
% 这样参数自然沿裂缝方向排列。
ns_frac = 18;   % 沿裂缝方向
nn_frac = 5;    % 横向
nh_frac = 5;    % 垂向

s_edges = linspace(-s_margin, L+s_margin, ns_frac+1);
n_edges = linspace(-band_half_width, band_half_width, nn_frac+1);
h_edges = linspace(-vertical_half_thick, vertical_half_thick, nh_frac+1);

num_frac_theory = ns_frac * nn_frac * nh_frac;

%% 8. 背景区域粗化参数
nx_bg = 5;
ny_bg = 5;
nz_bg = 4;

x_edges_bg = linspace(x_all(1), x_all(2), nx_bg+1);
y_edges_bg = linspace(y_all(1), y_all(2), ny_bg+1);
z_edges_bg = linspace(z_all(1), z_all(2), nz_bg+1);

num_bg_theory = nx_bg * ny_bg * nz_bg;

%% 9. 映射裂缝带内单元
coarse_id = zeros(Nelem,1);

for e = 1:Nelem

    if ~inside_frac(e)
        continue;
    end

    is = find(s(e) >= s_edges(1:end-1) & s(e) <= s_edges(2:end), 1, 'first');
    in = find(n(e) >= n_edges(1:end-1) & n(e) <= n_edges(2:end), 1, 'first');
    ih = find(h(e) >= h_edges(1:end-1) & h(e) <= h_edges(2:end), 1, 'first');

    if isempty(is) || isempty(in) || isempty(ih)
        continue;
    end

    coarse_id(e) = sub2ind([ns_frac, nn_frac, nh_frac], is, in, ih);
end

valid_frac = unique(coarse_id(coarse_id > 0));
num_frac_valid = numel(valid_frac);

fprintf('\n裂缝带粗化：\n');
fprintf('理论粗参数数量 = %d\n', num_frac_theory);
fprintf('有效粗参数数量 = %d\n', num_frac_valid);

%% 10. 压缩裂缝带编号
coarse_id_frac_compact = zeros(Nelem,1);

for k = 1:num_frac_valid
    coarse_id_frac_compact(coarse_id == valid_frac(k)) = k;
end

coarse_id = coarse_id_frac_compact;

%% 11. 映射背景区
coarse_id_bg_raw = zeros(Nelem,1);

for e = 1:Nelem

    if ~inside_bg(e)
        continue;
    end

    ix = find(x(e) >= x_edges_bg(1:end-1) & x(e) <= x_edges_bg(2:end), 1, 'first');
    iy = find(y(e) >= y_edges_bg(1:end-1) & y(e) <= y_edges_bg(2:end), 1, 'first');
    iz = find(z(e) >= z_edges_bg(1:end-1) & z(e) <= z_edges_bg(2:end), 1, 'first');

    if isempty(ix)
        [~,ix] = min(abs((x_edges_bg(1:end-1)+x_edges_bg(2:end))/2 - x(e)));
    end
    if isempty(iy)
        [~,iy] = min(abs((y_edges_bg(1:end-1)+y_edges_bg(2:end))/2 - y(e)));
    end
    if isempty(iz)
        [~,iz] = min(abs((z_edges_bg(1:end-1)+z_edges_bg(2:end))/2 - z(e)));
    end

    coarse_id_bg_raw(e) = sub2ind([nx_bg, ny_bg, nz_bg], ix, iy, iz);
end

valid_bg = unique(coarse_id_bg_raw(coarse_id_bg_raw > 0));
num_bg_valid = numel(valid_bg);

fprintf('\n背景区粗化：\n');
fprintf('理论粗参数数量 = %d\n', num_bg_theory);
fprintf('有效粗参数数量 = %d\n', num_bg_valid);

for k = 1:num_bg_valid
    coarse_id(coarse_id_bg_raw == valid_bg(k)) = num_frac_valid + k;
end

%% 12. 检查全模型映射
unmapped = find(coarse_id == 0);

fprintf('\n全域映射检查：\n');
fprintf('未映射精细单元数量 = %d / %d\n', numel(unmapped), Nelem);

if ~isempty(unmapped)
    error('仍然存在未映射单元，请检查裂缝带和背景区设置。');
end

num_coarse_total = max(coarse_id);

fprintf('\n最终粗参数数量 = %d\n', num_coarse_total);
fprintf('裂缝带粗参数数量 = %d\n', num_frac_valid);
fprintf('背景区粗参数数量 = %d\n', num_coarse_total - num_frac_valid);

%% 13. 构造映射矩阵 M
row = (1:Nelem)';
col = coarse_id(:);
val = ones(Nelem,1);

M = sparse(row, col, val, Nelem, num_coarse_total);

fprintf('\n映射矩阵 M：\n');
fprintf('M size = %d × %d\n', size(M,1), size(M,2));
fprintf('映射单元数量 = %d / %d\n', nnz(sum(M,2)), Nelem);
fprintf('反演未知数从 %d 降低到 %d\n', Nelem, num_coarse_total);

%% 14. 压缩雅可比矩阵
Jc = J * M;

fprintf('\n压缩雅可比矩阵 Jc：\n');
fprintf('Jc size = %d × %d\n', size(Jc,1), size(Jc,2));
fprintf('Jc NaN 数量 = %d\n', sum(isnan(Jc(:))));
fprintf('Jc Inf 数量 = %d\n', sum(isinf(Jc(:))));
fprintf('Jc 范围 = %.6e ~ %.6e\n', min(Jc(:)), max(Jc(:)));

%% 15. 标记粗参数类型
coarse_type = strings(num_coarse_total,1);
coarse_type(1:num_frac_valid) = "fracture_band";
coarse_type(num_frac_valid+1:end) = "background";

%% 16. 保存
save(fullfile(filepath1, 'small_fracture_guided_coarse_map.mat'), ...
    'M', 'Jc', 'coarse_id', 'coarse_type', ...
    'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'P1', 'P2', 'e1', 'e2', 'e3', ...
    's', 'n', 'h', ...
    'inside_frac', 'inside_bg', ...
    's_margin', 'band_half_width', 'vertical_half_thick', ...
    'ns_frac', 'nn_frac', 'nh_frac', ...
    'nx_bg', 'ny_bg', 'nz_bg', ...
    'num_frac_valid', 'num_bg_valid', ...
    'sigma0', 'd_aU', 'meas_info', '-v7.3');

fprintf('\n已保存：%s\n', ...
    fullfile(filepath1, 'small_fracture_guided_coarse_map.mat'));