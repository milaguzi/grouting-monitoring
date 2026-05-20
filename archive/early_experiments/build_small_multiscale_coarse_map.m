%% build_small_multiscale_coarse_map.m
% 全模型多尺度粗化映射矩阵
% 注浆区域相对加密，其他区域粗化
% 输入：small_jacobian.mat
% 输出：small_multiscale_coarse_map.mat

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

fprintf('\n精细单元中心范围：\n');
fprintf('x 范围：%.6f ~ %.6f\n', min(x), max(x));
fprintf('y 范围：%.6f ~ %.6f\n', min(y), max(y));
fprintf('z 范围：%.6f ~ %.6f\n', min(z), max(z));

%% 3. 全模型范围
x_all = [min(x), max(x)];
y_all = [min(y), max(y)];
z_all = [min(z), max(z)];

fprintf('\n全模型映射区域：\n');
fprintf('x_all = %.3f ~ %.3f\n', x_all(1), x_all(2));
fprintf('y_all = %.3f ~ %.3f\n', y_all(1), y_all(2));
fprintf('z_all = %.3f ~ %.3f\n', z_all(1), z_all(2));

%% 4. 注浆加密区
% 注浆口约为 (1, 1, -0.3)
x_ref = [0.50, 1.50];
y_ref = [0.50, 1.50];
z_ref = [-0.85, -0.02];

inside_ref = ...
    x >= x_ref(1) & x <= x_ref(2) & ...
    y >= y_ref(1) & y <= y_ref(2) & ...
    z >= z_ref(1) & z <= z_ref(2);

inside_bg = ~inside_ref;

fprintf('\n注浆加密区：\n');
fprintf('x_ref = %.3f ~ %.3f\n', x_ref(1), x_ref(2));
fprintf('y_ref = %.3f ~ %.3f\n', y_ref(1), y_ref(2));
fprintf('z_ref = %.3f ~ %.3f\n', z_ref(1), z_ref(2));
fprintf('加密区精细单元数量 = %d / %d\n', sum(inside_ref), Nelem);
fprintf('背景区精细单元数量 = %d / %d\n', sum(inside_bg), Nelem);

%% 5. 加密区粗网格尺寸
nx_ref = 10;
ny_ref = 10;
nz_ref = 8;

x_edges_ref = linspace(x_ref(1), x_ref(2), nx_ref+1);
y_edges_ref = linspace(y_ref(1), y_ref(2), ny_ref+1);
z_edges_ref = linspace(z_ref(1), z_ref(2), nz_ref+1);

num_ref_theory = nx_ref * ny_ref * nz_ref;

%% 6. 背景区粗网格尺寸
% 背景区用整个模型范围划分粗网格，但只分配 inside_bg 单元
nx_bg = 5;
ny_bg = 5;
nz_bg = 4;

x_edges_bg = linspace(x_all(1), x_all(2), nx_bg+1);
y_edges_bg = linspace(y_all(1), y_all(2), ny_bg+1);
z_edges_bg = linspace(z_all(1), z_all(2), nz_bg+1);

num_bg_theory = nx_bg * ny_bg * nz_bg;

%% 7. 建立 coarse_id
% coarse_id > 0 表示每个精细单元所属的粗参数编号
coarse_id = zeros(Nelem,1);

% 先映射加密区
for e = 1:Nelem

    if ~inside_ref(e)
        continue;
    end

    ix = find(x(e) >= x_edges_ref(1:end-1) & x(e) <= x_edges_ref(2:end), 1, 'first');
    iy = find(y(e) >= y_edges_ref(1:end-1) & y(e) <= y_edges_ref(2:end), 1, 'first');
    iz = find(z(e) >= z_edges_ref(1:end-1) & z(e) <= z_edges_ref(2:end), 1, 'first');

    if isempty(ix) || isempty(iy) || isempty(iz)
        continue;
    end

    coarse_id(e) = sub2ind([nx_ref, ny_ref, nz_ref], ix, iy, iz);
end

valid_ref = unique(coarse_id(coarse_id > 0));
num_ref_valid = numel(valid_ref);

fprintf('\n加密区粗网格：\n');
fprintf('理论粗网格数量 = %d\n', num_ref_theory);
fprintf('有效粗网格数量 = %d\n', num_ref_valid);

%% 8. 压缩加密区编号
coarse_id_ref_compact = zeros(Nelem,1);

for k = 1:num_ref_valid
    coarse_id_ref_compact(coarse_id == valid_ref(k)) = k;
end

coarse_id = coarse_id_ref_compact;

%% 9. 映射背景区
% 背景区粗参数编号从 num_ref_valid + 1 开始
coarse_id_bg_raw = zeros(Nelem,1);

for e = 1:Nelem

    if ~inside_bg(e)
        continue;
    end

    ix = find(x(e) >= x_edges_bg(1:end-1) & x(e) <= x_edges_bg(2:end), 1, 'first');
    iy = find(y(e) >= y_edges_bg(1:end-1) & y(e) <= y_edges_bg(2:end), 1, 'first');
    iz = find(z(e) >= z_edges_bg(1:end-1) & z(e) <= z_edges_bg(2:end), 1, 'first');

    if isempty(ix) || isempty(iy) || isempty(iz)
        continue;
    end

    coarse_id_bg_raw(e) = sub2ind([nx_bg, ny_bg, nz_bg], ix, iy, iz);
end

valid_bg = unique(coarse_id_bg_raw(coarse_id_bg_raw > 0));
num_bg_valid = numel(valid_bg);

fprintf('\n背景区粗网格：\n');
fprintf('理论粗网格数量 = %d\n', num_bg_theory);
fprintf('有效粗网格数量 = %d\n', num_bg_valid);

% 压缩背景区编号，并接到加密区编号后面
for k = 1:num_bg_valid
    coarse_id(coarse_id_bg_raw == valid_bg(k)) = num_ref_valid + k;
end

%% 10. 检查是否所有单元都有映射
unmapped = find(coarse_id == 0);

fprintf('\n全域映射检查：\n');
fprintf('未映射精细单元数量 = %d / %d\n', numel(unmapped), Nelem);

if ~isempty(unmapped)
    warning('存在未映射单元。将这些单元分配到最近的背景粗网格。');

    for ii = 1:numel(unmapped)

        e = unmapped(ii);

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

        bg_id = sub2ind([nx_bg, ny_bg, nz_bg], ix, iy, iz);

        % 如果这个 bg_id 原来不在 valid_bg 中，补充一个新编号
        loc = find(valid_bg == bg_id, 1);

        if isempty(loc)
            num_bg_valid = num_bg_valid + 1;
            valid_bg(num_bg_valid) = bg_id;
            loc = num_bg_valid;
        end

        coarse_id(e) = num_ref_valid + loc;
    end
end

fprintf('最终未映射精细单元数量 = %d / %d\n', sum(coarse_id == 0), Nelem);

if any(coarse_id == 0)
    error('仍然存在未映射精细单元，请检查区域设置。');
end

num_coarse_total = max(coarse_id);

fprintf('\n最终多尺度粗参数数量 = %d\n', num_coarse_total);
fprintf('其中加密区参数数量 = %d\n', num_ref_valid);
fprintf('其中背景区参数数量 = %d\n', num_coarse_total - num_ref_valid);

%% 11. 构造映射矩阵 M
% dm_fine = M * dm_coarse
row = (1:Nelem)';
col = coarse_id(:);
val = ones(Nelem,1);

M = sparse(row, col, val, Nelem, num_coarse_total);

fprintf('\n映射矩阵 M：\n');
fprintf('M size = %d × %d\n', size(M,1), size(M,2));
fprintf('映射单元数量 = %d / %d\n', nnz(sum(M,2)), Nelem);
fprintf('反演未知数从 %d 降低到 %d\n', Nelem, num_coarse_total);

%% 12. 压缩雅可比矩阵
Jc = J * M;

fprintf('\n压缩雅可比矩阵 Jc：\n');
fprintf('Jc size = %d × %d\n', size(Jc,1), size(Jc,2));
fprintf('Jc NaN 数量 = %d\n', sum(isnan(Jc(:))));
fprintf('Jc Inf 数量 = %d\n', sum(isinf(Jc(:))));
fprintf('Jc 范围 = %.6e ~ %.6e\n', min(Jc(:)), max(Jc(:)));

%% 13. 标记每个粗参数属于加密区还是背景区
coarse_type = strings(num_coarse_total,1);
coarse_type(1:num_ref_valid) = "refined";
coarse_type(num_ref_valid+1:end) = "background";

%% 14. 保存
save(fullfile(filepath1, 'small_multiscale_coarse_map.mat'), ...
    'M', 'Jc', 'coarse_id', 'coarse_type', ...
    'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'x_ref', 'y_ref', 'z_ref', ...
    'nx_ref', 'ny_ref', 'nz_ref', ...
    'nx_bg', 'ny_bg', 'nz_bg', ...
    'inside_ref', 'inside_bg', ...
    'num_ref_valid', 'num_bg_valid', ...
    'sigma0', 'd_aU', 'meas_info', '-v7.3');

fprintf('\n已保存：%s\n', fullfile(filepath1, 'small_multiscale_coarse_map.mat'));