%% build_eidors_fmdl_from_comsol_mesh_small.m
% 将 COMSOL 小模型精细网格转换为 EIDORS fmdl
% 路径：D:\new_modle

clear;
clc;

%% 1. 路径设置
filepath1 = 'D:\new_modle\';
model_name = 'zy_1_1.mph';

cd(filepath1)

%% 2. 读取 COMSOL 导出的网格
mesh_file = fullfile(filepath1, 'fine_mesh_complex.mat');

if ~exist(mesh_file, 'file')
    error('未找到 fine_mesh_complex.mat。请先运行 export_small_comsol_mesh.m。');
end

load(mesh_file);
% 需要包含 nodes, elems, elem_center

fprintf('原始 nodes 大小：%d × %d\n', size(nodes,1), size(nodes,2));
fprintf('原始 elems 大小：%d × %d\n', size(elems,1), size(elems,2));
fprintf('原始 elems 最大节点编号：%d\n', max(elems(:)));
fprintf('原始 elems 最小节点编号：%d\n', min(elems(:)));

%% 3. 删除未被 elems 使用的孤立节点，并重新编号
used_nodes = unique(elems(:));
used_nodes = used_nodes(:);

fprintf('实际被单元使用的节点数：%d\n', length(used_nodes));

old_to_new = zeros(size(nodes,1),1);
old_to_new(used_nodes) = 1:length(used_nodes);

nodes_new = nodes(used_nodes, :);
elems_new = old_to_new(elems);

nodes = nodes_new;
elems = elems_new;

fprintf('清理孤立节点后 nodes 大小：%d × %d\n', size(nodes,1), size(nodes,2));
fprintf('清理孤立节点后 elems 最大节点编号：%d\n', max(elems(:)));
fprintf('清理孤立节点后 elems 最小节点编号：%d\n', min(elems(:)));

%% 4. 修正四面体单元方向，并删除近零体积单元
p1 = nodes(elems(:,1), :);
p2 = nodes(elems(:,2), :);
p3 = nodes(elems(:,3), :);
p4 = nodes(elems(:,4), :);

vol = dot((p2-p1), cross((p3-p1), (p4-p1), 2), 2) / 6;

fprintf('\n修正前四面体体积检查：\n');
fprintf('最小体积 = %.6e\n', min(vol));
fprintf('最大体积 = %.6e\n', max(vol));
fprintf('负体积单元数量 = %d\n', sum(vol < 0));
fprintf('近零体积单元数量 = %d\n', sum(abs(vol) < 1e-12));

tol_vol = 1e-12;
bad_elem = abs(vol) < tol_vol;

if any(bad_elem)
    warning('删除 %d 个近零体积单元。', sum(bad_elem));
    elems(bad_elem,:) = [];
    vol(bad_elem) = [];
end

neg_elem = vol < 0;

if any(neg_elem)
    fprintf('修正 %d 个负体积单元方向。\n', sum(neg_elem));
    tmp = elems(neg_elem,1);
    elems(neg_elem,1) = elems(neg_elem,2);
    elems(neg_elem,2) = tmp;
end

%% 5. 再次检查体积
p1 = nodes(elems(:,1), :);
p2 = nodes(elems(:,2), :);
p3 = nodes(elems(:,3), :);
p4 = nodes(elems(:,4), :);

vol2 = dot((p2-p1), cross((p3-p1), (p4-p1), 2), 2) / 6;

fprintf('\n修正后四面体体积检查：\n');
fprintf('最小体积 = %.6e\n', min(vol2));
fprintf('最大体积 = %.6e\n', max(vol2));
fprintf('负体积单元数量 = %d\n', sum(vol2 < 0));
fprintf('近零体积单元数量 = %d\n', sum(abs(vol2) < tol_vol));

if any(vol2 <= 0)
    error('仍然存在非正体积单元，请检查网格或增大 tol_vol。');
end

fprintf('当前有效四面体单元数量 = %d\n', size(elems,1));

%% 6. 重新计算 elem_center
elem_center = ...
    (nodes(elems(:,1), :) + ...
     nodes(elems(:,2), :) + ...
     nodes(elems(:,3), :) + ...
     nodes(elems(:,4), :)) / 4;

fprintf('修正后 elem_center 大小：%d × %d\n', ...
        size(elem_center,1), size(elem_center,2));

%% 7. 建立 EIDORS fmdl
fmdl = eidors_obj('fwd_model', 'COMSOL_small_mesh_model');

fmdl.nodes = nodes;
fmdl.elems = elems;

fmdl.boundary = find_boundary(fmdl.elems);

fmdl.solve      = @fwd_solve_1st_order;
fmdl.system_mat = @system_mat_1st_order;
fmdl.jacobian   = @jacobian_adjoint;

fmdl.normalize_measurements = 0;

%% 8. 找边界节点
boundary_nodes = unique(fmdl.boundary(:));
fprintf('边界节点数量：%d\n', length(boundary_nodes));

%% 9. 小模型电极编号
cx1 = [25, 27, 31, 46, 48, 51, 53, 56, 61, 72, 75, 77, 80, 82, 86, 101, 103];

cx2 = [26, 28, 43, 47, 49, 52, 54, 57, 67, 73, 76, 78, 81, 83, 98, 102, 104];

cx3 = 29:45;

cx4 = 84:100;

lines = {cx1, cx2, cx3, cx4};

elec_dom_all = unique([cx1, cx2, cx3, cx4]);
elec_dom_all = elec_dom_all(:);

Nelec = length(elec_dom_all);
fprintf('电极数量 Nelec = %d\n', Nelec);

%% 10. 从 COMSOL 中读取电极点坐标
model = mphload(fullfile(filepath1, model_name), 'Model');

elec_pos = zeros(Nelec, 3);

for i = 1:Nelec
    dom_id = elec_dom_all(i);

    coord_i = mphgetcoords(model, 'geom1', 'point', dom_id);
    elec_pos(i,:) = coord_i(:)';

    fprintf('电极 %d / %d: COMSOL point %d, 坐标 = %.4f %.4f %.4f\n', ...
        i, Nelec, dom_id, elec_pos(i,1), elec_pos(i,2), elec_pos(i,3));
end

%% 11. 将电极点匹配到最近边界节点
elec_nodes = zeros(Nelec, 1);

boundary_xyz = nodes(boundary_nodes, :);

for i = 1:Nelec

    p = elec_pos(i,:);

    dist2 = sum((boundary_xyz - p).^2, 2);
    [min_dist2, local_id] = min(dist2);

    node_id = boundary_nodes(local_id);
    elec_nodes(i) = node_id;

    fprintf('电极 %d: COMSOL point=%d, 边界节点=%d, 距离=%.6e m\n', ...
        i, elec_dom_all(i), node_id, sqrt(min_dist2));
end

%% 12. 检查电极节点
if any(elec_nodes < 1) || any(elec_nodes > size(nodes,1))
    error('存在非法电极节点编号。');
end

if length(unique(elec_nodes)) < length(elec_nodes)
    warning('存在多个电极匹配到同一个边界节点，请检查电极与网格分辨率。');
end

fprintf('最大电极匹配距离 = %.6e m\n', ...
    max(sqrt(sum((nodes(elec_nodes,:) - elec_pos).^2,2))));

%% 13. 写入 EIDORS 电极结构
z_contact = 1e-3;

for i = 1:Nelec
    fmdl.electrode(i).nodes = elec_nodes(i);
    fmdl.electrode(i).z_contact = z_contact;
end

%% 14. 设置 ground node
candidate_gnd = setdiff(boundary_nodes, elec_nodes);

if isempty(candidate_gnd)
    warning('所有边界节点都被用作电极节点，将使用第一个边界节点作为接地节点。');
    fmdl.gnd_node = boundary_nodes(1);
else
    fmdl.gnd_node = candidate_gnd(1);
end

fprintf('EIDORS ground node = %d\n', fmdl.gnd_node);

if fmdl.gnd_node < 1 || fmdl.gnd_node > size(nodes,1)
    error('gnd_node 非法。');
end

%% 15. 保存完整 fmdl
save(fullfile(filepath1, 'fine_mesh_complex_eidors_fixed.mat'), ...
     'fmdl', 'nodes', 'elems', 'elem_center', ...
     'elec_pos', 'elec_nodes', 'elec_dom_all', 'lines', ...
     'boundary_nodes', 'z_contact', '-v7.3');

fprintf('\n小模型 EIDORS fmdl 已保存：\n');
fprintf('%s\n', fullfile(filepath1, 'fine_mesh_complex_eidors_fixed.mat'));

%% 16. 显示模型和电极
figure;
show_fem(fmdl);
hold on;
plot3(elec_pos(:,1), elec_pos(:,2), elec_pos(:,3), ...
      'ro', 'MarkerSize', 6, 'LineWidth', 1.5);
hold off;
axis equal;
view(3);
title('Small EIDORS model converted from COMSOL mesh');