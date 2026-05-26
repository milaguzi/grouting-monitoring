%% export_small_comsol_mesh.m
% 从 COMSOL 小模型 zy_1_1.mph 中导出三维四面体网格
% 生成 fine_mesh_complex.mat
% 路径：D:\new_modle

clear;
clc;

%% 1. 路径设置
filepath1 = 'D:\new_modle\';
model_name = 'zy_1_1new.mph';

cd(filepath1)

%% 2. 读取 COMSOL 模型
% 如果你已经 mphstart 过，这里不用重复 mphstart
% mphstart

model = mphload(fullfile(filepath1, model_name), 'Model');

fprintf('COMSOL 模型读取完成：%s\n', fullfile(filepath1, model_name));

%% 3. 查看组件和网格标签
fprintf('\n模型组件 tags：\n');
disp(model.component.tags)

% 默认使用 comp1 和 mesh1
comp_tag = 'comp1';
mesh_tag = 'mesh1';

fprintf('\n当前使用组件：%s\n', comp_tag);
fprintf('当前使用网格：%s\n', mesh_tag);

%% 4. 使用 mphxmeshinfo 提取扩展网格信息
% 这是 LiveLink 中比较常用的网格提取方式
try
    info = mphxmeshinfo(model);
catch ME
    fprintf('\nmphxmeshinfo(model) 失败：\n');
    disp(ME.message);
    error('请确认 COMSOL 模型已经求解/网格已经生成，或者 LiveLink 版本是否支持 mphxmeshinfo。');
end

fprintf('\nmphxmeshinfo 读取成功。\n');

%% 5. 提取节点坐标
% 不同 COMSOL 版本字段可能略有不同，先检查字段
disp('info 字段：');
disp(fieldnames(info));

if isfield(info, 'nodes') && isfield(info.nodes, 'coords')
    nodes = info.nodes.coords';
else
    error('没有找到 info.nodes.coords，请把 fieldnames(info) 和 info.nodes 发给我。');
end

fprintf('\n原始 nodes 大小：%d × %d\n', size(nodes,1), size(nodes,2));

if size(nodes,2) ~= 3
    error('nodes 不是 N × 3，请检查 COMSOL 网格维度。');
end

%% 6. 提取四面体单元
if isfield(info, 'elements') && isfield(info.elements, 'tet')
    tet_data = info.elements.tet;
else
    error('没有找到 info.elements.tet，说明没有读取到四面体单元。请检查模型是否为三维四面体网格。');
end

disp('tet 字段：');
disp(fieldnames(tet_data));

if isfield(tet_data, 'nodes')
    elems_raw = tet_data.nodes';
else
    error('没有找到 info.elements.tet.nodes，请把 fieldnames(info.elements.tet) 发给我。');
end

fprintf('原始 elems_raw 大小：%d × %d\n', size(elems_raw,1), size(elems_raw,2));

%% 7. 判断是一阶还是二阶四面体
% 一阶四面体：4 节点
% 二阶四面体：10 节点，需要提取其中 4 个角点节点

if size(elems_raw,2) == 4

    fprintf('检测到 4 节点一阶四面体单元。\n');
    elems = elems_raw;

elseif size(elems_raw,2) == 10

    fprintf('检测到 10 节点二阶四面体单元。\n');
    fprintf('正在根据 localcoords 提取 4 个角点节点。\n');

    if ~isfield(tet_data, 'localcoords')
        error('10 节点四面体需要 localcoords 来判断角点节点，但 tet_data 中没有 localcoords。');
    end

    lc = tet_data.localcoords;

    % 保证 localcoords 为 10 × 3
    if size(lc,1) == 3 && size(lc,2) == 10
        lc = lc';
    end

    fprintf('localcoords 大小：%d × %d\n', size(lc,1), size(lc,2));
    disp('localcoords = ');
    disp(lc);

    if size(lc,1) ~= 10 || size(lc,2) ~= 3
        error('localcoords 尺寸异常，无法自动判断 10 节点四面体角点。');
    end

    % 四面体参考单元的 4 个角点局部坐标
    vertex_ref = [
        0 0 0
        1 0 0
        0 1 0
        0 0 1
    ];

    vertex_cols = zeros(1,4);

    for k = 1:4
        dist2 = sum((lc - vertex_ref(k,:)).^2, 2);
        [~, idx] = min(dist2);
        vertex_cols(k) = idx;
    end

    fprintf('识别到的 4 个角点列号为：\n');
    disp(vertex_cols);

    if length(unique(vertex_cols)) ~= 4
        error('角点列号重复，localcoords 识别失败。请检查 tet_data.localcoords。');
    end

    % 从 10 节点单元中提取 4 个角点节点
    elems = elems_raw(:, vertex_cols);

else

    fprintf('当前 elems_raw 列数 = %d\n', size(elems_raw,2));
    error('既不是 4 节点也不是 10 节点四面体，请检查 COMSOL 网格类型。');

end

fprintf('转换后 elems 大小：%d × %d\n', size(elems,1), size(elems,2));

%% 8. 检查 COMSOL 节点编号是否从 0 开始
fprintf('转换前 elems 最小节点编号：%d\n', min(elems(:)));
fprintf('转换前 elems 最大节点编号：%d\n', max(elems(:)));

if min(elems(:)) == 0
    fprintf('检测到 COMSOL 节点编号从 0 开始，正在转换为 MATLAB 1-based 编号。\n');
    elems = elems + 1;
end

fprintf('转换后 elems 最小节点编号：%d\n', min(elems(:)));
fprintf('转换后 elems 最大节点编号：%d\n', max(elems(:)));

if max(elems(:)) > size(nodes,1)
    error('elems 中存在超过 nodes 数量的节点编号，说明节点/单元索引不匹配。');
end

if min(elems(:)) < 1
    error('elems 中存在小于 1 的节点编号。');
end

if size(elems,2) ~= 4
    error('elems 仍然不是 Nelem × 4，不能用于 EIDORS 一阶四面体模型。');
end

%% 9. 计算单元中心
elem_center = ...
    (nodes(elems(:,1), :) + ...
     nodes(elems(:,2), :) + ...
     nodes(elems(:,3), :) + ...
     nodes(elems(:,4), :)) / 4;

fprintf('\nelem_center 大小：%d × %d\n', size(elem_center,1), size(elem_center,2));

%% 10. 检查坐标范围
fprintf('\nCOMSOL 小模型网格范围：\n');
fprintf('x 范围：%.6f ~ %.6f\n', min(nodes(:,1)), max(nodes(:,1)));
fprintf('y 范围：%.6f ~ %.6f\n', min(nodes(:,2)), max(nodes(:,2)));
fprintf('z 范围：%.6f ~ %.6f\n', min(nodes(:,3)), max(nodes(:,3)));

fprintf('\n单元中心范围：\n');
fprintf('x 范围：%.6f ~ %.6f\n', min(elem_center(:,1)), max(elem_center(:,1)));
fprintf('y 范围：%.6f ~ %.6f\n', min(elem_center(:,2)), max(elem_center(:,2)));
fprintf('z 范围：%.6f ~ %.6f\n', min(elem_center(:,3)), max(elem_center(:,3)));

%% 11. 保存
save(fullfile(filepath1, 'fine_mesh_complex.mat'), ...
     'nodes', 'elems', 'elem_center', '-v7.3');

fprintf('\n已保存：%s\n', fullfile(filepath1, 'fine_mesh_complex.mat'));

%% 12. 简单显示
figure;
tetramesh(elems, nodes, 'FaceAlpha', 0.05);
axis equal;
xlabel('x');
ylabel('y');
zlabel('z');
title('COMSOL 小模型导出的四面体网格');
view(3);