% convert_mesh.m
% 作用：把 COMSOL 导出的节点/单元/电极信息转换为 EIDORS 可用的 fwd_model
% 依赖：EIDORS 已添加到 MATLAB/Octave 路径

function fwd_model = convert_mesh(comsol_mat_path)
    % 加载 COMSOL 导出的 .mat，要求包含 nodes (Nx3) 和 elems (Mx4) 以及 electrode positions
    s = load(comsol_mat_path);
    assert(isfield(s,'nodes') && isfield(s,'elems'), 'MAT 文件必须包含 nodes 和 elems');
    nodes = s.nodes;
    elems = s.elems; % 假设为四面体单元 Mx4

    % 创建简单的 EIDORS forward model（3D）
    % 这里使用 eidors_create_mesh 函数的伪代码，实际可用 eidors mesh 创建函数或直接填充结构体
    fwd_model = struct();
    fwd_model.nodes = nodes';
    fwd_model.elem = elems';
    % 电极定义（示例：若有电极坐标）
    if isfield(s,'electrode_pos')
        % s.electrode_pos: Kx3
        elpos = s.electrode_pos;
        for k = 1:size(elpos,1)
            fwd_model.electrode{k}.nodes = find_closest_nodes(nodes, elpos(k,:));
            fwd_model.electrode{k}.contact_imp = 0.01; % 视情况设定
        end
    else
        warning('MAT 文件不包含 electrode_pos，需手动在 EIDORS 中定义电极');
    end

    % 其他必要字段可按 EIDORS 版本补全
    % 保存 fwd_model 便于后续反演
    [pathstr, name, ~] = fileparts(comsol_mat_path);
    save(fullfile(pathstr, [name '_eidors.mat']), 'fwd_model');
end

function node_idx = find_closest_nodes(nodes, pos)
    % 找到与 pos 最近的网格节点，返回节点索引（EIDORS 使用节点编号或索引）
    d = sqrt(sum((nodes - pos).^2,2));
    [~, node_idx] = min(d);
    node_idx = node_idx; % return index
end
