%% plot_eidors_3d_from_elements_clean.m
% 直接基于 EIDORS 四面体单元绘制三维低阻异常体
%
% 目的：
%   避免规则插值体素造成的长方体、条纹和边角伪影
%
% 方法：
%   1. 读取 EIDORS 标准差分反演结果；
%   2. 计算 Δrho；
%   3. 选择 Δrho <= 阈值的低阻异常单元；
%   4. 只保留与注浆口附近相关的主连通体；
%   5. 提取四面体外表面并绘制。

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 选择反演类型
mode_type = 'cumulative';
% mode_type = 'incremental';

%% 2. 读取结果
load(fullfile(filepath1, 'eidors_standard_diff_result.mat'), ...
    'fmdl', 'dsigma_cum', 'dsigma_inc', 'sigma0', 'rho0');

nodes = fmdl.nodes;
elems = fmdl.elems;

Nelem = size(elems,1);

elem_center = ...
    (nodes(elems(:,1),:) + ...
     nodes(elems(:,2),:) + ...
     nodes(elems(:,3),:) + ...
     nodes(elems(:,4),:)) / 4;

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

x_all = [min(x), max(x)];
y_all = [min(y), max(y)];
z_all = [min(z), max(z)];

fprintf('nodes = %d\n', size(nodes,1));
fprintf('elems = %d\n', Nelem);
fprintf('x范围 %.4f ~ %.4f\n', x_all(1), x_all(2));
fprintf('y范围 %.4f ~ %.4f\n', y_all(1), y_all(2));
fprintf('z范围 %.4f ~ %.4f\n', z_all(1), z_all(2));

%% 3. 选择累计或相邻差分
switch lower(mode_type)
    case 'cumulative'
        dsigma_all = dsigma_cum;
        time_labels = {'t2 - t1', 't3 - t1', 't4 - t1'};
        fig_title = 'EIDORS标准累计差分反演三维低阻异常体';
    case 'incremental'
        dsigma_all = dsigma_inc;
        time_labels = {'t2 - t1', 't3 - t2', 't4 - t3'};
        fig_title = 'EIDORS标准相邻差分反演三维低阻异常体';
    otherwise
        error('mode_type 只能是 cumulative 或 incremental');
end

%% 4. Δsigma -> Δrho
% 保持与你当前二维图一致的符号
drho_all = - dsigma_all ./ (sigma0^2);

fprintf('\nΔrho 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:)), max(drho_all(:)));

%% 5. 注浆口位置
xin = 1.0;
yin = 1.0;
zin = -0.30;

%% 6. 低阻阈值
% 越负，保留范围越小；
% 越接近 -10，保留范围越大。
%
% 如果结果仍然太大，就把数值调得更负：
%   [-13, -16, -19]
%   [-14, -17, -20]
%
% 如果结果太小，就调宽：
%   [-11, -13, -15]
mask_levels = [-12, -15, -18];

%% 7. 可选空间限制
% 不再使用硬裂缝长方体，只做一个较宽松的局部范围限制，防止角点伪影。
use_roi = true;

x_roi = [0.25, 1.75];
y_roi = [0.25, 1.75];
z_roi = [-0.65, -0.05];

%% 8. 连通体筛选参数
keep_inlet_component = true;

% 如果低阻体没有直接连到注浆口，可适当增大
inlet_search_radius = 0.45;

% 删除太小的孤立连通体
min_component_elems = 20;

%% 9. 图形参数
face_color = [0.00, 0.75, 0.95];  % 青蓝色
face_alpha = 0.88;

figure('Color','w','Position',[60 100 1500 520]);

selected_result = struct();

for k = 1:3

    tt = k + 1;
    mask_level = mask_levels(k);

    fprintf('\n=============================\n');
    fprintf('正在处理 %s\n', time_labels{k});
    fprintf('阈值 mask_level = %.2f Ω·m\n', mask_level);

    drho = drho_all(:,tt);

    %% 9.1 低阻异常单元
    selected = drho <= mask_level;

    if use_roi
        selected = selected & ...
            x >= x_roi(1) & x <= x_roi(2) & ...
            y >= y_roi(1) & y <= y_roi(2) & ...
            z >= z_roi(1) & z <= z_roi(2);
    end

    fprintf('初始选中单元数 = %d\n', nnz(selected));

    subplot(1,3,k);
    hold on;

    if nnz(selected) < 5
        axis off;
        title([time_labels{k}, ' 异常单元太少']);
        continue;
    end

    %% 9.2 只保留主要连通体
    selected = keep_main_connected_tet_component( ...
        elems, elem_center, selected, ...
        [xin, yin, zin], inlet_search_radius, ...
        keep_inlet_component, min_component_elems);

    fprintf('连通筛选后单元数 = %d\n', nnz(selected));

    if nnz(selected) < 5
        axis off;
        title([time_labels{k}, ' 连通筛选后为空']);
        continue;
    end

    %% 9.3 提取外表面
    selected_elems = elems(selected,:);

    faces = [
        selected_elems(:,[1 2 3]);
        selected_elems(:,[1 2 4]);
        selected_elems(:,[1 3 4]);
        selected_elems(:,[2 3 4])
    ];

    faces_sorted = sort(faces,2);
    [unique_faces, ~, ic] = unique(faces_sorted, 'rows');
    face_count = accumarray(ic, 1);

    boundary_faces_sorted = unique_faces(face_count == 1, :);

    % 为了绘图，使用排序后的面即可
    boundary_faces = boundary_faces_sorted;

    fprintf('边界三角面数量 = %d\n', size(boundary_faces,1));

    %% 9.4 绘制异常体
    p = patch('Vertices', nodes, ...
              'Faces', boundary_faces, ...
              'FaceColor', face_color, ...
              'EdgeColor', 'none', ...
              'FaceAlpha', face_alpha);

    % 光照
    camlight headlight;
    lighting gouraud;

    %% 9.5 注浆口
    plot3(xin, yin, zin, 'kp', ...
        'MarkerSize', 14, ...
        'MarkerFaceColor', 'y');

    text(xin+0.03, yin+0.03, zin, 'inlet', ...
        'FontSize', 10, 'Color', 'k');

    %% 9.6 模型边界框
    draw_box_inline(x_all, y_all, z_all);

    xlabel('X / m');
    ylabel('Y / m');
    zlabel('Z / m');

    xlim([x_all(1), x_all(2)]);
    ylim([y_all(1), y_all(2)]);
    zlim([z_all(1), z_all(2)]);

    grid on;
    box on;
    axis vis3d;
    daspect([1 1 0.7]);
    view(38, 20);

    title(sprintf('%s, Δρ ≤ %.1f', time_labels{k}, mask_level));

    hold off;

    %% 9.7 保存
    selected_result(k).time_label = time_labels{k};
    selected_result(k).mask_level = mask_level;
    selected_result(k).selected = selected;
    selected_result(k).boundary_faces = boundary_faces;
end

sgtitle(fig_title);

%% 10. 保存
save(fullfile(filepath1, 'eidors_3d_element_based_result.mat'), ...
    'selected_result', ...
    'mask_levels', ...
    'x_roi', 'y_roi', 'z_roi', ...
    'xin', 'yin', 'zin', ...
    'face_color', 'face_alpha', '-v7.3');

fprintf('\n已保存：%s\n', ...
    fullfile(filepath1, 'eidors_3d_element_based_result.mat'));

%% ============================================================
% 辅助函数 1：保留主连通体
%% ============================================================
function selected_out = keep_main_connected_tet_component( ...
    elems, elem_center, selected, inlet_xyz, inlet_radius, ...
    keep_inlet_component, min_component_elems)

    Nelem = size(elems,1);

    sel_ids = find(selected);
    nsel = numel(sel_ids);

    if nsel == 0
        selected_out = selected;
        return;
    end

    % 每个选中四面体的四个面
    sel_elems = elems(sel_ids,:);

    faces = [
        sel_elems(:,[1 2 3]);
        sel_elems(:,[1 2 4]);
        sel_elems(:,[1 3 4]);
        sel_elems(:,[2 3 4])
    ];

    owner = [
        sel_ids;
        sel_ids;
        sel_ids;
        sel_ids
    ];

    faces_sorted = sort(faces,2);

    [~,~,ic] = unique(faces_sorted, 'rows');

    % 找共享面的单元对
    face_groups = accumarray(ic, (1:numel(ic))', [], @(v){v});

    edge_i = [];
    edge_j = [];

    for g = 1:numel(face_groups)
        rows = face_groups{g};
        if numel(rows) == 2
            e1 = owner(rows(1));
            e2 = owner(rows(2));
            edge_i(end+1,1) = e1; %#ok<AGROW>
            edge_j(end+1,1) = e2; %#ok<AGROW>
        end
    end

    if isempty(edge_i)
        selected_out = selected;
        return;
    end

    G = graph(edge_i, edge_j, [], Nelem);
    comp = conncomp(G);

    comp_ids = comp(sel_ids);

    unique_comp = unique(comp_ids);

    % 统计每个连通体大小
    comp_size = zeros(numel(unique_comp),1);
    comp_dist = zeros(numel(unique_comp),1);

    for i = 1:numel(unique_comp)
        cid = unique_comp(i);
        ids = sel_ids(comp_ids == cid);

        comp_size(i) = numel(ids);

        d = sqrt(sum((elem_center(ids,:) - inlet_xyz).^2,2));
        comp_dist(i) = min(d);
    end

    % 删除太小连通体
    valid = comp_size >= min_component_elems;

    if ~any(valid)
        % 如果全部太小，就保留最大的
        [~,imax] = max(comp_size);
        chosen_comp = unique_comp(imax);
    else
        valid_comp = unique_comp(valid);
        valid_size = comp_size(valid);
        valid_dist = comp_dist(valid);

        if keep_inlet_component
            near = valid_dist <= inlet_radius;

            if any(near)
                % 在靠近注浆口的连通体中保留最大的
                near_comp = valid_comp(near);
                near_size = valid_size(near);

                [~,imax] = max(near_size);
                chosen_comp = near_comp(imax);
            else
                % 如果没有靠近注浆口的，就保留最大的
                [~,imax] = max(valid_size);
                chosen_comp = valid_comp(imax);
            end
        else
            [~,imax] = max(valid_size);
            chosen_comp = valid_comp(imax);
        end
    end

    selected_out = false(Nelem,1);
    selected_out(sel_ids(comp_ids == chosen_comp)) = true;
end

%% ============================================================
% 辅助函数 2：画边界框
%% ============================================================
function draw_box_inline(xlimv, ylimv, zlimv)

    x1 = xlimv(1); x2 = xlimv(2);
    y1 = ylimv(1); y2 = ylimv(2);
    z1 = zlimv(1); z2 = zlimv(2);

    plot3([x1 x2 x2 x1 x1], ...
          [y1 y1 y2 y2 y1], ...
          [z1 z1 z1 z1 z1], ...
          'k-', 'LineWidth', 0.5);

    plot3([x1 x2 x2 x1 x1], ...
          [y1 y1 y2 y2 y1], ...
          [z2 z2 z2 z2 z2], ...
          'k-', 'LineWidth', 0.5);

    plot3([x1 x1], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.5);
    plot3([x2 x2], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.5);
    plot3([x2 x2], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.5);
    plot3([x1 x1], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.5);
end