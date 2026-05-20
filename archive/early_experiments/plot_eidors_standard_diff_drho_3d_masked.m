%% plot_eidors_standard_diff_drho_3d_masked.m
% EIDORS 标准差分反演结果三维低阻异常体显示
%
% 目标：
% 1. 使用 EIDORS 标准累计差分反演结果；
% 2. 将 Δsigma 转换为 Δrho；
% 3. 只保留 Δrho <= mask_level 的低阻异常体；
% 4. 三维显示 t2-t1, t3-t1, t4-t1；
% 5. 圈外/异常体外数据保存为 0，显示时隐藏。
%
% 适用于展示注浆水低阻异常三维范围。

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% =========================
% 1. 选择绘图类型
%% =========================
mode_type = 'cumulative';
% mode_type = 'incremental';

%% =========================
% 2. 读取 EIDORS 标准差分反演结果
%% =========================
load(fullfile(filepath1, 'eidors_standard_diff_result.mat'), ...
    'fmdl', 'dsigma_cum', 'dsigma_inc', ...
    'sigma0', 'rho0');

nodes = fmdl.nodes;
elems = fmdl.elems;

elem_center = ...
    (nodes(elems(:,1), :) + ...
     nodes(elems(:,2), :) + ...
     nodes(elems(:,3), :) + ...
     nodes(elems(:,4), :)) / 4;

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

x_all = [min(x), max(x)];
y_all = [min(y), max(y)];
z_all = [min(z), max(z)];

fprintf('elem_center size = %d × %d\n', size(elem_center,1), size(elem_center,2));
fprintf('x范围 %.4f ~ %.4f\n', x_all(1), x_all(2));
fprintf('y范围 %.4f ~ %.4f\n', y_all(1), y_all(2));
fprintf('z范围 %.4f ~ %.4f\n', z_all(1), z_all(2));
fprintf('sigma0 = %.6e S/m\n', sigma0);
fprintf('rho0 = %.6f Ohm·m\n', rho0);

%% =========================
% 3. 选择累计或相邻差分结果
%% =========================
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

%% =========================
% 4. Δsigma 转换为 Δrho
%% =========================
% 注意：
% 这里沿用你刚刚二维图效果较好的符号。
% 如果你发现三维异常方向反了，再把前面的负号去掉。
drho_all = - dsigma_all ./ (sigma0^2);

fprintf('\nΔrho 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:)), max(drho_all(:)));

%% =========================
% 5. 三维异常体参数
%% =========================
% 这个值对应你二维图里的红色包络线阈值
% 越接近 -10，保留范围越大；
% 越接近 -20，保留范围越小。
mask_level = -12;

% 显示色标范围
drho_min = -20;
drho_max = -10;

% 注浆口位置
xin = 1.0;
yin = 1.0;
zin = -0.30;

% 三维插值网格密度
% 如果运行较慢，可以降低到 60,60,40
nxg = 80;
nyg = 80;
nzg = 55;

% 是否平滑三维场
do_smooth = true;
smooth_kernel = 3;

% 是否只保留与注浆口附近连通的低阻体
% 推荐 true，可以去掉远处孤立异常体
keep_inlet_connected = true;
inlet_search_radius = 0.25;

fprintf('\nmask_level = %.2f Ohm·m\n', mask_level);
fprintf('显示色标范围 = %.2f ~ %.2f Ohm·m\n', drho_min, drho_max);

%% =========================
% 6. 三维规则网格
%% =========================
xq = linspace(x_all(1), x_all(2), nxg);
yq = linspace(y_all(1), y_all(2), nyg);
zq = linspace(z_all(1), z_all(2), nzg);

[Xq, Yq, Zq] = meshgrid(xq, yq, zq);

%% =========================
% 7. 蓝色色标
%% =========================
ncol = 256;
blue_map = [ ...
    linspace(0.00, 0.75, ncol)', ...
    linspace(0.00, 0.88, ncol)', ...
    linspace(0.35, 1.00, ncol)' ...
];

%% =========================
% 8. 绘图
%% =========================
time_list = 2:4;

figure('Color','w','Position',[50 100 1500 520]);

masked_volume = struct();

for k = 1:length(time_list)

    tt = time_list(k);

    fprintf('\n正在处理 %s ...\n', time_labels{k});

    %% 8.1 插值到三维规则网格
    F = scatteredInterpolant(x, y, z, drho_all(:,tt), ...
                             'natural', 'none');

    V = F(Xq, Yq, Zq);

    if do_smooth
        V = smooth3(V, 'box', smooth_kernel);
    end

    fprintf('%s: 插值后 V 范围 = %.6e ~ %.6e Ohm·m\n', ...
        time_labels{k}, min(V(:),[],'omitnan'), max(V(:),[],'omitnan'));

    %% 8.2 构造三维低阻异常掩膜
    % 保留 Δrho <= mask_level 的区域
    BW = ~isnan(V) & V <= mask_level;

    fprintf('%s: 初始低阻体体素数 = %d\n', time_labels{k}, nnz(BW));

    %% 8.3 可选：只保留与注浆口连通的异常体
    if keep_inlet_connected && nnz(BW) > 0

        try
            CC = bwconncomp(BW, 26);

            dist_inlet = sqrt((Xq - xin).^2 + ...
                              (Yq - yin).^2 + ...
                              (Zq - zin).^2);

            inlet_mask = dist_inlet <= inlet_search_radius;

            inlet_components = [];

            for ci = 1:CC.NumObjects
                voxels = CC.PixelIdxList{ci};
                if any(inlet_mask(voxels))
                    inlet_components(end+1) = ci; %#ok<SAGROW>
                end
            end

            BW_conn = false(size(BW));

            if isempty(inlet_components)
                warning('%s: 没有找到与注浆口连通的异常体，改为保留最大连通体。', time_labels{k});

                comp_sizes = cellfun(@numel, CC.PixelIdxList);
                [~, max_id] = max(comp_sizes);
                BW_conn(CC.PixelIdxList{max_id}) = true;
            else
                for ci = inlet_components
                    BW_conn(CC.PixelIdxList{ci}) = true;
                end
            end

            BW = BW_conn;

            fprintf('%s: 连通筛选后体素数 = %d\n', time_labels{k}, nnz(BW));

        catch ME
            warning('连通体筛选失败，跳过。错误信息：%s', ME.message);
        end
    end

    %% 8.4 圈外/异常体外置 0
    V_masked = V;
    V_masked(~BW) = 0;

    % 显示用：异常体外隐藏
    V_show = V_masked;
    V_show(~BW) = NaN;

    masked_volume(k).time_label = time_labels{k};
    masked_volume(k).V_masked = V_masked;
    masked_volume(k).BW = BW;
    masked_volume(k).xq = xq;
    masked_volume(k).yq = yq;
    masked_volume(k).zq = zq;

    %% 8.5 绘制三维异常体
    subplot(1,3,k)
    hold on

    if nnz(BW) == 0
        title([time_labels{k}, ' 无明显低阻异常体']);
        axis off;
        continue;
    end

    % 方法1：绘制掩膜边界
    p = patch(isosurface(Xq, Yq, Zq, double(BW), 0.5));

    set(p, 'FaceColor', [0.00, 0.18, 0.85], ...
           'EdgeColor', 'none', ...
           'FaceAlpha', 0.72);

    isonormals(Xq, Yq, Zq, double(BW), p);

    % 注浆口
    plot3(xin, yin, zin, 'kp', ...
          'MarkerSize', 14, ...
          'MarkerFaceColor', 'y');

    text(xin+0.03, yin+0.03, zin, 'inlet', ...
         'FontSize', 10, 'Color', 'k');

    % 模型边界框
    draw_box(x_all, y_all, z_all);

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

    view(45, 22);
    camlight headlight;
    lighting gouraud;

    title(sprintf('%s', time_labels{k}));

    hold off
end

sgtitle(sprintf('%s，阈值 Δρ ≤ %.1f Ω·m', fig_title, mask_level));

%% =========================
% 9. 保存三维结果
%% =========================
save(fullfile(filepath1, 'eidors_3d_masked_low_resistivity_volume.mat'), ...
    'masked_volume', ...
    'mask_level', 'drho_min', 'drho_max', ...
    'mode_type', ...
    'xin', 'yin', 'zin', ...
    'x_all', 'y_all', 'z_all', '-v7.3');

fprintf('\n已保存三维低阻异常体结果：\n%s\n', ...
    fullfile(filepath1, 'eidors_3d_masked_low_resistivity_volume.mat'));

%% =========================
% 辅助函数：画边界框
%% =========================
function draw_box(xlimv, ylimv, zlimv)

    x1 = xlimv(1); x2 = xlimv(2);
    y1 = ylimv(1); y2 = ylimv(2);
    z1 = zlimv(1); z2 = zlimv(2);

    % 底面
    plot3([x1 x2 x2 x1 x1], [y1 y1 y2 y2 y1], [z1 z1 z1 z1 z1], ...
          'k-', 'LineWidth', 0.6);

    % 顶面
    plot3([x1 x2 x2 x1 x1], [y1 y1 y2 y2 y1], [z2 z2 z2 z2 z2], ...
          'k-', 'LineWidth', 0.6);

    % 竖边
    plot3([x1 x1], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.6);
    plot3([x2 x2], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.6);
    plot3([x2 x2], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.6);
    plot3([x1 x1], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.6);

end