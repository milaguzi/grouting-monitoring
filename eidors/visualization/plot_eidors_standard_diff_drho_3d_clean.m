%% plot_eidors_standard_diff_drho_3d_clean.m
% 改进版三维低阻异常体显示
% 目标：尽量接近你给的图2效果
% 特点：
% 1) 更严格阈值
% 2) linear 插值，减少扩散
% 3) 不做 smooth3，避免异常膨胀
% 4) 只在注浆通道附近显示
% 5) 删除接触模型边界的连通体
% 6) 只保留与注浆口附近相关的主异常体

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 选择反演类型
mode_type = 'cumulative';
% mode_type = 'incremental';

%% 2. 读取数据
load(fullfile(filepath1, 'eidors_standard_diff_result.mat'), ...
    'fmdl', 'dsigma_cum', 'dsigma_inc', 'sigma0', 'rho0');

nodes = fmdl.nodes;
elems = fmdl.elems;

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

fprintf('elem_center size = %d × %d\n', size(elem_center,1), size(elem_center,2));
fprintf('x范围 %.4f ~ %.4f\n', x_all(1), x_all(2));
fprintf('y范围 %.4f ~ %.4f\n', y_all(1), y_all(2));
fprintf('z范围 %.4f ~ %.4f\n', z_all(1), z_all(2));
fprintf('sigma0 = %.6e S/m\n', sigma0);
fprintf('rho0 = %.6f Ohm·m\n', rho0);

%% 3. 选择累计或相邻差分
switch lower(mode_type)
    case 'cumulative'
        dsigma_all = dsigma_cum;
        time_labels = {'t2 - t1', 't3 - t1', 't4 - t1'};
        fig_title = 'EIDORS标准累计差分反演三维低阻异常体（改进版）';
    case 'incremental'
        dsigma_all = dsigma_inc;
        time_labels = {'t2 - t1', 't3 - t2', 't4 - t3'};
        fig_title = 'EIDORS标准相邻差分反演三维低阻异常体（改进版）';
    otherwise
        error('mode_type 只能是 cumulative 或 incremental');
end

%% 4. Δsigma -> Δrho
% 如果你的蓝色区域对应低阻，这里保留这个写法
drho_all = - dsigma_all ./ (sigma0^2);

fprintf('\nΔrho 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:)), max(drho_all(:)));

%% 5. 注浆口位置
xin = 1.0;
yin = 1.0;
zin = -0.30;

%% 6. 裂缝导向 ROI（核心）
% 你之前给过一条裂缝中心线：
P1 = [0.45, 1.25, -0.30];
P2 = [1.45, 0.85, -0.30];

dvec = P2 - P1;
L = norm(dvec);
edir = dvec / L;

% 裂缝带控制参数（非常关键）
s_pad = 0.12;        % 沿裂缝方向向两端延伸
half_width = 0.22;   % 裂缝横向半宽
half_thick = 0.18;   % 垂向半厚

% 再加一个整体显示范围限制，避免太深和太远
x_roi = [0.25, 1.70];
y_roi = [0.35, 1.65];
z_roi = [-0.60, -0.05];

%% 7. 三维网格
nxg = 80;
nyg = 80;
nzg = 45;

xq = linspace(x_all(1), x_all(2), nxg);
yq = linspace(y_all(1), y_all(2), nyg);
zq = linspace(z_all(1), z_all(2), nzg);

[Xq, Yq, Zq] = meshgrid(xq, yq, zq);

%% 8. 不同时间步可用不同阈值（推荐）
% 这样会比统一 -12 更合理
mask_levels = [-11.5, -13.5, -15.0];
% 若想更小，可试：
% mask_levels = [-12.0, -14.0, -16.0];

fprintf('\nmask levels:\n');
disp(mask_levels);

%% 9. 颜色
face_color = [0.00 0.85 0.90];   % 青蓝色，更接近你图2
edge_color = 'none';
face_alpha = 0.95;

%% 10. 保存结果
masked_volume = struct();

%% 11. 绘图
figure('Color','w','Position',[60 100 1500 520]);

for k = 1:3

    tt = k + 1;
    mask_level = mask_levels(k);

    fprintf('\n正在处理 %s ...\n', time_labels{k});
    fprintf('当前阈值 mask_level = %.2f Ohm·m\n', mask_level);

    %% 11.1 三维插值（改成 linear）
    F = scatteredInterpolant(x, y, z, drho_all(:,tt), 'linear', 'none');
    V = F(Xq, Yq, Zq);

    fprintf('%s: 插值后 V 范围 = %.6e ~ %.6e Ohm·m\n', ...
        time_labels{k}, min(V(:),[],'omitnan'), max(V(:),[],'omitnan'));

    %% 11.2 裂缝导向 ROI
    RX = Xq - P1(1);
    RY = Yq - P1(2);
    RZ = Zq - P1(3);

    s = RX*edir(1) + RY*edir(2) + RZ*edir(3);

    Xproj = P1(1) + s*edir(1);
    Yproj = P1(2) + s*edir(2);
    Zproj = P1(3) + s*edir(3);

    dist_cross = sqrt((Xq - Xproj).^2 + (Yq - Yproj).^2);
    dist_vert  = abs(Zq - P1(3));

    roi_fracture = ...
        s >= -s_pad & s <= (L + s_pad) & ...
        dist_cross <= half_width & ...
        dist_vert <= half_thick;

    roi_box = ...
        Xq >= x_roi(1) & Xq <= x_roi(2) & ...
        Yq >= y_roi(1) & Yq <= y_roi(2) & ...
        Zq >= z_roi(1) & Zq <= z_roi(2);

    ROI = roi_fracture & roi_box;

    %% 11.3 构造异常体掩膜
    BW = ~isnan(V) & (V <= mask_level) & ROI;

    fprintf('%s: ROI内初始低阻体体素数 = %d\n', time_labels{k}, nnz(BW));

    if nnz(BW) == 0
        subplot(1,3,k);
        axis off;
        title([time_labels{k}, ' 无异常体']);
        continue;
    end

    %% 11.4 删除接触边界的连通体
    CC = bwconncomp(BW, 26);

    % 边界体素
    boundary_mask = false(size(BW));
    boundary_mask(1,:,:) = true;
    boundary_mask(end,:,:) = true;
    boundary_mask(:,1,:) = true;
    boundary_mask(:,end,:) = true;
    boundary_mask(:,:,1) = true;
    boundary_mask(:,:,end) = true;

    BW2 = false(size(BW));
    kept_ids = [];

    for ci = 1:CC.NumObjects
        vox = CC.PixelIdxList{ci};

        % 去掉碰到模型边界的连通体
        if any(boundary_mask(vox))
            continue;
        end

        kept_ids(end+1) = ci; %#ok<SAGROW>
    end

    if isempty(kept_ids)
        warning('%s: 去边界后没有连通体，改为保留原始最大连通体。', time_labels{k});
        comp_sizes = cellfun(@numel, CC.PixelIdxList);
        [~, imax] = max(comp_sizes);
        BW2(CC.PixelIdxList{imax}) = true;
    else
        % 进一步：只保留靠近注浆口的主连通体
        dist_inlet = sqrt((Xq - xin).^2 + (Yq - yin).^2 + (Zq - zin).^2);

        found_seed = false;
        for ci = kept_ids
            vox = CC.PixelIdxList{ci};
            if min(dist_inlet(vox)) <= 0.35
                BW2(vox) = true;
                found_seed = true;
            end
        end

        if ~found_seed
            % 如果没有直接连到注浆口，就保留 kept_ids 中最大的一个
            sizes2 = zeros(size(kept_ids));
            for ii = 1:numel(kept_ids)
                sizes2(ii) = numel(CC.PixelIdxList{kept_ids(ii)});
            end
            [~, imax2] = max(sizes2);
            BW2(CC.PixelIdxList{kept_ids(imax2)}) = true;
        end
    end

    BW = BW2;

    fprintf('%s: 去边界/保主连通体后体素数 = %d\n', time_labels{k}, nnz(BW));

    if nnz(BW) == 0
        subplot(1,3,k);
        axis off;
        title([time_labels{k}, ' 处理后无异常体']);
        continue;
    end

    %% 11.5 生成真正用于保存的数据
    V_masked = V;
    V_masked(~BW) = 0;

    masked_volume(k).time_label = time_labels{k};
    masked_volume(k).V_masked = V_masked;
    masked_volume(k).BW = BW;
    masked_volume(k).mask_level = mask_level;
    masked_volume(k).xq = xq;
    masked_volume(k).yq = yq;
    masked_volume(k).zq = zq;

    %% 11.6 绘图
    subplot(1,3,k);
    hold on

    % 用二值体边界绘制
    p = patch(isosurface(Xq, Yq, Zq, double(BW), 0.5));
    isonormals(Xq, Yq, Zq, double(BW), p);

    set(p, 'FaceColor', face_color, ...
           'EdgeColor', edge_color, ...
           'FaceAlpha', face_alpha);

    % 注浆口
    plot3(xin, yin, zin, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y');
    text(xin+0.03, yin+0.03, zin, 'inlet', 'FontSize', 10);

    % 裂缝中心线
    plot3([P1(1), P2(1)], [P1(2), P2(2)], [P1(3), P2(3)], ...
        'k--', 'LineWidth', 1.2);

    % 边界框
    x1 = x_all(1); x2 = x_all(2);
    y1 = y_all(1); y2 = y_all(2);
    z1 = z_all(1); z2 = z_all(2);

    plot3([x1 x2 x2 x1 x1], [y1 y1 y2 y2 y1], [z1 z1 z1 z1 z1], 'k-', 'LineWidth', 0.5);
    plot3([x1 x2 x2 x1 x1], [y1 y1 y2 y2 y1], [z2 z2 z2 z2 z2], 'k-', 'LineWidth', 0.5);
    plot3([x1 x1], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.5);
    plot3([x2 x2], [y1 y1], [z1 z2], 'k-', 'LineWidth', 0.5);
    plot3([x2 x2], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.5);
    plot3([x1 x1], [y2 y2], [z1 z2], 'k-', 'LineWidth', 0.5);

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

    view(35, 20);
    camlight headlight;
    lighting gouraud;

    title(sprintf('%s', time_labels{k}));
    hold off
end

sgtitle(fig_title);

%% 12. 保存
save(fullfile(filepath1, 'eidors_3d_clean_result.mat'), ...
    'masked_volume', 'mask_levels', ...
    'P1', 'P2', 'half_width', 'half_thick', ...
    'x_roi', 'y_roi', 'z_roi', ...
    'xin', 'yin', 'zin', '-v7.3');

fprintf('\n已保存：%s\n', fullfile(filepath1, 'eidors_3d_clean_result.mat'));