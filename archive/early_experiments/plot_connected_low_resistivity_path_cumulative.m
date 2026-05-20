%% plot_connected_low_resistivity_path_cumulative.m
% 累计差分反演结果：
% t2-t1, t3-t1, t4-t1
%
% 只保留：
% 1. 电阻率降低区 drho < 0
% 2. 低阻异常强度超过阈值
% 3. 与注浆口连通的异常体
%
% 用于显示浆液可能流动路径

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% =========================
% 1. 参数设置
%% =========================

% 注浆口位置
xin = 1.0;
yin = 1.0;
zin = -0.30;

% 低阻异常阈值，单位 Ohm·m
% 表示只保留 drho <= -thr 的区域
% 如果显示太少，减小 thr；如果噪声太多，增大 thr
thr = 0.05;

% 连通搜索半径，单位 m
% 用于判断哪个三维网格点最接近注浆口
inlet_search_radius = 0.18;

% 三维插值网格密度
nxg = 80;
nyg = 80;
nzg = 50;

% 是否平滑
do_smooth = true;

% 平滑核大小
smooth_kernel = 5;

%% =========================
% 2. 读取累计差分反演结果
%% =========================

load(fullfile(filepath1, 'small_fast_timelapse_result_multiscale.mat'), ...
    'dm_fine_all', 'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'sigma0');

fprintf('dm_fine_all size = %d × %d\n', size(dm_fine_all,1), size(dm_fine_all,2));
fprintf('elem_center size = %d × %d\n', size(elem_center,1), size(elem_center,2));
fprintf('sigma0 = %.6e S/m\n', sigma0);

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

%% =========================
% 3. 计算电阻率变化量
%% =========================

% dm_fine_all 近似视为电导率扰动
sigma_eq = sigma0 + dm_fine_all;

bad_sigma = sigma_eq <= 0;
if any(bad_sigma(:))
    warning('存在 sigma <= 0 的值，已设为 NaN。');
    sigma_eq(bad_sigma) = NaN;
end

rho0 = 1 / sigma0;
rho_eq = 1 ./ sigma_eq;

% 电阻率变化量
drho_all = rho_eq - rho0;   % Ohm·m

% 低阻异常强度：drho 越负，low_anom 越大
low_anom_all = -drho_all;
low_anom_all(low_anom_all < 0) = 0;

fprintf('背景电阻率 rho0 = %.6f Ohm·m\n', rho0);
fprintf('drho_all 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:),[],'omitnan'), max(drho_all(:),[],'omitnan'));
fprintf('low_anom_all 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(low_anom_all(:),[],'omitnan'), max(low_anom_all(:),[],'omitnan'));

%% =========================
% 4. 三维插值网格
%% =========================

xq = linspace(x_all(1), x_all(2), nxg);
yq = linspace(y_all(1), y_all(2), nyg);
zq = linspace(z_all(1), z_all(2), nzg);

[Xq, Yq, Zq] = meshgrid(xq, yq, zq);

% 找到最接近注浆口的网格点
dist_inlet = sqrt((Xq - xin).^2 + (Yq - yin).^2 + (Zq - zin).^2);
[~, inlet_linear_id] = min(dist_inlet(:));
[ix_in, iy_in, iz_in] = ind2sub(size(Xq), inlet_linear_id);

fprintf('最接近注浆口的插值网格点距离 = %.6f m\n', min(dist_inlet(:)));

%% =========================
% 5. 绘制三维连通低阻异常体
%% =========================

time_list = 2:4;
time_labels = {'t2 - t1', 't3 - t1', 't4 - t1'};

figure('Color','w','Position',[50 100 1500 520]);

for k = 1:length(time_list)

    tt = time_list(k);

    %% ---------- 当前时刻低阻异常强度 ----------
    val = low_anom_all(:,tt);

    F = scatteredInterpolant(x, y, z, val, 'natural', 'none');
    V = F(Xq, Yq, Zq);

    V(isnan(V)) = 0;

    if do_smooth
        V = smooth3(V, 'box', smooth_kernel);
    end

    %% ---------- 阈值分割 ----------
    BW = V >= thr;

    fprintf('\n%s:\n', time_labels{k});
    fprintf('阈值 thr = %.6f Ohm·m\n', thr);
    fprintf('阈值前 max(V) = %.6e\n', max(V(:)));
    fprintf('阈值后二值体素数量 = %d\n', nnz(BW));

    subplot(1,3,k)
    hold on

    if nnz(BW) == 0
        title([time_labels{k}, ' 无低阻异常']);
        axis off;
        continue;
    end

    %% ---------- 只保留与注浆口连通的部分 ----------
    CC = bwconncomp(BW, 26);

    % 找注浆口附近是否有连通体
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
        warning('%s: 没有找到与注浆口连通的低阻体，将显示最大连通体。', time_labels{k});

        comp_sizes = cellfun(@numel, CC.PixelIdxList);
        [~, max_id] = max(comp_sizes);
        BW_conn(CC.PixelIdxList{max_id}) = true;

        fprintf('未找到注浆口连通体，显示最大连通体，体素数 = %d\n', comp_sizes(max_id));
    else
        for ci = inlet_components
            BW_conn(CC.PixelIdxList{ci}) = true;
        end

        fprintf('找到与注浆口连通的低阻体数量 = %d\n', numel(inlet_components));
        fprintf('连通低阻体体素数量 = %d\n', nnz(BW_conn));
    end

    %% ---------- 仅保留连通体对应的强度 ----------
    V_show = V;
    V_show(~BW_conn) = 0;

    if max(V_show(:)) <= 0
        title([time_labels{k}, ' 无可显示连通体']);
        axis off;
        continue;
    end

    %% ---------- 绘制等值面 ----------
    p = patch(isosurface(Xq, Yq, Zq, V_show, thr));
    isonormals(Xq, Yq, Zq, V_show, p);

    set(p, 'FaceColor', [0.1 0.55 1.0], ...
           'EdgeColor', 'none', ...
           'FaceAlpha', 0.82);

    %% ---------- 注浆口 ----------
    plot3(xin, yin, zin, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y');
    text(xin+0.03, yin+0.03, zin, 'inlet', 'FontSize', 10, 'Color', 'k');

    %% ---------- 画模型边界框 ----------
    plot3([x_all(1) x_all(2) x_all(2) x_all(1) x_all(1)], ...
          [y_all(1) y_all(1) y_all(2) y_all(2) y_all(1)], ...
          [z_all(1) z_all(1) z_all(1) z_all(1) z_all(1)], ...
          'k-', 'LineWidth', 0.5);

    plot3([x_all(1) x_all(2) x_all(2) x_all(1) x_all(1)], ...
          [y_all(1) y_all(1) y_all(2) y_all(2) y_all(1)], ...
          [z_all(2) z_all(2) z_all(2) z_all(2) z_all(2)], ...
          'k-', 'LineWidth', 0.5);

    for ii = [x_all(1), x_all(2)]
        for jj = [y_all(1), y_all(2)]
            plot3([ii ii], [jj jj], [z_all(1) z_all(2)], 'k-', 'LineWidth', 0.5);
        end
    end

    %% ---------- 图形设置 ----------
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

    title(time_labels{k});

    hold off
end

sgtitle('累计差分反演：与注浆口连通的低阻异常体');