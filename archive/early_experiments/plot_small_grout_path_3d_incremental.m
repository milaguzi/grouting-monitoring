%% plot_small_grout_path_3d_incremental.m
% 小模型相邻时刻差分反演结果
% 只显示电阻率降低区（低阻异常体）
% 用三维等值面显示浆液可能流动路径
%
% 三个时间段：
%   t2-t1, t3-t2, t4-t3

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

% 低阻异常阈值（单位：Ohm·m）
% 阈值越大，保留的异常越少，路径越“干净”
% 阈值越小，保留更多细节，也更容易出现噪声
thr = 0.05;

% 是否平滑
do_smooth = true;

% 三维插值网格密度
nxg = 70;
nyg = 70;
nzg = 45;

%% =========================
% 2. 读取结果
%% =========================
load(fullfile(filepath1, 'small_fast_timelapse_result_incremental.mat'), ...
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

% 只取低阻异常强度（电阻率降低）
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

%% =========================
% 5. 绘图
%% =========================
time_list = 2:4;
time_labels = {'t2 - t1', 't3 - t2', 't4 - t3'};

figure('Color','w','Position',[50 100 1500 500]);

for k = 1:length(time_list)

    tt = time_list(k);

    % 当前时刻低阻异常强度
    val = low_anom_all(:,tt);

    % 插值到规则网格
    F = scatteredInterpolant(x, y, z, val, 'natural', 'none');
    V = F(Xq, Yq, Zq);

    % 空值设为 0
    V(isnan(V)) = 0;

    % 平滑
    if do_smooth
        V = smooth3(V, 'box', 5);
    end

    % 小于阈值的弱异常置 0
    V(V < thr) = 0;

    subplot(1,3,k)
    hold on

    % 如果没有达到阈值的异常
    if max(V(:)) <= 0
        title([time_labels{k}, ' (无明显低阻异常体)']);
        axis off
        continue;
    end

    % 提取等值面
    p = patch(isosurface(Xq, Yq, Zq, V, thr));
    isonormals(Xq, Yq, Zq, V, p);
    isocolors(Xq, Yq, Zq, V, p);

    set(p, 'FaceColor', 'interp', ...
           'EdgeColor', 'none', ...
           'FaceAlpha', 0.85);

    % 注浆口
    plot3(xin, yin, zin, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
    text(xin+0.03, yin+0.03, zin, 'inlet', 'FontSize', 10);

    % 坐标轴与外框
    xlabel('X (m)');
    ylabel('Y (m)');
    zlabel('Z (m)');

    xlim([x_all(1), x_all(2)]);
    ylim([y_all(1), y_all(2)]);
    zlim([z_all(1), z_all(2)]);

    grid on
    box on
    axis tight
    daspect([1 1 0.8])
    view(45, 20)

    colormap(jet)
    cb = colorbar;
    ylabel(cb, 'Low-resistivity anomaly |\Delta\rho| (\Omega\cdotm)');

    caxis([thr, max(V(:))]);

    camlight headlight
    lighting gouraud

    title(sprintf('%s', time_labels{k}));

    hold off

    fprintf('%s: max(V)=%.6f Ohm·m\n', time_labels{k}, max(V(:)));
end

sgtitle('小模型相邻时刻差分反演低阻异常体（浆液流动路径可视化）');