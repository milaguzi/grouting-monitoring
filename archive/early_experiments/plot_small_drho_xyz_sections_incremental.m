%% plot_small_drho_negative_xyz_sections_incremental.m
% 小模型相邻时刻差分反演结果：
% 绘制电阻率变化量 Δrho (Ohm·m)
% 只保留负值（低阻异常区）
%
% 三列：
%   t2-t1, t3-t2, t4-t3
%
% 三行：
%   x截面, y截面, z截面

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% =========================
% 1. 参数设置
%% =========================
% 经过注浆口的三个截面
x0 = 1.0;       % x截面：固定 x=1.0，画 y-z
y0 = 1.0;       % y截面：固定 y=1.0，画 x-z
z0 = -0.30;     % z截面：固定 z=-0.30，画 x-y

% 截面厚度
tol_x = 0.06;
tol_y = 0.06;
tol_z = 0.05;

% 插值网格密度
nxg = 180;
nyg = 180;
nzg = 150;

% 是否设置阈值，去掉非常小的负值噪声
use_threshold = true;
drho_threshold = -0.05;   % 只保留 Δrho <= -0.05 Ω·m 的区域
% 如果你想保留所有负值，可把 use_threshold = false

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
% 3. 由电导率扰动计算电阻率变化量
%% =========================
% dm_fine_all 近似视为相邻时刻之间的电导率变化 Δsigma
sigma_eq = sigma0 + dm_fine_all;

bad_sigma = sigma_eq <= 0;
if any(bad_sigma(:))
    warning('存在 sigma <= 0 的值，已设为 NaN。');
    sigma_eq(bad_sigma) = NaN;
end

rho0 = 1 / sigma0;      % 背景电阻率
rho_eq = 1 ./ sigma_eq; % 等效电阻率

% 电阻率变化量（单位：Ohm·m）
drho_all = rho_eq - rho0;

fprintf('背景电阻率 rho0 = %.6f Ohm·m\n', rho0);
fprintf('drho_all 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:),[],'omitnan'), max(drho_all(:),[],'omitnan'));

%% =========================
% 4. 只保留负值
%% =========================
plot_data = drho_all;

% 只保留负值，正值和0设为 NaN
plot_data(plot_data >= 0) = NaN;

% 可选：进一步去掉很弱的负值噪声
if use_threshold
    plot_data(plot_data > drho_threshold) = NaN;
end

fprintf('保留负值后的 plot_data 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(plot_data(:),[],'omitnan'), max(plot_data(:),[],'omitnan'));

%% =========================
% 5. 统一色标
%% =========================
time_list = 2:4;   % t2-t1, t3-t2, t4-t3
time_labels = {'t2 - t1', 't3 - t2', 't4 - t3'};

valid_vals = plot_data(:, time_list);
valid_vals = valid_vals(~isnan(valid_vals));

if isempty(valid_vals)
    error('当前筛选条件下没有可显示的负值数据，请放宽阈值。');
end

% 色标范围：从最负值到 0
cmin = prctile(valid_vals, 2);   % 更负
cmax = 0;

if ~isfinite(cmin)
    cmin = min(valid_vals);
end

fprintf('统一色标范围 = %.6e ~ %.6e Ohm·m\n', cmin, cmax);

%% =========================
% 6. 插值网格
%% =========================
% x截面 -> y-z
yq1 = linspace(y_all(1), y_all(2), nyg);
zq1 = linspace(z_all(1), z_all(2), nzg);
[Yq1, Zq1] = meshgrid(yq1, zq1);

% y截面 -> x-z
xq2 = linspace(x_all(1), x_all(2), nxg);
zq2 = linspace(z_all(1), z_all(2), nzg);
[Xq2, Zq2] = meshgrid(xq2, zq2);

% z截面 -> x-y
xq3 = linspace(x_all(1), x_all(2), nxg);
yq3 = linspace(y_all(1), y_all(2), nyg);
[Xq3, Yq3] = meshgrid(xq3, yq3);

%% =========================
% 7. 绘图
%% =========================
figure('Color','w','Position',[80 40 1350 930]);

for k = 1:length(time_list)

    tt = time_list(k);

    %% ---------- 第1行：x截面，固定 x=x0，画 y-z ----------
    idx_x = abs(x - x0) <= tol_x & ~isnan(plot_data(:,tt));

    subplot(3,3,k)

    if sum(idx_x) >= 10
        Fx = scatteredInterpolant(y(idx_x), z(idx_x), plot_data(idx_x,tt), ...
                                  'natural', 'none');
        Vx = Fx(Yq1, Zq1);

        contourf(Yq1, Zq1, Vx, 24, 'LineColor', 'none');
        axis equal tight;
        xlim([y_all(1), y_all(2)]);
        ylim([z_all(1), z_all(2)]);
        set(gca, 'YDir', 'normal');
        caxis([cmin cmax]);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega\cdotm)');

        xlabel('y / m');
        ylabel('z / m');
        title(sprintf('x = %.2f m, %s', x0, time_labels{k}));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('x = %.2f m, %s (无明显负异常)', x0, time_labels{k}));
    end

    %% ---------- 第2行：y截面，固定 y=y0，画 x-z ----------
    idx_y = abs(y - y0) <= tol_y & ~isnan(plot_data(:,tt));

    subplot(3,3,3+k)

    if sum(idx_y) >= 10
        Fy = scatteredInterpolant(x(idx_y), z(idx_y), plot_data(idx_y,tt), ...
                                  'natural', 'none');
        Vy = Fy(Xq2, Zq2);

        contourf(Xq2, Zq2, Vy, 24, 'LineColor', 'none');
        axis equal tight;
        xlim([x_all(1), x_all(2)]);
        ylim([z_all(1), z_all(2)]);
        set(gca, 'YDir', 'normal');
        caxis([cmin cmax]);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega\cdotm)');

        xlabel('x / m');
        ylabel('z / m');
        title(sprintf('y = %.2f m, %s', y0, time_labels{k}));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('y = %.2f m, %s (无明显负异常)', y0, time_labels{k}));
    end

    %% ---------- 第3行：z截面，固定 z=z0，画 x-y ----------
    idx_z = abs(z - z0) <= tol_z & ~isnan(plot_data(:,tt));

    subplot(3,3,6+k)

    if sum(idx_z) >= 10
        Fz = scatteredInterpolant(x(idx_z), y(idx_z), plot_data(idx_z,tt), ...
                                  'natural', 'none');
        Vz = Fz(Xq3, Yq3);

        contourf(Xq3, Yq3, Vz, 24, 'LineColor', 'none');
        axis equal tight;
        xlim([x_all(1), x_all(2)]);
        ylim([y_all(1), y_all(2)]);
        caxis([cmin cmax]);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega\cdotm)');

        xlabel('x / m');
        ylabel('y / m');
        title(sprintf('z = %.2f m, %s', z0, time_labels{k}));

        hold on;
        plot(1, 1, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, 1.03, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('z = %.2f m, %s (无明显负异常)', z0, time_labels{k}));
    end

    fprintf('%s: x截面点数=%d, y截面点数=%d, z截面点数=%d\n', ...
        time_labels{k}, sum(idx_x), sum(idx_y), sum(idx_z));
end

sgtitle('小模型相邻时刻差分反演电阻率变化图（仅保留负值）');