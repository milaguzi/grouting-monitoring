%% plot_small_resistivity_xyz_sections_incremental.m
% 相邻时刻差分反演结果：
% t2-t1, t3-t2, t4-t3
% 绘制 x / y / z 三个截面的绝对电阻率连续云图

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取结果
load(fullfile(filepath1, 'small_fast_timelapse_result_incremental.mat'), ...
    'dm_fine_all', 'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'x_ref', 'y_ref', 'z_ref', ...
    'sigma0');

fprintf('dm_fine_all size = %d × %d\n', size(dm_fine_all,1), size(dm_fine_all,2));
fprintf('elem_center size = %d × %d\n', size(elem_center,1), size(elem_center,2));
fprintf('sigma0 = %.6e S/m\n', sigma0);

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

%% 2. 转换为绝对电阻率
% 近似认为 dm_fine_all 是相邻时刻之间的电导率扰动
% 这里为了绘图，直接构造每个差分时刻对应的等效电阻率
sigma_all = sigma0 + dm_fine_all;

bad_sigma = sigma_all <= 0;
if any(bad_sigma(:))
    warning('存在 sigma <= 0 的值，已设为 NaN。');
    sigma_all(bad_sigma) = NaN;
end

rho_all = 1 ./ sigma_all;   % Ohm·m
rho0 = 1 / sigma0;

fprintf('背景电阻率 rho0 = %.4f Ohm·m\n', rho0);
fprintf('rho_all 范围 = %.4f ~ %.4f Ohm·m\n', ...
    min(rho_all(:),[],'omitnan'), max(rho_all(:),[],'omitnan'));

%% 3. 设定三个截面位置（经过注浆口）
x0 = 1.0;      % x 截面：固定 x = 1.0，画 y-z
y0 = 1.0;      % y 截面：固定 y = 1.0，画 x-z
z0 = -0.30;    % z 截面：固定 z = -0.30，画 x-y

% 截面厚度
tol_x = 0.06;
tol_y = 0.06;
tol_z = 0.05;

%% 4. 插值网格
% x截面 -> y-z
nyg = 180;
nzg = 150;
yq1 = linspace(y_all(1), y_all(2), nyg);
zq1 = linspace(z_all(1), z_all(2), nzg);
[Yq1, Zq1] = meshgrid(yq1, zq1);

% y截面 -> x-z
nxg = 180;
xq2 = linspace(x_all(1), x_all(2), nxg);
zq2 = linspace(z_all(1), z_all(2), nzg);
[Xq2, Zq2] = meshgrid(xq2, zq2);

% z截面 -> x-y
xq3 = linspace(x_all(1), x_all(2), nxg);
yq3 = linspace(y_all(1), y_all(2), nyg);
[Xq3, Yq3] = meshgrid(xq3, yq3);

%% 5. 统一色标
% 这里只看 t=2,3,4，对应：
%   t2-t1, t3-t2, t4-t3
time_list = 2:4;

vals = rho_all(:, time_list);
cmin = prctile(vals(:), 2);
cmax = prctile(vals(:), 98);

if ~isfinite(cmin) || ~isfinite(cmax) || cmin == cmax
    cmin = min(vals(:),[],'omitnan');
    cmax = max(vals(:),[],'omitnan');
end

fprintf('统一电阻率色标范围：%.4f ~ %.4f Ohm·m\n', cmin, cmax);

%% 6. 图题标签
time_labels = {'t2 - t1', 't3 - t2', 't4 - t3'};

%% 7. 绘制 3×3 图
figure('Color','w','Position',[80 40 1350 930]);

for k = 1:length(time_list)

    tt = time_list(k);

    %% ===== 第1行：x截面，固定 x=x0，画 y-z =====
    idx_x = abs(x - x0) <= tol_x & ~isnan(rho_all(:,tt));

    subplot(3,3,k)

    if sum(idx_x) >= 10
        Fx = scatteredInterpolant(y(idx_x), z(idx_x), rho_all(idx_x,tt), ...
                                  'natural', 'none');
        Vx = Fx(Yq1, Zq1);

        contourf(Yq1, Zq1, Vx, 24, 'LineColor', 'none');
        axis equal tight;
        xlim([y_all(1), y_all(2)]);
        ylim([z_all(1), z_all(2)]);
        set(gca, 'YDir', 'normal');
        caxis([cmin cmax]);

        cb = colorbar;
        ylabel(cb, '\rho (\Omega\cdotm)');

        xlabel('y / m');
        ylabel('z / m');
        title(sprintf('x = %.2f m, %s', x0, time_labels{k}));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('x = %.2f m, %s (点太少)', x0, time_labels{k}));
    end

    %% ===== 第2行：y截面，固定 y=y0，画 x-z =====
    idx_y = abs(y - y0) <= tol_y & ~isnan(rho_all(:,tt));

    subplot(3,3,3+k)

    if sum(idx_y) >= 10
        Fy = scatteredInterpolant(x(idx_y), z(idx_y), rho_all(idx_y,tt), ...
                                  'natural', 'none');
        Vy = Fy(Xq2, Zq2);

        contourf(Xq2, Zq2, Vy, 24, 'LineColor', 'none');
        axis equal tight;
        xlim([x_all(1), x_all(2)]);
        ylim([z_all(1), z_all(2)]);
        set(gca, 'YDir', 'normal');
        caxis([cmin cmax]);

        cb = colorbar;
        ylabel(cb, '\rho (\Omega\cdotm)');

        xlabel('x / m');
        ylabel('z / m');
        title(sprintf('y = %.2f m, %s', y0, time_labels{k}));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('y = %.2f m, %s (点太少)', y0, time_labels{k}));
    end

    %% ===== 第3行：z截面，固定 z=z0，画 x-y =====
    idx_z = abs(z - z0) <= tol_z & ~isnan(rho_all(:,tt));

    subplot(3,3,6+k)

    if sum(idx_z) >= 10
        Fz = scatteredInterpolant(x(idx_z), y(idx_z), rho_all(idx_z,tt), ...
                                  'natural', 'none');
        Vz = Fz(Xq3, Yq3);

        contourf(Xq3, Yq3, Vz, 24, 'LineColor', 'none');
        axis equal tight;
        xlim([x_all(1), x_all(2)]);
        ylim([y_all(1), y_all(2)]);
        caxis([cmin cmax]);

        cb = colorbar;
        ylabel(cb, '\rho (\Omega\cdotm)');

        xlabel('x / m');
        ylabel('y / m');
        title(sprintf('z = %.2f m, %s', z0, time_labels{k}));

        hold on;
        plot(1, 1, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, 1.03, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('z = %.2f m, %s (点太少)', z0, time_labels{k}));
    end

    fprintf('%s: x截面点数=%d, y截面点数=%d, z截面点数=%d\n', ...
        time_labels{k}, sum(idx_x), sum(idx_y), sum(idx_z));
end

sgtitle('小模型相邻时刻差分反演电阻率图（x / y / z 三截面）');