%% plot_small_resistivity_xyz_sections.m
% 绘制小模型 x / y / z 三个截面的绝对电阻率连续云图
% 使用多尺度反演结果
% 输入：small_fast_timelapse_result_multiscale.mat

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取结果
load(fullfile(filepath1, 'small_fast_timelapse_result_multiscale.mat'), ...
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

%% 2. 计算绝对电阻率
% 将 dm_fine_all 近似看作电导率扰动 Δsigma
sigma_all = sigma0 + dm_fine_all;

bad_sigma = sigma_all <= 0;
if any(bad_sigma(:))
    warning('存在 sigma <= 0 的值，已设为 NaN。');
    sigma_all(bad_sigma) = NaN;
end

rho_all = 1 ./ sigma_all;   % 绝对电阻率，单位 Ohm·m
rho0 = 1 / sigma0;

fprintf('背景电阻率 rho0 = %.4f Ohm·m\n', rho0);
fprintf('rho_all 范围 = %.4f ~ %.4f Ohm·m\n', ...
    min(rho_all(:),[],'omitnan'), max(rho_all(:),[],'omitnan'));

%% 3. 三个截面位置（经过注浆口）
x0 = 1.0;      % x 截面：固定 x = 1.0，画 y-z 平面
y0 = 1.0;      % y 截面：固定 y = 1.0，画 x-z 平面
z0 = -0.30;    % z 截面：固定 z = -0.30，画 x-y 平面

% 截面厚度
tol_x = 0.05;
tol_y = 0.05;
tol_z = 0.05;

%% 4. 插值网格
% x 截面 -> y-z 平面
nyg = 160;
nzg = 140;
yq1 = linspace(y_all(1), y_all(2), nyg);
zq1 = linspace(z_all(1), z_all(2), nzg);
[Yq1, Zq1] = meshgrid(yq1, zq1);

% y 截面 -> x-z 平面
nxg = 160;
xq2 = linspace(x_all(1), x_all(2), nxg);
zq2 = linspace(z_all(1), z_all(2), nzg);
[Xq2, Zq2] = meshgrid(xq2, zq2);

% z 截面 -> x-y 平面
xq3 = linspace(x_all(1), x_all(2), nxg);
yq3 = linspace(y_all(1), y_all(2), nyg);
[Xq3, Yq3] = meshgrid(xq3, yq3);

%% 5. 统一色标
time_list = 2:4;   % t2-t1, t3-t1, t4-t1

vals = rho_all(:, time_list);
cmin = prctile(vals(:), 2);
cmax = prctile(vals(:), 98);

if ~isfinite(cmin) || ~isfinite(cmax) || cmin == cmax
    cmin = min(vals(:),[],'omitnan');
    cmax = max(vals(:),[],'omitnan');
end

fprintf('统一电阻率色标范围：%.4f ~ %.4f Ohm·m\n', cmin, cmax);

%% 6. 绘图：每一列对应一个时刻，每一行对应一个截面
figure('Color','w','Position',[100 60 1300 900]);

for k = 1:length(time_list)

    tt = time_list(k);

    %% ===== 第1行：x截面（固定 x=x0，画 y-z） =====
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
        colorbar;

        xlabel('y / m');
        ylabel('z / m');
        title(sprintf('x = %.2f m, t%d - t1', x0, tt));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('x = %.2f m, t%d - t1 (点太少)', x0, tt));
    end

    %% ===== 第2行：y截面（固定 y=y0，画 x-z） =====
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
        colorbar;

        xlabel('x / m');
        ylabel('z / m');
        title(sprintf('y = %.2f m, t%d - t1', y0, tt));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('y = %.2f m, t%d - t1 (点太少)', y0, tt));
    end

    %% ===== 第3行：z截面（固定 z=z0，画 x-y） =====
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
        colorbar;

        xlabel('x / m');
        ylabel('y / m');
        title(sprintf('z = %.2f m, t%d - t1', z0, tt));

        hold on;
        plot(1, 1, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, 1.03, 'inlet', 'FontSize', 9);
        hold off;
    else
        axis off;
        title(sprintf('z = %.2f m, t%d - t1 (点太少)', z0, tt));
    end

    fprintf('t%d: x截面点数=%d, y截面点数=%d, z截面点数=%d\n', ...
        tt, sum(idx_x), sum(idx_y), sum(idx_z));
end

sgtitle('小模型 x / y / z 三个截面的绝对电阻率图');