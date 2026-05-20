%% plot_eidors_standard_diff_drho_sections.m
% 绘制 EIDORS 标准差分反演结果的电阻率变化图
%
% 可选：
%   mode_type = 'cumulative'  -> t2-t1, t3-t1, t4-t1
%   mode_type = 'incremental' -> t2-t1, t3-t2, t4-t3
%
% 绘制：
%   x = 1.0 截面，y-z
%   y = 1.0 截面，x-z
%   z = -0.30 截面，x-y

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 选择绘图类型
mode_type = 'cumulative';
% mode_type = 'incremental';

%% 2. 读取结果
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

%% 3. 选择累计或相邻差分结果
switch lower(mode_type)
    case 'cumulative'
        dsigma_all = dsigma_cum;
        time_labels = {'t2 - t1', 't3 - t1', 't4 - t1'};
        fig_title = 'EIDORS标准累计差分反演：电阻率变化图';
    case 'incremental'
        dsigma_all = dsigma_inc;
        time_labels = {'t2 - t1', 't3 - t2', 't4 - t3'};
        fig_title = 'EIDORS标准相邻差分反演：电阻率变化图';
    otherwise
        error('mode_type 只能是 cumulative 或 incremental');
end

%% 4. Δsigma 转换为 Δrho
% 一阶近似：
% Δrho ≈ - Δsigma / sigma0^2
drho_all = - dsigma_all ./ (sigma0^2);

fprintf('\nΔrho 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:)), max(drho_all(:)));

%% 5. 只看低阻体可选
% 如果你只想看水导致的低阻异常，把 only_negative = true
% 低阻体对应 Δrho < 0
only_negative = true;

plot_data = drho_all;

if only_negative
    plot_data(plot_data >= 0) = NaN;
end

%% 6. 三个截面位置
x0 = 1.0;
y0 = 1.0;
z0 = -0.30;

tol_x = 0.06;
tol_y = 0.06;
tol_z = 0.05;

%% 7. 插值网格
nxg = 180;
nyg = 180;
nzg = 150;

% x截面：y-z
yq1 = linspace(y_all(1), y_all(2), nyg);
zq1 = linspace(z_all(1), z_all(2), nzg);
[Yq1, Zq1] = meshgrid(yq1, zq1);

% y截面：x-z
xq2 = linspace(x_all(1), x_all(2), nxg);
zq2 = linspace(z_all(1), z_all(2), nzg);
[Xq2, Zq2] = meshgrid(xq2, zq2);

% z截面：x-y
xq3 = linspace(x_all(1), x_all(2), nxg);
yq3 = linspace(y_all(1), y_all(2), nyg);
[Xq3, Yq3] = meshgrid(xq3, yq3);

%% 8. 统一色标
time_list = 2:4;

tmp = plot_data(:,time_list);
tmp = tmp(~isnan(tmp));

if isempty(tmp)
    error('没有可绘制数据，请检查 only_negative 设置。');
end

% 对称色标，方便看正负异常
vmax = prctile(abs(tmp(:)), 98);

if ~isfinite(vmax) || vmax <= 0
    vmax = max(abs(tmp(:)));
end

clim = [-vmax, vmax];

fprintf('统一色标范围 = %.6e ~ %.6e Ohm·m\n', clim(1), clim(2));

%% 9. 绘图
figure('Color','w','Position',[80 40 1350 930]);

for k = 1:length(time_list)

    tt = time_list(k);

    %% 第1行：x截面，固定x=x0，画y-z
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
        caxis(clim);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega·m)');

        xlabel('y / m');
        ylabel('z / m');
        title(sprintf('x = %.2f m, %s', x0, time_labels{k}));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;

    else
        axis off;
        title(sprintf('x = %.2f m, %s 点太少', x0, time_labels{k}));
    end

    %% 第2行：y截面，固定y=y0，画x-z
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
        caxis(clim);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega·m)');

        xlabel('x / m');
        ylabel('z / m');
        title(sprintf('y = %.2f m, %s', y0, time_labels{k}));

        hold on;
        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;

    else
        axis off;
        title(sprintf('y = %.2f m, %s 点太少', y0, time_labels{k}));
    end

    %% 第3行：z截面，固定z=z0，画x-y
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
        caxis(clim);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega·m)');

        xlabel('x / m');
        ylabel('y / m');
        title(sprintf('z = %.2f m, %s', z0, time_labels{k}));

        hold on;
        plot(1, 1, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, 1.03, 'inlet', 'FontSize', 9);
        hold off;

    else
        axis off;
        title(sprintf('z = %.2f m, %s 点太少', z0, time_labels{k}));
    end

    fprintf('%s: x截面点数=%d, y截面点数=%d, z截面点数=%d\n', ...
        time_labels{k}, sum(idx_x), sum(idx_y), sum(idx_z));
end

sgtitle(fig_title);