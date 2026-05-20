%% plot_eidors_standard_diff_drho_sections_masked_by_redcontour.m
% EIDORS 标准差分反演结果
% 目标：
% 1. 红色圈定范围内保留反演值
% 2. 红圈外全部置为 0
% 3. 图上显示时，红圈外显示为空白（白色）
%
% 说明：
% red contour 通过一个阈值 mask_level 定义
% 例如：
%   mask_level = -12;
% 表示红圈是 Δrho = -12 Ω·m 的等值线附近

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 选择绘图类型
mode_type = 'cumulative';
% mode_type = 'incremental';

%% 2. 读取结果
load(fullfile(filepath1, 'eidors_standard_diff_result.mat'), ...
    'fmdl', 'dsigma_cum', 'dsigma_inc', 'sigma0', 'rho0');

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
        fig_title = 'EIDORS标准累计差分反演：仅保留红圈内区域';
    case 'incremental'
        dsigma_all = dsigma_inc;
        time_labels = {'t2 - t1', 't3 - t2', 't4 - t3'};
        fig_title = 'EIDORS标准相邻差分反演：仅保留红圈内区域';
    otherwise
        error('mode_type 只能是 cumulative 或 incremental');
end

%% 4. Δsigma -> Δrho
% 如果你现在的蓝色异常方向是对的，就保留这个写法
drho_all = - dsigma_all ./ (sigma0^2);

fprintf('\nΔrho 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:)), max(drho_all(:)));

%% 5. 显示色标范围（全图统一蓝色）
drho_min = -20;
drho_max = -10;

%% 6. 红圈阈值（关键参数）
% 这个值决定红色圈大概包络的范围
% 你可以根据图形调：
%   -11, -12, -13, -14 ...
%
% 建议先试 -12
mask_level = -12;

fprintf('\n红圈阈值 mask_level = %.2f Ω·m\n', mask_level);

%% 7. 三个截面位置
x0 = 1.0;
y0 = 1.0;
z0 = -0.30;

tol_x = 0.06;
tol_y = 0.06;
tol_z = 0.05;

%% 8. 插值网格
nxg = 200;
nyg = 200;
nzg = 160;

% x截面: y-z
yq1 = linspace(y_all(1), y_all(2), nyg);
zq1 = linspace(z_all(1), z_all(2), nzg);
[Yq1, Zq1] = meshgrid(yq1, zq1);

% y截面: x-z
xq2 = linspace(x_all(1), x_all(2), nxg);
zq2 = linspace(z_all(1), z_all(2), nzg);
[Xq2, Zq2] = meshgrid(xq2, zq2);

% z截面: x-y
xq3 = linspace(x_all(1), x_all(2), nxg);
yq3 = linspace(y_all(1), y_all(2), nyg);
[Xq3, Yq3] = meshgrid(xq3, yq3);

%% 9. 蓝色色标
ncol = 256;
blue_map = [ ...
    linspace(0.00, 0.75, ncol)', ...
    linspace(0.00, 0.88, ncol)', ...
    linspace(0.35, 1.00, ncol)' ...
];

%% 10. 保存掩膜后的结果（圈外为0）
masked_sections = struct();

%% 11. 绘图
figure('Color','w','Position',[80 40 1350 930]);

for k = 1:3

    tt = k + 1;

    %% ============ 第1行：x = x0, y-z ============
    idx_x = abs(x - x0) <= tol_x & ~isnan(drho_all(:,tt));
    subplot(3,3,k)

    if sum(idx_x) >= 10
        Fx = scatteredInterpolant(y(idx_x), z(idx_x), drho_all(idx_x,tt), ...
                                  'natural', 'none');
        Vx = Fx(Yq1, Zq1);

        % 红圈掩膜
        mask_x = ~isnan(Vx) & (Vx <= mask_level);

        % 数据：圈外置0
        Vx_masked = Vx;
        Vx_masked(~mask_x) = 0;

        % 显示：圈外设NaN，图上为空白
        Vx_plot = Vx_masked;
        Vx_plot(~mask_x) = NaN;

        contourf(Yq1, Zq1, Vx_plot, 24, 'LineColor', 'none');
        hold on;
        contour(Yq1, Zq1, Vx, [mask_level mask_level], 'r', 'LineWidth', 1.5);

        axis equal tight;
        xlim([y_all(1), y_all(2)]);
        ylim([z_all(1), z_all(2)]);
        set(gca, 'YDir', 'normal');

        colormap(gca, blue_map);
        caxis([drho_min, drho_max]);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega·m)');

        xlabel('y / m');
        ylabel('z / m');
        title(sprintf('x = %.2f m, %s', x0, time_labels{k}));

        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;

        masked_sections(k).x.V = Vx_masked;
        masked_sections(k).x.mask = mask_x;
        masked_sections(k).x.axis1 = yq1;
        masked_sections(k).x.axis2 = zq1;
    else
        axis off;
    end

    %% ============ 第2行：y = y0, x-z ============
    idx_y = abs(y - y0) <= tol_y & ~isnan(drho_all(:,tt));
    subplot(3,3,3+k)

    if sum(idx_y) >= 10
        Fy = scatteredInterpolant(x(idx_y), z(idx_y), drho_all(idx_y,tt), ...
                                  'natural', 'none');
        Vy = Fy(Xq2, Zq2);

        mask_y = ~isnan(Vy) & (Vy <= mask_level);

        Vy_masked = Vy;
        Vy_masked(~mask_y) = 0;

        Vy_plot = Vy_masked;
        Vy_plot(~mask_y) = NaN;

        contourf(Xq2, Zq2, Vy_plot, 24, 'LineColor', 'none');
        hold on;
        contour(Xq2, Zq2, Vy, [mask_level mask_level], 'r', 'LineWidth', 1.5);

        axis equal tight;
        xlim([x_all(1), x_all(2)]);
        ylim([z_all(1), z_all(2)]);
        set(gca, 'YDir', 'normal');

        colormap(gca, blue_map);
        caxis([drho_min, drho_max]);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega·m)');

        xlabel('x / m');
        ylabel('z / m');
        title(sprintf('y = %.2f m, %s', y0, time_labels{k}));

        plot(1, -0.3, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, -0.30, 'inlet', 'FontSize', 9);
        hold off;

        masked_sections(k).y.V = Vy_masked;
        masked_sections(k).y.mask = mask_y;
        masked_sections(k).y.axis1 = xq2;
        masked_sections(k).y.axis2 = zq2;
    else
        axis off;
    end

    %% ============ 第3行：z = z0, x-y ============
    idx_z = abs(z - z0) <= tol_z & ~isnan(drho_all(:,tt));
    subplot(3,3,6+k)

    if sum(idx_z) >= 10
        Fz = scatteredInterpolant(x(idx_z), y(idx_z), drho_all(idx_z,tt), ...
                                  'natural', 'none');
        Vz = Fz(Xq3, Yq3);

        mask_z = ~isnan(Vz) & (Vz <= mask_level);

        Vz_masked = Vz;
        Vz_masked(~mask_z) = 0;

        Vz_plot = Vz_masked;
        Vz_plot(~mask_z) = NaN;

        contourf(Xq3, Yq3, Vz_plot, 24, 'LineColor', 'none');
        hold on;
        contour(Xq3, Yq3, Vz, [mask_level mask_level], 'r', 'LineWidth', 1.5);

        axis equal tight;
        xlim([x_all(1), x_all(2)]);
        ylim([y_all(1), y_all(2)]);

        colormap(gca, blue_map);
        caxis([drho_min, drho_max]);

        cb = colorbar;
        ylabel(cb, '\Delta\rho (\Omega·m)');

        xlabel('x / m');
        ylabel('y / m');
        title(sprintf('z = %.2f m, %s', z0, time_labels{k}));

        plot(1, 1, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
        text(1.03, 1.03, 'inlet', 'FontSize', 9);
        hold off;

        masked_sections(k).z.V = Vz_masked;
        masked_sections(k).z.mask = mask_z;
        masked_sections(k).z.axis1 = xq3;
        masked_sections(k).z.axis2 = yq3;
    else
        axis off;
    end

end

sgtitle(sprintf('%s（红圈外置0，红圈由 Δρ = %.1f Ω·m 定义）', fig_title, mask_level));

%% 12. 保存结果
save(fullfile(filepath1, 'eidors_masked_by_redcontour.mat'), ...
    'masked_sections', 'mask_level', 'drho_min', 'drho_max', ...
    'x0', 'y0', 'z0', 'mode_type');

fprintf('\n已保存：%s\n', fullfile(filepath1, 'eidors_masked_by_redcontour.mat'));