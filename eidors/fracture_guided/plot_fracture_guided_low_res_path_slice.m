%% plot_fracture_guided_low_res_path_slice.m
% 裂缝导向累计反演结果
% 只显示裂缝带内低阻异常路径
% 图：z = -0.30 m 水平切片

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取裂缝导向累计反演结果
load(fullfile(filepath1, 'small_fracture_guided_cumulative_result.mat'), ...
    'dm_fine_all', 'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'P1', 'P2', 'inside_frac', ...
    'sigma0');

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

%% 2. 转成电阻率变化量 Δrho
sigma_eq = sigma0 + dm_fine_all;
sigma_eq(sigma_eq <= 0) = NaN;

rho0 = 1 / sigma0;
rho_eq = 1 ./ sigma_eq;

drho_all = rho_eq - rho0;     % Ohm·m

% 低阻异常强度：drho < 0 才保留
low_anom = -drho_all;
low_anom(low_anom < 0) = 0;

fprintf('rho0 = %.6f Ohm·m\n', rho0);
fprintf('drho 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(drho_all(:),[],'omitnan'), max(drho_all(:),[],'omitnan'));
fprintf('low_anom 范围 = %.6e ~ %.6e Ohm·m\n', ...
    min(low_anom(:),[],'omitnan'), max(low_anom(:),[],'omitnan'));

%% 3. 切片参数
z0 = -0.30;
slice_tol = 0.07;

time_list = 2:4;
time_labels = {'t2 - t1', 't3 - t1', 't4 - t1'};

%% 4. 插值网格
nxg = 240;
nyg = 240;

xq = linspace(x_all(1), x_all(2), nxg);
yq = linspace(y_all(1), y_all(2), nyg);
[Xq, Yq] = meshgrid(xq, yq);

%% 5. 绘图
figure('Color','w','Position',[80 100 1350 430]);

for k = 1:length(time_list)

    tt = time_list(k);

    % 只取 z=-0.30 附近 + 裂缝带内 + 低阻异常
    idx = abs(z - z0) <= slice_tol & inside_frac & low_anom(:,tt) > 0;

    subplot(1,3,k)

    if sum(idx) < 10
        axis off
        title([time_labels{k}, ' 点太少']);
        continue;
    end

    vals = low_anom(idx,tt);

    % 只保留强低阻异常：先用前 20% 强异常
    thr = prctile(vals, 60);

    fprintf('%s: 切片点数=%d, 阈值=%.6e Ohm·m\n', ...
        time_labels{k}, sum(idx), thr);

    F = scatteredInterpolant(x(idx), y(idx), low_anom(idx,tt), ...
                             'natural', 'none');
    V = F(Xq, Yq);

    % 只显示强低阻异常
    V(V < thr) = NaN;

    contourf(Xq, Yq, V, 24, 'LineColor', 'none');
    axis equal tight;
    xlim([x_all(1), x_all(2)]);
    ylim([y_all(1), y_all(2)]);

    cb = colorbar;
    ylabel(cb, 'Low-resistivity anomaly |\Delta\rho| (\Omega·m)');

    xlabel('x / m');
    ylabel('y / m');
    title(sprintf('%s, z = %.2f m', time_labels{k}, z0));

    hold on

    % 注浆口
    plot(1, 1, 'kp', 'MarkerSize', 13, 'MarkerFaceColor', 'y');
    text(1.03, 1.03, 'inlet', 'FontSize', 9);

    % 裂缝中心线
    plot([P1(1), P2(1)], [P1(2), P2(2)], ...
         'k--', 'LineWidth', 1.8);

    hold off
end

sgtitle('裂缝导向累计反演：z=-0.30 m 低阻异常路径');