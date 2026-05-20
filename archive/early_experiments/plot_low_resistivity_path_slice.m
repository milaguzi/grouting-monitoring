%% plot_low_resistivity_path_slice.m
% 累计差分反演结果：只显示低阻路径
% 重点看 z = -0.30 m 水平切片

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. 读取累计差分结果
load(fullfile(filepath1, 'small_fast_timelapse_result_multiscale.mat'), ...
    'dm_fine_all', 'elem_center', ...
    'x_all', 'y_all', 'z_all', ...
    'sigma0');

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

%% 2. 电导率扰动转电阻率变化量
sigma_eq = sigma0 + dm_fine_all;
sigma_eq(sigma_eq <= 0) = NaN;

rho0 = 1 / sigma0;
rho_eq = 1 ./ sigma_eq;

drho_all = rho_eq - rho0;   % Δρ, Ohm·m

% 只看低阻异常强度
low_anom = -drho_all;       % drho 越负，low_anom 越大
low_anom(low_anom < 0) = 0;

%% 3. 切片参数
z0 = -0.30;
slice_tol = 0.06;

time_list = 2:4;
time_labels = {'t2 - t1', 't3 - t1', 't4 - t1'};

%% 4. 插值网格
nxg = 220;
nyg = 220;

xq = linspace(x_all(1), x_all(2), nxg);
yq = linspace(y_all(1), y_all(2), nyg);
[Xq, Yq] = meshgrid(xq, yq);

%% 5. 绘图
figure('Color','w','Position',[100 100 1300 420]);

for k = 1:length(time_list)

    tt = time_list(k);

    idx = abs(z - z0) <= slice_tol & ~isnan(low_anom(:,tt));

    val = low_anom(idx,tt);

    % 用分位数阈值，只保留最强的低阻异常
    % 这里取前 15% 强低阻异常
    thr = prctile(val(val > 0), 75);

    fprintf('%s: low anomaly threshold = %.6e Ohm·m\n', ...
        time_labels{k}, thr);

    F = scatteredInterpolant(x(idx), y(idx), low_anom(idx,tt), ...
                             'natural', 'none');

    V = F(Xq,Yq);
    V(isnan(V)) = 0;

    % 只保留强低阻异常
    V(V < thr) = NaN;

    subplot(1,3,k)

    contourf(Xq, Yq, V, 20, 'LineColor', 'none');
    axis equal tight;
    xlim([x_all(1), x_all(2)]);
    ylim([y_all(1), y_all(2)]);

    colormap(jet)
    cb = colorbar;
    ylabel(cb, '|\Delta\rho| of low-resistivity anomaly (\Omega·m)');

    xlabel('x / m');
    ylabel('y / m');
    title(sprintf('%s, z = %.2f m', time_labels{k}, z0));

    hold on;
    plot(1, 1, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y');
    text(1.03, 1.03, 'inlet', 'FontSize', 9);
    hold off;
end

sgtitle('累计差分反演低阻异常路径水平切片');