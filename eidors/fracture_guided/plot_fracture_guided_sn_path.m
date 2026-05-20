%% plot_fracture_guided_sn_path.m
% 裂缝局部坐标下的低阻异常图
% 横轴 s：沿裂缝方向
% 纵轴 n：垂直裂缝方向
% 适合判断是否沿裂缝流动

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

load(fullfile(filepath1, 'small_fracture_guided_cumulative_result.mat'), ...
    'dm_fine_all', 'elem_center', ...
    's', 'n', 'h', 'inside_frac', ...
    'P1', 'P2', 'sigma0');

%% 电阻率变化
sigma_eq = sigma0 + dm_fine_all;
sigma_eq(sigma_eq <= 0) = NaN;

rho0 = 1 / sigma0;
rho_eq = 1 ./ sigma_eq;

drho_all = rho_eq - rho0;
low_anom = -drho_all;
low_anom(low_anom < 0) = 0;

%% 只看裂缝面附近
h_tol = 0.12;

time_list = 2:4;
time_labels = {'t2 - t1', 't3 - t1', 't4 - t1'};

%% 插值网格
sq = linspace(min(s(inside_frac)), max(s(inside_frac)), 220);
nq = linspace(min(n(inside_frac)), max(n(inside_frac)), 120);
[Sq, Nq] = meshgrid(sq, nq);

figure('Color','w','Position',[100 120 1350 420]);

for k = 1:length(time_list)

    tt = time_list(k);

    idx = inside_frac & abs(h) <= h_tol & low_anom(:,tt) > 0;

    subplot(1,3,k)

    if sum(idx) < 10
        axis off
        title([time_labels{k}, ' 点太少']);
        continue;
    end

    vals = low_anom(idx,tt);

    % 只保留强异常
    thr = prctile(vals, 40);

    fprintf('%s: s-n 点数=%d, 阈值=%.6e Ohm·m\n', ...
        time_labels{k}, sum(idx), thr);

    F = scatteredInterpolant(s(idx), n(idx), low_anom(idx,tt), ...
                             'natural', 'none');
    V = F(Sq,Nq);

    V(V < thr) = NaN;

    contourf(Sq, Nq, V, 24, 'LineColor', 'none');

    xlabel('s along fracture / m');
    ylabel('n across fracture / m');
    title(time_labels{k});

    cb = colorbar;
    ylabel(cb, 'Low-resistivity anomaly |\Delta\rho| (\Omega·m)');

    hold on
    plot([min(sq), max(sq)], [0, 0], 'k--', 'LineWidth', 1.5);
    hold off

    axis tight
end

sgtitle('裂缝局部坐标下的低阻异常分布');