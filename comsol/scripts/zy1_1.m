%% forward_fine_Wenner.m
% 精细网格 COMSOL 模型温纳装置正演
%
% 功能：
% 1. 读取 COMSOL 精细网格模型
% 2. 按照 4 条测线和 m = 1:5 的温纳装置组合逐组正演
% 3. 提取两个测量电极的电位
% 4. 计算电位差 dU = VM - VN
% 5. 保存电位差数据、视电阻率数据、电极组合信息和伪剖面坐标
%
% 输出：
% forward_fine_Wenner_data.mat

clear;
clc;

%% ===================== 1. 基本参数设置 =====================

% 注入电流
I = 1;

% 基本电极距
a = 0.1;

% 最大温纳倍距
max_m = 5;

% COMSOL 模型路径
filepath1 = 'D:\new_modle\';

% COMSOL 模型文件名
model_name = 'zy_1_1.mph';

%% ===================== 2. 新模型测线编号 =====================

cx1 = [25, 27, 31, 46, 48, 51, 53, 56, 61, 72, 75, 77, 80, 82, 86, 101, 103];

cx2 = [26, 28, 43, 47, 49, 52, 54, 57, 67, 73, 76, 78, 81, 83, 98, 102, 104];

cx3 = 29:45;

cx4 = 84:100;

lines = {cx1, cx2, cx3, cx4};

%% ===================== 3. 预计测量组数检查 =====================

expected_count = 0;

for mm = 1:max_m
    for kk = 1:numel(lines)

        cx = lines{kk};
        nGroups = length(cx) - 3 * mm;

        if nGroups > 0
            expected_count = expected_count + nGroups;
        end

    end
end

fprintf('预计总测量组数：%d\n', expected_count);

% 你的当前设置下，expected_count 应该为 160
if expected_count ~= 160
    warning('预计测量组数不是 160，请检查测线编号或 max_m 设置。');
end

%% ===================== 4. 初始化结果变量 =====================

U1 = [];             % 测量电极 M 的电位
U2 = [];             % 测量电极 N 的电位
d_aU = [];           % 电位差数据，行 = 测量组合，列 = 时间步
R_obs = [];          % 视电阻率数据，仅用于检查
coord_all = [];      % 每组测量的伪剖面坐标
meas_info = [];      % 每组测量对应的电极组合信息

col = 0;             % 测量计数器

%% ===================== 5. 加载 COMSOL 精细网格模型 =====================

fprintf('\n正在加载 COMSOL 模型：%s\n', [filepath1, model_name]);

model = mphload([filepath1, model_name], 'Model');

fprintf('COMSOL 模型加载完成。\n');

% 显示当前 COMSOL 模型标签
mphtags -show

%% ===================== 6. 可选：检查测线电极坐标 =====================
% 如果你已经检查过测线顺序，可以把这一段注释掉。

check_line_coords = true;

if check_line_coords

    figure;
    hold on;

    for kk = 1:numel(lines)

        cx = lines{kk};
        coords = zeros(length(cx), 3);

        for ii = 1:length(cx)
            coords(ii, :) = mphgetcoords(model, 'geom1', 'point', cx(ii));
        end

        plot3(coords(:,1), coords(:,2), coords(:,3), '-o', ...
              'DisplayName', ['Line ', num2str(kk)]);

        for ii = 1:length(cx)
            text(coords(ii,1), coords(ii,2), coords(ii,3), ...
                 [' ', num2str(cx(ii))]);
        end

    end

    xlabel('x');
    ylabel('y');
    zlabel('z');
    title('温纳测线电极顺序检查');
    legend show;
    grid on;
    axis equal;
    view(3);

    fprintf('\n已绘制测线电极顺序图，请检查电极排列是否正确。\n');
    fprintf('检查无误后，程序继续进行正演。\n\n');

end

%% ===================== 7. 精细网格温纳装置正演循环 =====================

tic;

for m = 1:max_m

    % 当前温纳倍距
    a_m = a * m;

    % 标准温纳装置几何系数
    K_m = 2 * pi * a_m;

    fprintf('\n====================================================\n');
    fprintf('开始计算 m = %d, a_m = %.4f m, K = %.6f\n', m, a_m, K_m);
    fprintf('====================================================\n');

    for k = 1:numel(lines)

        cx = lines{k};

        % 对于温纳装置 A-M-N-B，索引间隔为 m
        nGroups = length(cx) - 3 * m;

        if nGroups < 1
            fprintf('测线 %d 在 m = %d 时无有效组合，跳过。\n', k, m);
            continue;
        end

        fprintf('\n测线 %d：共有 %d 组测量。\n', k, nGroups);

        for i = 1:nGroups

            %% ---------- 7.1 当前温纳四极组合 ----------
            dom1 = cx(i);           % A，供电正电极
            dom2 = cx(i + 1*m);     % M，测量电极 1
            dom3 = cx(i + 2*m);     % N，测量电极 2
            dom4 = cx(i + 3*m);     % B，供电负电极

            %% ---------- 7.2 设置 COMSOL 供电电极和测量电极 ----------
            % 这里要求你的 COMSOL 模型中已经有参数 dom_C1 和 dom_C2
            model.param().set("dom_C1", num2str(dom1));
            model.param().set("dom_C2", num2str(dom4));

            % 设置两个点探针选择
            model.component("comp1").probe("point1").selection().set(dom2);
            model.component("comp1").probe("point2").selection().set(dom3);

            %% ---------- 7.3 运行精细网格正演 ----------
            % 如果你的 study 和 solution 标签不是 std1、sol1，需要对应修改
            model.study("std1").createAutoSequences("all");
            model.sol("sol1").runAll();

            %% ---------- 7.4 提取测量电极 M 的电位 ----------
            model.result().numerical("pev1").set("table", "tbl1");
            model.result().numerical("pev1").setResult();
            B1 = model.result().table("tbl1").getReal();

            %% ---------- 7.5 提取测量电极 N 的电位 ----------
            model.result().numerical("pev2").set("table", "tbl2");
            model.result().numerical("pev2").setResult();
            B2 = model.result().table("tbl2").getReal();

            %% ---------- 7.6 计算电位差 ----------
            % 一般 B1(:,2)、B2(:,2) 是不同时间步对应的电位
            V1 = B1(:, 2);
            V2 = B2(:, 2);

            % 温纳装置测量电位差
            dU = V1 - V2;

            % 视电阻率，仅用于数据检查，不作为后续反演主数据
            R_col = abs(dU) / I * K_m;

            %% ---------- 7.7 获取伪剖面坐标 ----------
            % 取 M、N 两个测量电极的中点作为该组数据的水平位置
            coord_p1 = mphgetcoords(model, 'geom1', 'point', dom2);
            coord_p2 = mphgetcoords(model, 'geom1', 'point', dom3);

            coord_avg = (coord_p1 + coord_p2) / 2;

            % 温纳装置伪深度，暂取 -a_m
            % 注意：这个只是用于伪剖面显示，不是真实反演深度
            coord_avg(3) = -a_m;

            %% ---------- 7.8 保存当前测量结果 ----------
            col = col + 1;

            U1(col, :) = V1';
            U2(col, :) = V2';
            d_aU(col, :) = dU';
            R_obs(col, :) = R_col';
            coord_all(col, :) = coord_avg;

            % meas_info 每列含义：
            % 1  测量编号
            % 2  测线编号
            % 3  倍距 m
            % 4  A 供电电极编号
            % 5  M 测量电极编号
            % 6  N 测量电极编号
            % 7  B 供电电极编号
            % 8  几何系数 K_m
            % 9  当前温纳极距 a_m
            meas_info(col, :) = [col, k, m, dom1, dom2, dom3, dom4, K_m, a_m];

            %% ---------- 7.9 数据异常检查 ----------
            if any(isnan(dU)) || any(isinf(dU))
                warning('第 %d 组测量出现 NaN 或 Inf：line=%d, m=%d, A=%d, M=%d, N=%d, B=%d', ...
                        col, k, m, dom1, dom2, dom3, dom4);
            end

            if any(abs(dU) < 1e-12)
                warning('第 %d 组测量电位差接近 0：line=%d, m=%d, A=%d, M=%d, N=%d, B=%d', ...
                        col, k, m, dom1, dom2, dom3, dom4);
            end

            %% ---------- 7.10 显示进度 ----------
            fprintf('完成 %4d / %4d：line=%d, m=%d, A=%d, M=%d, N=%d, B=%d\n', ...
                    col, expected_count, k, m, dom1, dom2, dom3, dom4);

        end
    end
end

run_time = toc;

%% ===================== 8. 正演结果检查 =====================

fprintf('\n====================================================\n');
fprintf('精细网格正演完成。\n');
fprintf('总耗时：%.2f 秒，约 %.2f 分钟。\n', run_time, run_time/60);
fprintf('实际获得测量组数：%d\n', col);
fprintf('预计测量组数：%d\n', expected_count);
fprintf('====================================================\n');

fprintf('\nd_aU 大小：%d × %d\n', size(d_aU, 1), size(d_aU, 2));
fprintf('R_obs 大小：%d × %d\n', size(R_obs, 1), size(R_obs, 2));
fprintf('U1 大小：%d × %d\n', size(U1, 1), size(U1, 2));
fprintf('U2 大小：%d × %d\n', size(U2, 1), size(U2, 2));
fprintf('coord_all 大小：%d × %d\n', size(coord_all, 1), size(coord_all, 2));
fprintf('meas_info 大小：%d × %d\n', size(meas_info, 1), size(meas_info, 2));

fprintf('\n电位差最小值：%.6e\n', min(d_aU(:)));
fprintf('电位差最大值：%.6e\n', max(d_aU(:)));
fprintf('视电阻率最小值：%.6e\n', min(R_obs(:)));
fprintf('视电阻率最大值：%.6e\n', max(R_obs(:)));

fprintf('\nNaN 数量：%d\n', sum(isnan(d_aU(:))));
fprintf('Inf 数量：%d\n', sum(isinf(d_aU(:))));

if col ~= expected_count
    warning('实际测量组数与预计测量组数不一致，请检查循环和测线设置。');
end

%% ===================== 9. 保存精细网格正演结果 =====================

save_name = 'forward_fine_Wenner_data.mat';

save([filepath1, save_name], ...
     'd_aU', ...
     'U1', ...
     'U2', ...
     'R_obs', ...
     'coord_all', ...
     'meas_info', ...
     'I', ...
     'a', ...
     'max_m', ...
     'lines', ...
     'expected_count', ...
     'run_time');

fprintf('\n精细网格正演数据已保存至：\n%s\n', [filepath1, save_name]);

%% ===================== 10. 简单绘图检查 =====================

% 10.1 初始时刻视电阻率伪剖面
if ~isempty(R_obs)

    figure;
    scatter3(coord_all(:,1), coord_all(:,2), coord_all(:,3), ...
             45, R_obs(:,1), 'filled');

    colorbar;
    xlabel('x');
    ylabel('y');
    zlabel('pseudo depth');
    title('精细网格正演：初始时刻视电阻率伪剖面');
    grid on;
    view(3);

end

% 10.2 最后时刻相对于初始时刻的归一化电位差变化
if size(d_aU, 2) >= 2

    d0 = d_aU(:,1);
    dt = d_aU(:,end);

    dd_norm = (dt - d0) ./ d0;

    figure;
    scatter3(coord_all(:,1), coord_all(:,2), coord_all(:,3), ...
             45, dd_norm, 'filled');

    colorbar;
    xlabel('x');
    ylabel('y');
    zlabel('pseudo depth');
    title('精细网格正演：最后时刻归一化电位差变化');
    grid on;
    view(3);

    fprintf('\n归一化电位差变化检查：\n');
    fprintf('最小值：%.6e\n', min(dd_norm));
    fprintf('最大值：%.6e\n', max(dd_norm));
    fprintf('平均绝对值：%.6e\n', mean(abs(dd_norm)));

end