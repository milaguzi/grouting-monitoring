%% zy1_1_parallel_voltage.m
% COMSOL Wenner forward simulation with parallel voltage acquisition.
%
% Field-monitoring assumption:
%   For each current injection pair A/B, the acquisition device records the
%   voltage at every electrode in parallel. The four-electrode measurement
%   is then assembled afterwards as dU = V_M - V_N.
%
% Output:
%   D:\new_modle\forward_fine_Wenner_parallel_data.mat

clear;
clc;

%% 1. Basic settings

I = 1;                 % injection current
a = 0.1;               % base electrode spacing
max_m = 5;             % maximum Wenner spacing multiplier
filepath1 = 'D:\new_modle\';
model_name = 'zy_1_1.mph';

% Electric potential variable in COMSOL. Change this if the model uses a
% component-qualified name such as 'comp1.V'.
potential_expr = 'V';

%% 2. Electrode lines in the modified model

cx1 = [25, 27, 31, 46, 48, 51, 53, 56, 61, 72, 75, 77, 80, 82, 86, 101, 103];
cx2 = [26, 28, 43, 47, 49, 52, 54, 57, 67, 73, 76, 78, 81, 83, 98, 102, 104];
cx3 = 29:45;
cx4 = 84:100;

lines = {cx1, cx2, cx3, cx4};
all_elec_dom = unique([cx1(:); cx2(:); cx3(:); cx4(:)], 'stable');

%% 3. Build the four-electrode measurement plan first

expected_count = 0;
for m = 1:max_m
    for k = 1:numel(lines)
        expected_count = expected_count + max(length(lines{k}) - 3 * m, 0);
    end
end

meas_info = zeros(expected_count, 9);
col = 0;

for m = 1:max_m
    a_m = a * m;
    K_m = 2 * pi * a_m;

    for k = 1:numel(lines)
        cx = lines{k};
        nGroups = length(cx) - 3 * m;

        if nGroups < 1
            continue;
        end

        for i = 1:nGroups
            A = cx(i);
            M = cx(i + m);
            N = cx(i + 2 * m);
            B = cx(i + 3 * m);

            col = col + 1;
            meas_info(col, :) = [col, k, m, A, M, N, B, K_m, a_m];
        end
    end
end

if col ~= expected_count
    error('Measurement plan size mismatch: expected %d, got %d.', expected_count, col);
end

stim_pairs = unique(meas_info(:, [4, 7]), 'rows', 'stable');
n_stim = size(stim_pairs, 1);

fprintf('Four-electrode measurements: %d\n', expected_count);
fprintf('Unique A/B current injections: %d\n', n_stim);
fprintf('Parallel voltage electrodes per injection: %d\n', numel(all_elec_dom));

%% 4. Load COMSOL model and electrode coordinates

fprintf('\nLoading COMSOL model:\n%s\n', fullfile(filepath1, model_name));
model = mphload(fullfile(filepath1, model_name), 'Model');
fprintf('COMSOL model loaded.\n');

elec_coords = zeros(numel(all_elec_dom), 3);
for i = 1:numel(all_elec_dom)
    elec_coords(i, :) = mphgetcoords(model, 'geom1', 'point', all_elec_dom(i));
end

%% 5. Run one solve per A/B pair and acquire all electrode voltages

tic;

dom_to_row = containers.Map(num2cell(all_elec_dom), num2cell(1:numel(all_elec_dom)));

V_all = cell(n_stim, 1);
time_vector = [];

for s = 1:n_stim
    A = stim_pairs(s, 1);
    B = stim_pairs(s, 2);

    model.param().set("dom_C1", num2str(A));
    model.param().set("dom_C2", num2str(B));

    model.study("std1").createAutoSequences("all");
    model.sol("sol1").runAll();

    [V_elec, t_this] = read_parallel_electrode_voltages(model, potential_expr, elec_coords);

    if isempty(time_vector)
        time_vector = t_this;
        n_time = size(V_elec, 2);
        d_aU = zeros(expected_count, n_time);
        U1 = zeros(expected_count, n_time);
        U2 = zeros(expected_count, n_time);
        R_obs = zeros(expected_count, n_time);
        coord_all = zeros(expected_count, 3);
    elseif size(V_elec, 2) ~= numel(time_vector)
        error('Time-step count changed at injection %d: expected %d, got %d.', ...
              s, numel(time_vector), size(V_elec, 2));
    end

    V_all{s} = V_elec;

    rows = find(meas_info(:, 4) == A & meas_info(:, 7) == B);
    for rr = rows(:)'
        M = meas_info(rr, 5);
        N = meas_info(rr, 6);
        K_m = meas_info(rr, 8);
        a_m = meas_info(rr, 9);

        VM = V_elec(dom_to_row(M), :);
        VN = V_elec(dom_to_row(N), :);
        dU = VM - VN;

        U1(rr, :) = VM;
        U2(rr, :) = VN;
        d_aU(rr, :) = dU;
        R_obs(rr, :) = abs(dU) / I * K_m;

        coord_p1 = elec_coords(dom_to_row(M), :);
        coord_p2 = elec_coords(dom_to_row(N), :);
        coord_avg = (coord_p1 + coord_p2) / 2;
        coord_avg(3) = -a_m;
        coord_all(rr, :) = coord_avg;
    end

    fprintf('Completed injection %4d / %4d: A=%d, B=%d, assembled %d dU rows.\n', ...
            s, n_stim, A, B, numel(rows));
end

run_time = toc;

%% 6. Checks

fprintf('\nForward simulation completed in %.2f seconds (%.2f minutes).\n', ...
        run_time, run_time / 60);
fprintf('d_aU size: %d x %d\n', size(d_aU, 1), size(d_aU, 2));
fprintf('U1/U2 size: %d x %d\n', size(U1, 1), size(U1, 2));
fprintf('V_all cell count: %d\n', numel(V_all));
fprintf('d_aU range: %.6e to %.6e\n', min(d_aU(:)), max(d_aU(:)));
fprintf('R_obs range: %.6e to %.6e\n', min(R_obs(:)), max(R_obs(:)));
fprintf('NaN count in d_aU: %d\n', sum(isnan(d_aU(:))));
fprintf('Inf count in d_aU: %d\n', sum(isinf(d_aU(:))));

if any(isnan(d_aU(:))) || any(isinf(d_aU(:)))
    warning('d_aU contains NaN or Inf values. Check the solved potential field and electrode coordinates.');
end

%% 7. Save

save_name = 'forward_fine_Wenner_parallel_data.mat';
save(fullfile(filepath1, save_name), ...
     'd_aU', 'U1', 'U2', 'V_all', 'R_obs', 'coord_all', 'meas_info', ...
     'I', 'a', 'max_m', 'lines', 'all_elec_dom', 'stim_pairs', ...
     'time_vector', 'potential_expr', 'expected_count', 'run_time', '-v7.3');

fprintf('\nSaved parallel-acquisition forward data:\n%s\n', fullfile(filepath1, save_name));

%% 8. Quick visual checks

if ~isempty(R_obs)
    figure;
    scatter3(coord_all(:, 1), coord_all(:, 2), coord_all(:, 3), ...
             45, R_obs(:, 1), 'filled');
    colorbar;
    xlabel('x');
    ylabel('y');
    zlabel('pseudo depth');
    title('Parallel acquisition: initial apparent resistivity pseudo-section');
    grid on;
    view(3);
end

if size(d_aU, 2) >= 2
    d0 = d_aU(:, 1);
    dt = d_aU(:, end);
    dd_norm = (dt - d0) ./ d0;

    figure;
    scatter3(coord_all(:, 1), coord_all(:, 2), coord_all(:, 3), ...
             45, dd_norm, 'filled');
    colorbar;
    xlabel('x');
    ylabel('y');
    zlabel('pseudo depth');
    title('Parallel acquisition: normalized final dU change');
    grid on;
    view(3);
end

%% Local helpers

function [V_elec, time_vector] = read_parallel_electrode_voltages(model, potential_expr, elec_coords)
    raw = mphinterp(model, potential_expr, 'coord', elec_coords');

    n_elec = size(elec_coords, 1);

    if isvector(raw)
        V_elec = raw(:);
    elseif size(raw, 1) == n_elec
        V_elec = raw;
    elseif size(raw, 2) == n_elec
        V_elec = raw';
    else
        error('Unexpected mphinterp result size: %d x %d for %d electrodes.', ...
              size(raw, 1), size(raw, 2), n_elec);
    end

    time_vector = 1:size(V_elec, 2);
end
