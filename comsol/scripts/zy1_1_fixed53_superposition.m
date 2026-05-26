%% zy1_1_fixed53_superposition.m
% Forward simulation for fixed remote electrode acquisition.
%
% Goal:
%   Reconstruct the original Wenner four-electrode voltage difference
%   dU(A,B;M,N) while the actual acquisition always uses electrode 53 as
%   the fixed return electrode.
%
% Principle:
%   A -> B current injection is reconstructed by linear superposition:
%
%       V(A->B) = V(A->53) - V(B->53)
%
%   Therefore:
%
%       dU(A,B;M,N) =
%           [V_A53(M) - V_A53(N)] - [V_B53(M) - V_B53(N)]
%
% Output:
%   D:\new_modle\forward_fine_Wenner_fixed53_superposition_data.mat

clear;
clc;

%% 1. Basic settings

I = 1;                 % current used for each p -> 53 solve
a = 0.1;               % base electrode spacing
max_m = 5;             % maximum Wenner spacing multiplier
n_expected_time = 11;  % expected time steps in the new model
remote_B0 = 53;        % fixed remote/reference return electrode

filepath1 = 'D:\new_modle\';
model_name = 'zy_1_1new.mph';

% Change to 'comp1.V' if the COMSOL model uses a component-qualified name.
potential_expr = 'V';

%% 2. Electrode lines from the modified model
% Put the survey lines here. The script derives the measurement count,
% electrode count, and p -> 53 solve list from these lines automatically.
% Do not hard-code the total number of measurement points elsewhere.

cx1 = [26, 28, 30, 33, 35, 38, 47, 54, 57, 59, 62, 64, 66];
cx2 = [25, 27, 29, 32, 34, 37, 41, 52, 56, 58, 61, 63, 65];

lines = {cx1, cx2};
all_measurement_elec = unique(cell2mat(cellfun(@(x) x(:), lines(:), ...
                              'UniformOutput', false)), 'stable');

if any(all_measurement_elec == remote_B0)
    error('remote_B0=%d should not also be used as a line measurement electrode.', remote_B0);
end

%% 3. Build the original Wenner A-M-N-B measurement plan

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

% To reconstruct every original A-B pair, both A and B must be solved once
% against the fixed remote electrode 53.
stim_electrodes = unique([meas_info(:, 4); meas_info(:, 7)], 'stable');
n_stim = numel(stim_electrodes);

fprintf('Original four-electrode Wenner measurements: %d\n', expected_count);
fprintf('Survey lines: %d\n', numel(lines));
fprintf('Unique survey electrodes from lines: %d\n', numel(all_measurement_elec));
fprintf('Fixed remote electrode B0: %d\n', remote_B0);
fprintf('p -> %d solves required: %d\n', remote_B0, n_stim);

%% 4. Load COMSOL model and electrode coordinates

fprintf('\nLoading COMSOL model:\n%s\n', fullfile(filepath1, model_name));
model = mphload(fullfile(filepath1, model_name), 'Model');
fprintf('COMSOL model loaded.\n');

% We need voltages at the two line arrays for M/N extraction. The remote
% electrode is included only for coordinate checking and saved metadata.
interp_elec = unique([all_measurement_elec(:); remote_B0], 'stable');
elec_coords = zeros(numel(interp_elec), 3);

for i = 1:numel(interp_elec)
    elec_coords(i, :) = mphgetcoords(model, 'geom1', 'point', interp_elec(i));
end

elec_to_row = containers.Map(num2cell(interp_elec), num2cell(1:numel(interp_elec)));
stim_to_index = containers.Map(num2cell(stim_electrodes), num2cell(1:n_stim));

%% 5. Solve p -> 53 and acquire all electrode potentials

tic;

V_fixed53 = cell(n_stim, 1);
time_vector = [];

for s = 1:n_stim
    p = stim_electrodes(s);

    model.param().set("dom_C1", num2str(p));
    model.param().set("dom_C2", num2str(remote_B0));

    model.study("std1").createAutoSequences("all");
    model.sol("sol1").runAll();

    [V_elec, t_this] = read_parallel_electrode_voltages(model, potential_expr, elec_coords, n_expected_time);

    if isempty(time_vector)
        time_vector = t_this;
        if numel(time_vector) ~= n_expected_time
            error('Expected %d time steps, but mphinterp returned %d. Check study output times/solnum.', ...
                  n_expected_time, numel(time_vector));
        end
    elseif size(V_elec, 2) ~= numel(time_vector)
        error('Time-step count changed at solve %d: expected %d, got %d.', ...
              s, numel(time_vector), size(V_elec, 2));
    end

    V_fixed53{s} = V_elec;

    fprintf('Completed fixed-remote solve %4d / %4d: p=%d, B0=%d\n', ...
            s, n_stim, p, remote_B0);
end

%% 6. Reconstruct original A-B Wenner voltage differences

n_time = numel(time_vector);
d_aU = zeros(expected_count, n_time);
U1 = zeros(expected_count, n_time);       % reconstructed V_M(A->B)
U2 = zeros(expected_count, n_time);       % reconstructed V_N(A->B)
R_obs = zeros(expected_count, n_time);
coord_all = zeros(expected_count, 3);

for rr = 1:expected_count
    A = meas_info(rr, 4);
    M = meas_info(rr, 5);
    N = meas_info(rr, 6);
    B = meas_info(rr, 7);
    K_m = meas_info(rr, 8);
    a_m = meas_info(rr, 9);

    VA53 = V_fixed53{stim_to_index(A)};
    VB53 = V_fixed53{stim_to_index(B)};

    row_M = elec_to_row(M);
    row_N = elec_to_row(N);

    VM = VA53(row_M, :) - VB53(row_M, :);
    VN = VA53(row_N, :) - VB53(row_N, :);
    dU = VM - VN;

    U1(rr, :) = VM;
    U2(rr, :) = VN;
    d_aU(rr, :) = dU;
    R_obs(rr, :) = abs(dU) / I * K_m;

    coord_p1 = elec_coords(row_M, :);
    coord_p2 = elec_coords(row_N, :);
    coord_avg = (coord_p1 + coord_p2) / 2;
    coord_avg(3) = -a_m;
    coord_all(rr, :) = coord_avg;
end

run_time = toc;

%% 7. Checks

fprintf('\nFixed-remote superposition forward simulation completed.\n');
fprintf('Total time: %.2f seconds (%.2f minutes).\n', run_time, run_time / 60);
fprintf('d_aU size: %d x %d\n', size(d_aU, 1), size(d_aU, 2));
fprintf('V_fixed53 solves: %d\n', numel(V_fixed53));
fprintf('d_aU range: %.6e to %.6e\n', min(d_aU(:)), max(d_aU(:)));
fprintf('R_obs range: %.6e to %.6e\n', min(R_obs(:)), max(R_obs(:)));
fprintf('NaN count in d_aU: %d\n', sum(isnan(d_aU(:))));
fprintf('Inf count in d_aU: %d\n', sum(isinf(d_aU(:))));

if any(isnan(d_aU(:))) || any(isinf(d_aU(:)))
    warning('d_aU contains NaN or Inf values. Check potential variable, electrode ids, and model solution.');
end

%% 8. Save

save_name = 'forward_fine_Wenner_fixed53_superposition_data.mat';
save(fullfile(filepath1, save_name), ...
     'd_aU', 'U1', 'U2', 'V_fixed53', 'R_obs', 'coord_all', 'meas_info', ...
     'I', 'a', 'max_m', 'n_expected_time', 'lines', 'remote_B0', 'stim_electrodes', ...
     'interp_elec', 'elec_coords', 'time_vector', 'potential_expr', ...
     'expected_count', 'run_time', '-v7.3');

fprintf('\nSaved fixed-remote reconstructed Wenner data:\n%s\n', fullfile(filepath1, save_name));

%% 9. Quick visual checks

if ~isempty(R_obs)
    figure;
    scatter3(coord_all(:, 1), coord_all(:, 2), coord_all(:, 3), ...
             45, R_obs(:, 1), 'filled');
    colorbar;
    xlabel('x');
    ylabel('y');
    zlabel('pseudo depth');
    title('Fixed 53 superposition: initial apparent resistivity pseudo-section');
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
    title('Fixed 53 superposition: normalized final dU change');
    grid on;
    view(3);
end

%% Local helper

function [V_elec, time_vector] = read_parallel_electrode_voltages(model, potential_expr, elec_coords, n_expected_time)
    raw = mphinterp(model, potential_expr, 'coord', elec_coords', 'solnum', 1:n_expected_time);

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
