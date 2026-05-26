%% build_fixed53_expanded_measurements.m
% Expand the measurement vector from fixed-53 parallel acquisition.
%
% The COMSOL run already saved V_fixed53 for every p -> 53 current injection.
% Instead of keeping only the original 44 Wenner M-N measurements, this
% script reconstructs each original A -> B current injection and uses many
% M-N voltage differences from the parallel voltage field.
%
% This does not add any fracture prior. It only uses more of the voltage
% information that the parallel acquisition already provides.

clear;
clc;

filepath1 = 'D:\new_modle\';
cd(filepath1)

%% 1. Settings

input_name = 'forward_fine_Wenner_fixed53_superposition_data.mat';
output_name = 'forward_fine_Wenner_fixed53_expanded_data.mat';

use_same_line_only = true;
exclude_current_electrodes = true;
max_mn_spacing = inf;  % set to e.g. 6 to limit M-N separation

%% 2. Load fixed-53 acquisition data

S = load(fullfile(filepath1, input_name), ...
    'V_fixed53', 'stim_electrodes', 'interp_elec', 'meas_info', ...
    'lines', 'remote_B0', 'I', 'time_vector', 'potential_expr');

V_fixed53 = S.V_fixed53;
stim_electrodes = S.stim_electrodes(:);
interp_elec = S.interp_elec(:);
base_meas_info = S.meas_info;
lines = S.lines;
remote_B0 = S.remote_B0;
I = S.I;
time_vector = S.time_vector;
potential_expr = S.potential_expr;

n_time = numel(time_vector);

fprintf('Loaded fixed-53 data: %s\n', input_name);
fprintf('Base Wenner measurement rows = %d\n', size(base_meas_info,1));
fprintf('Fixed-53 solves = %d\n', numel(V_fixed53));
fprintf('Interpolated electrodes = %d\n', numel(interp_elec));
fprintf('Time steps = %d\n', n_time);

%% 3. Maps

elec_to_row = containers.Map(num2cell(interp_elec), num2cell(1:numel(interp_elec)));
stim_to_index = containers.Map(num2cell(stim_electrodes), num2cell(1:numel(stim_electrodes)));

source_pair_info = unique(base_meas_info(:, [2, 4, 7]), 'rows', 'stable');
source_pairs = source_pair_info(:, [2, 3]);
source_pair_lines = source_pair_info(:, 1);
n_source = size(source_pairs, 1);

fprintf('Unique reconstructed A-B source pairs = %d\n', n_source);

%% 4. Estimate output size and preallocate generously with chunks

chunk = 10000;
d_aU = zeros(chunk, n_time);
U1 = zeros(chunk, n_time);
U2 = zeros(chunk, n_time);
meas_info = zeros(chunk, 9);
coord_all = zeros(chunk, 3);

col = 0;

%% 5. Build expanded measurements

for s = 1:n_source
    source_line_id = source_pair_lines(s);
    A = source_pairs(s, 1);
    B = source_pairs(s, 2);

    if ~isKey(stim_to_index, A) || ~isKey(stim_to_index, B)
        error('Missing fixed-53 solve for A=%d or B=%d.', A, B);
    end

    VA53 = V_fixed53{stim_to_index(A)};
    VB53 = V_fixed53{stim_to_index(B)};

    VAB = VA53 - VB53;

    for line_id = 1:numel(lines)
        if use_same_line_only && line_id ~= source_line_id
            continue;
        end

        cx = lines{line_id};

        for i = 1:numel(cx)-1
            for j = i+1:numel(cx)
                sep = j - i;

                if sep > max_mn_spacing
                    continue;
                end

                M = cx(i);
                N = cx(j);

                if exclude_current_electrodes && any([M N] == A | [M N] == B)
                    continue;
                end

                if ~isKey(elec_to_row, M) || ~isKey(elec_to_row, N)
                    error('M=%d or N=%d was not included in interp_elec.', M, N);
                end

                col = col + 1;

                if col > size(d_aU, 1)
                    d_aU = [d_aU; zeros(chunk, n_time)]; %#ok<AGROW>
                    U1 = [U1; zeros(chunk, n_time)]; %#ok<AGROW>
                    U2 = [U2; zeros(chunk, n_time)]; %#ok<AGROW>
                    meas_info = [meas_info; zeros(chunk, 9)]; %#ok<AGROW>
                    coord_all = [coord_all; zeros(chunk, 3)]; %#ok<AGROW>
                end

                VM = VAB(elec_to_row(M), :);
                VN = VAB(elec_to_row(N), :);
                dU = VM - VN;

                U1(col, :) = VM;
                U2(col, :) = VN;
                d_aU(col, :) = dU;

                % Keep the first 9 columns compatible with existing
                % stimulation-building scripts:
                % [col, line_id, spacing, A, M, N, B, K, a_m]
                meas_info(col, :) = [col, line_id, sep, A, M, N, B, NaN, NaN];
            end
        end
    end

    fprintf('Source %3d/%3d A=%d B=%d -> total rows so far %d\n', ...
        s, n_source, A, B, col);
end

d_aU = d_aU(1:col, :);
U1 = U1(1:col, :);
U2 = U2(1:col, :);
meas_info = meas_info(1:col, :);
coord_all = coord_all(1:col, :);

R_obs = abs(d_aU) / I;
expected_count = col;

fprintf('\nExpanded measurement count = %d\n', expected_count);
fprintf('d_aU size = %d x %d\n', size(d_aU,1), size(d_aU,2));
fprintf('NaN count = %d\n', sum(isnan(d_aU(:))));
fprintf('Inf count = %d\n', sum(isinf(d_aU(:))));
fprintf('d_aU range = %.6e ~ %.6e\n', min(d_aU(:)), max(d_aU(:)));

%% 6. Save expanded data

save(fullfile(filepath1, output_name), ...
    'd_aU', 'U1', 'U2', 'R_obs', 'coord_all', 'meas_info', ...
    'I', 'lines', 'remote_B0', 'stim_electrodes', 'interp_elec', ...
    'time_vector', 'potential_expr', 'expected_count', ...
    'use_same_line_only', 'exclude_current_electrodes', 'max_mn_spacing', ...
    '-v7.3');

fprintf('\nSaved expanded measurement data:\n%s\n', fullfile(filepath1, output_name));
