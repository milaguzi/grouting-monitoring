%% plot_rbf_plume_truth_vs_eidors_sections.m
% Plot COMSOL truth against the RBF plume-parameterized inversion result.

clear;
clc;

filepath1 = 'D:\new_modle\';
source_script = fullfile(filepath1, 'plot_comsol_truth_vs_eidors_sections.m');
tmp_script = fullfile(filepath1, 'plot_rbf_ridge_tmp.m');

txt = fileread(source_script);
txt = strrep(txt, ...
    "eidors_result_name = 'eidors_diff_result_nonnegative_smoothed_hp1e-3.mat';", ...
    "eidors_result_name = 'eidors_diff_result_rbf_tilt_ridge_hp2e-3_l1p1e-2.mat';");

fid = fopen(tmp_script, 'w');
if fid < 0
    error('Cannot write temporary plotting script: %s', tmp_script);
end
fprintf(fid, '%s', txt);
fclose(fid);

run(tmp_script);
