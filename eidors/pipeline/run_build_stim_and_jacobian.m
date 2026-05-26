%% run_build_stim_and_jacobian.m
% Build EIDORS stimulation and then compute the Jacobian from a fixed folder.

clear;
clc;

data_dir = 'D:\new_modle';
repo_pipeline_dir = 'C:\Users\cumtb\Desktop\zhujiangjiance\grouting-monitoring\eidors\pipeline';

cd(data_dir);
addpath(data_dir);
addpath(repo_pipeline_dir);
rehash;

fprintf('MATLAB current folder: %s\n', pwd);
fprintf('calc_small_jacobian location: %s\n', which('calc_small_jacobian'));

if isempty(which('calc_small_jacobian'))
    error('找不到 calc_small_jacobian.m，请确认它位于 %s 或 %s', data_dir, repo_pipeline_dir);
end

build_small_wenner_stimulation;
calc_small_jacobian;
