% run_forward_matlab.m
% 说明：示范如何用 LiveLink for MATLAB 批量设置参数并导出电极电位与网格。
% 需要 COMSOL LiveLink for MATLAB 并在 MATLAB 路径中启用 COMSOL

import com.comsol.model.*
import com.comsol.model.util.*

% 启动 COMSOL (若尚未启动)
mphstart();

% 打开模板模型（事先在 COMSOL GUI 中建立好耦合模型，包含电极定义与 Richards 求解）
model = ModelUtil.load('grouting_template.mph');

% 参数扫描示例（注浆体位置、注浆速率、注浆电导率等）
param_list = { ...
    struct('name','inject_x','value',0.0,'inject_cond',0.1), ...
    struct('name','inject_x','value',0.5,'inject_cond',0.05)
    % 按需扩展
};

outdir = fullfile(pwd,'../../data/synthetic/');
if ~exist(outdir,'dir'), mkdir(outdir, 's'); end

for i = 1:length(param_list)
    p = param_list{i};
    % 设置参数（以 COMSOL 模型中定义的参数名为准）
    model.param.set('inject_x', num2str(p.value));
    model.param.set('inject_cond', num2str(p.inject_cond));
    % 运行时间步或 study（假设模型包括 time-dependent study）
    model.study('std1').run();
    % 在每个时间步导出电极电位（假设已有 dataset 或 probe）
    % 下面为示意：读取电极电位 probe 的数据
    voltages = mphtable(model,'tbl1'); % 替换为实际读取函数
    % 导出网格节点/单元（示意）
    try
        nodes = mphinterp(model,'coord','dataset','dset1'); % 视具体模型而定
    catch
        nodes = [];
    end
    % 保存为 MAT 文件，供 EIDORS 转换使用
    outfile = fullfile(outdir, sprintf('sample_%03d.mat', i));
    save(outfile, 'voltages', 'nodes');
    fprintf('Saved %s\n', outfile);
end

% 断开 COMSOL（可选）
ModelUtil.disconnect();
