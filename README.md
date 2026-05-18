# Grouting Monitoring (COMSOL + EIDORS + ML)

本仓库用于注浆监测的可复现工作流：在 COMSOL 中耦合 Richards 方程与电场做正演（高密度地表对称四极直流），在 MATLAB 中抽取电位差并使用 EIDORS 做差分反演（time-lapse differential inversion），以及基于大量合成数据训练机器学习模型以加速反演或做参数估计。

快速开始（概述）
- COMSOL: 使用 Richards 方程耦合 Electric Currents（或 AC/DC）模块，参数化注浆体（位置、体积、渗透率/含水率等），以电极阵列导出电位差。推荐使用 LiveLink for MATLAB 自动化批量仿真。
- 数据转换: 将 COMSOL 导出的网格与电极电位转换为 EIDORS 可识别的 fwd_model（节点、单元、electrode 定义）。
- EIDORS: 在 MATLAB/Octave 中执行时序差分反演（time-lapse），评估重建质量并保存标签/重构结果供 ML 使用。
- ML: 使用 PyTorch 训练模型（例如 3D U-Net 或 MLP）输入测量向量或投影特征，输出注浆体位置/二值掩模或电导率场。

仓库结构（建议）：
- README.md
- LICENSE
- environment.yml
- requirements.txt
- .gitignore
- comsol/
  - models/                    # 可选：.mph 或模板，若不可公开则放空
  - scripts/run_forward_matlab.m
- eidors/
  - convert_mesh.m
  - invert_example.m
- src/py/
  - dataset.py
  - train.py
  - inference.py
- data/synthetic/
- notebooks/
- experiments/

COMSOL 与差分反演要点（与你的设定）
- 测量方式：地表对称四极直流（symmetric 4-electrode DC），请在 COMSOL 里定义电极位置与接触电阻。
- 耦合 PDE：使用 Richards 方程求孔隙压力/饱和度场，电导率用饱和度或含水率做函数映射，耦合到电场求解电位分布。
- 抽取数据：在每次时间步骤/注浆时间点，导出电位差（电极对），并在 MATLAB 中对时间点间做差分（time-lapse）作为 EIDORS 的观测输入以减小背景不确定性。

如何运行（示例流程）
1. 在 COMSOL 中设置基线模型并用 LiveLink for MATLAB 批量扫参，导出每次仿真的电极电位与网格（节点/单元）。
2. 使用 eidors/convert_mesh.m 将网格与电极映射到 EIDORS fwd_model。保存为 .mat 文件。
3. 在 eidors/invert_example.m 中加载基线和注浆时间点数据，执行差分反演并可视化。
4. 用 Python 脚本（src/py）将测量数据与标签打包成训练集，训练 ML 模型。

注意事项
- COMSOL 为商业软件：自动化强烈推荐 LiveLink for MATLAB。
- EIDORS 需在 MATLAB 或 Octave 中安装并配置好路径。
- 仓库不应直接包含大规模仿真数据；请把合成数据放在 data/synthetic 或使用外部存储并提供下载链接。

下一步
- 我已在仓库添加示例脚本和配置（见提交的文件列表）。你可以先在本地 clone 仓库，按 README 中的 "快速开始" 跑一个小型 demo（2D 或 axisymmetric）验证流程。
