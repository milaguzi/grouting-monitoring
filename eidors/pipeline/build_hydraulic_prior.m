function [P_h, w] = build_hydraulic_prior(elem_centers, inj_point, r_t, options)
%BUILD_HYDRAULIC_PRIOR Build hydraulic influence probability and weights.
%
% 输入是固定细正演网格的单元中心 elem_centers，以及由水力参数得到的
% 半径 r_t。输出不是反演结果，而是每个细单元属于浆液影响区的概率 P_h，
% 以及用于正则化的空间权重 w。
%
% P_h is a soft hydraulic influence probability on fine FEM elements.
% w is a clipped spatial regularization weight:
%   w = 1/(P_h + eps), clipped to [w_min, w_max].
% 因此 P_h 越大，w 越小，表示该区域更允许电阻率发生变化；
% P_h 越小，w 越大，表示该区域被更强地约束。
%
% options.type:
%   'isotropic'
%   'fracture_anisotropic'

if nargin < 4 || isempty(options)
    options = struct();
end
if isempty(elem_centers) || size(elem_centers, 2) ~= 3
    error('elem_centers must be Nelem x 3.');
end
inj_point = reshape(double(inj_point), 1, 3);
r_t = max(double(r_t), eps);

type = get_option(options, 'type', 'isotropic');
eps_h = get_option(options, 'eps', 0.05);
w_min = get_option(options, 'w_min', 1);
w_max = get_option(options, 'w_max', 15);
if w_min <= 0 || w_max < w_min
    error('Require 0 < w_min <= w_max.');
end

rel = bsxfun(@minus, elem_centers, inj_point);
switch lower(type)
    case 'isotropic'
        % 各向同性先验：以注浆点为球形中心向外衰减。
        % 这只适合没有明确裂隙方向的测试，不适合作为最终裂隙注浆先验。
        d2 = sum(rel.^2, 2);
        P_h = exp(-d2 ./ (r_t^2));

    case 'fracture_anisotropic'
        % 裂隙各向异性先验：先把距离拆成“裂隙面内距离”和“法向距离”。
        % 面内用水力半径控制，法向用 hf 控制，使异常贴近裂隙面。
        n = get_option(options, 'frac_normal', [0 0 1]);
        n = reshape(double(n), 1, 3);
        n_norm = norm(n);
        if n_norm <= eps
            error('options.frac_normal must be nonzero.');
        end
        n = n ./ n_norm;
        hf = get_option(options, 'hf', 0.08);
        hf = max(double(hf), eps);

        signed_perp = rel * n';
        d_perp2 = signed_perp.^2;
        parallel = rel - signed_perp * n;
        d_parallel = sqrt(sum(parallel.^2, 2));

        mode = get_option(options, 'mode', 'cumulative');
        switch lower(mode)
            case 'cumulative'
                % 累积模式：从注浆点到当前半径以内都允许变化。
                % 适合做累计异常，但不适合相邻时刻差分，因为中间区域会重复变化。
                P_h = exp(-(d_parallel.^2) ./ (r_t^2) - d_perp2 ./ (hf^2));
            case {'front', 'annulus', 'shell'}
                % 前缘模式：只强调 r(t-1) 与 r(t) 之间的新增环带。
                % 这对应你的核心判断：相邻时刻差分反演中，主要变化应出现在
                % 注浆前缘，而不是已经注入过的中心区域。
                r_prev = get_option(options, 'r_prev', 0);
                r_prev = max(double(r_prev), 0);
                r_mid = 0.5 * (r_prev + r_t);
                front_width = get_option(options, 'front_width', []);
                if isempty(front_width)
                    front_width = max(0.5 * max(r_t - r_prev, 0), 0.06);
                end
                front_width = max(double(front_width), eps);
                P_h = exp(-((d_parallel - r_mid).^2) ./ (front_width^2) ...
                    - d_perp2 ./ (hf^2));
            otherwise
                error('Unknown fracture_anisotropic prior mode: %s', mode);
        end

    otherwise
        error('Unknown hydraulic prior type: %s', type);
end

P_h = min(max(P_h, 0), 1);
% 把概率场转成正则化权重。eps_h 防止 P_h 很小时权重无限大，
% w_max 则避免数值系统过硬导致 LSQR 病态。
w = 1 ./ (P_h + eps_h);
w = min(max(w, w_min), w_max);
w = w(:);
P_h = P_h(:);
end

function value = get_option(options, name, default_value)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default_value;
end
end
