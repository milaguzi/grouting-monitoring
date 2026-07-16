function r_t = calc_hydraulic_radius(params, time_vec)
%CALC_HYDRAULIC_RADIUS Estimate hydraulic influence radius at each time.
%
% 这个函数只根据工程水力参数估算浆液可能扩散半径，不读取 COMSOL 的
% dl.Se。这样做的目的是把“渗流先验”作为独立约束引入反演，而不是
% 直接把 COMSOL 饱和度结果当成反演答案。
%
% Supported models:
%   params.model = 'cubic_law'
%       r_t = integral b_f^2/(12*mu) * (p_inj-p_w)/L dt
%
%   params.model = 'volume_balance'
%       r_t = sqrt(Q(t)/(eta*pi*b_f))
%
% Required fields:
%   bf, model
%
% Cubic-law fields:
%   mu, L, p_inj, p_w
%
% Volume-balance fields:
%   Q, eta

if nargin < 2 || isempty(time_vec)
    error('time_vec is required.');
end
time_vec = time_vec(:)';
if numel(time_vec) < 1
    error('time_vec must contain at least one time value.');
end

model = get_field(params, 'model', 'cubic_law');
bf = require_field(params, 'bf');
bf = scalar_value(bf, 'bf');

switch lower(model)
    case 'cubic_law'
        % 裂隙立方定律：由压差估计沿裂隙的平均推进速度，再对时间积分。
        % 适合已知注浆压力、水压、浆液黏度和特征流动长度的情况。
        mu = scalar_value(require_field(params, 'mu'), 'mu');
        L = scalar_value(require_field(params, 'L'), 'L');
        p_inj = expand_to_time(require_field(params, 'p_inj'), time_vec, 'p_inj');
        p_w = expand_to_time(get_field(params, 'p_w', 0), time_vec, 'p_w');
        dp = max(p_inj - p_w, 0);
        v = (bf^2 ./ (12 * mu)) .* (dp ./ L);
        r_t = zeros(size(time_vec));
        for k = 2:numel(time_vec)
            dt = time_vec(k) - time_vec(k-1);
            if dt < 0
                error('time_vec must be nondecreasing.');
            end
            r_t(k) = r_t(k-1) + 0.5 * (v(k-1) + v(k)) * dt;
        end

    case 'volume_balance'
        % 体积守恒模型：把累计注浆体积摊到等效裂隙圆盘中。
        % 这里 Q(t) 是累计量，因此 r_t 会随时间增大；eta 用于修正
        % 浆液并非全部进入目标裂隙的情况。
        Q = expand_to_time(require_field(params, 'Q'), time_vec, 'Q');
        eta = scalar_value(require_field(params, 'eta'), 'eta');
        if eta <= 0
            error('params.eta must be positive.');
        end
        r_t = sqrt(max(Q, 0) ./ max(eta * pi * bf, eps));

    otherwise
        error('Unknown hydraulic radius model: %s', model);
end

r_min = get_field(params, 'r_min', 1e-6);
r_max = get_field(params, 'r_max', inf);
% 限制半径范围，避免早期半径为 0 或后期半径超过模型尺度导致 ROI 异常。
r_t = min(max(r_t, r_min), r_max);
end

function value = require_field(s, name)
if ~isfield(s, name)
    error('params.%s is required.', name);
end
value = s.(name);
end

function value = get_field(s, name, default_value)
if isfield(s, name)
    value = s.(name);
else
    value = default_value;
end
end

function out = scalar_value(value, name)
if numel(value) ~= 1
    error('params.%s must be scalar.', name);
end
out = double(value);
end

function out = expand_to_time(value, time_vec, name)
value = double(value);
if isscalar(value)
    out = repmat(value, size(time_vec));
elseif numel(value) == numel(time_vec)
    out = reshape(value, size(time_vec));
else
    error('params.%s must be scalar or have numel(time_vec) values.', name);
end
end
