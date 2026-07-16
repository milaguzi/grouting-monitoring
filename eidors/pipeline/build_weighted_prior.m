function [R, RtR, W] = build_weighted_prior(fmdl_or_P, w, R0)
%BUILD_WEIGHTED_PRIOR Build weighted regularization operator.
%
% 在反演目标函数中使用：
%   min ||dv - J*P*dm||^2 + lambda^2 ||R*dm||^2
% 其中 R = W*P。W 是细单元上的水力权重，P 是 coarse2fine 映射。
% 因此即使反演未知量 dm 很少，正则化仍然能按细网格上的水力先验施加。
%
% Usage:
%   [R,RtR,W] = build_weighted_prior(fmdl, w)
%       Fine-grid identity parameterization, R = W.
%
%   [R,RtR,W] = build_weighted_prior(P, w)
%       Coarse parameterization with coarse2fine P, R = W * P.
%
%   [R,RtR,W] = build_weighted_prior(..., R0)
%       If R0 is supplied, RtR = R' * R0 * R. Otherwise RtR = R' * R.

if isstruct(fmdl_or_P)
    % 如果直接传入 fmdl，表示每个细单元都是一个参数。
    n_elem = size(fmdl_or_P.elems, 1);
    P = speye(n_elem);
else
    % 当前方案主要走这里：P 是动态 coarse2fine 参数映射矩阵。
    P = sparse(fmdl_or_P);
    n_elem = size(P, 1);
end

w = double(w(:));
if numel(w) ~= n_elem
    error('Length of w (%d) must match fine element count (%d).', numel(w), n_elem);
end
W = spdiags(w, 0, n_elem, n_elem);
% R 的行数仍是细单元数，但列数是实际反演参数数。
R = W * P;

if nargin >= 3 && ~isempty(R0)
    RtR = R' * sparse(R0) * R;
else
    RtR = R' * R;
end
end
