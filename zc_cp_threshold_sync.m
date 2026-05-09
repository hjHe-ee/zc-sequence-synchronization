function [metric, detectIndex, thresholdUsed, peakIndex] = zc_cp_threshold_sync(rx, symLen, cpLen, threshold)
% zc_cp_threshold_sync
% CP阈值检测同步方法
%
% 输入：
%   rx        : 接收信号
%   symLen    : CP后面的OFDM/ZC主体长度
%   cpLen     : CP长度
%   threshold : 阈值
%               若为空或未给出，则使用自适应阈值
%
% 输出：
%   metric        : CP相关归一化度量
%   detectIndex   : 第一个超过阈值的候选起点
%   thresholdUsed : 实际使用阈值
%   peakIndex     : CP相关峰值位置
%
% 方法说明：
%   CP是主体尾部的复制，因此在正确符号起点d处：
%       rx[d : d+cpLen-1]
%   应与：
%       rx[d+symLen : d+symLen+cpLen-1]
%   高度相关。
%
%   度量：
%       M(d) = |sum conj(r_cp) * r_tail|^2 / (E_cp * E_tail)

rx = rx(:);
rxLen = length(rx);

if rxLen < symLen + cpLen
    error('接收信号长度不足。');
end

maxCand = rxLen - symLen - cpLen + 1;
metric = zeros(maxCand, 1);

for d = 1:maxCand
    cpPart   = rx(d : d+cpLen-1);
    tailPart = rx(d+symLen : d+symLen+cpLen-1);

    p = sum(conj(cpPart) .* tailPart);
    e1 = sum(abs(cpPart).^2);
    e2 = sum(abs(tailPart).^2);

    metric(d) = abs(p)^2 / (e1 * e2 + eps);
end

[~, peakIndex] = max(metric);

% 阈值策略
if nargin < 4 || isempty(threshold)
    % 自适应阈值：均值 + 3倍标准差，但限制在[0.15, 0.85]
    thresholdUsed = mean(metric) + 3*std(metric);
    thresholdUsed = min(max(thresholdUsed, 0.15), 0.85);
else
    thresholdUsed = threshold;
end

idx = find(metric >= thresholdUsed, 1, 'first');

if isempty(idx)
    % 若没有超过阈值，则退化为峰值检测
    detectIndex = peakIndex;
else
    detectIndex = idx;
end

end