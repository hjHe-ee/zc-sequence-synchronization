function [metric, peakIndex] = zc_segmented_corr_sync(rx, refSeq, numSeg)
% zc_segmented_corr_sync
% 分段相关ZC同步方法
%
% 输入：
%   rx      : 接收信号，列向量或行向量
%   refSeq  : 本地参考前导序列，包含CP
%   numSeg  : 分段数
%
% 输出：
%   metric    : 同步度量
%   peakIndex : 最大度量对应的候选起点
%
% 方法说明：
%   将本地参考序列分为numSeg段。
%   每段分别做归一化相关，然后将各段相关幅度平方相加。
%   分段相关相比整段相关，对频偏、相位漂移和多径扩展更稳健一些。

rx = rx(:);
refSeq = refSeq(:);

L = length(refSeq);
rxLen = length(rx);

if rxLen < L
    error('接收信号长度必须大于等于参考序列长度。');
end

numSeg = max(1, round(numSeg));
numSeg = min(numSeg, L);

maxCand = rxLen - L + 1;
metric = zeros(maxCand, 1);

% 分段边界
edge = round(linspace(1, L+1, numSeg+1));

% 预先取出每段参考
refCell = cell(numSeg, 1);
refNorm = zeros(numSeg, 1);

for s = 1:numSeg
    idx1 = edge(s);
    idx2 = edge(s+1) - 1;
    refCell{s} = refSeq(idx1:idx2);
    refNorm(s) = sum(abs(refCell{s}).^2) + eps;
end

for d = 1:maxCand
    accMetric = 0;

    for s = 1:numSeg
        idx1 = edge(s);
        idx2 = edge(s+1) - 1;

        rseg = rx(d+idx1-1 : d+idx2-1);
        rNorm = sum(abs(rseg).^2) + eps;

        c = sum(conj(refCell{s}) .* rseg);
        accMetric = accMetric + abs(c)^2 / (refNorm(s) * rNorm);
    end

    metric(d) = accMetric / numSeg;
end

[~, peakIndex] = max(metric);

end