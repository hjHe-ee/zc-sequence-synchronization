function [metric, peakIndex] = zc_diff_corr_sync(rx, refSeq)
% zc_diff_corr_sync
% 差分相关ZC同步方法
%
% 输入：
%   rx     : 接收信号
%   refSeq : 本地参考前导序列，包含CP
%
% 输出：
%   metric    : 差分相关同步度量
%   peakIndex : 最大度量对应的候选起点
%
% 方法说明：
%   普通相关对恒定相位旋转敏感。
%   差分相关使用：
%       d_r[n] = r[n+1] * conj(r[n])
%       d_s[n] = s[n+1] * conj(s[n])
%   可以抵消一部分公共相位偏移和低频相位漂移。

rx = rx(:);
refSeq = refSeq(:);

L = length(refSeq);
rxLen = length(rx);

if rxLen < L
    error('接收信号长度必须大于等于参考序列长度。');
end

% 本地差分参考
dRef = refSeq(2:end) .* conj(refSeq(1:end-1));
Ld = length(dRef);
dRefEnergy = sum(abs(dRef).^2) + eps;

maxCand = rxLen - L + 1;
metric = zeros(maxCand, 1);

for d = 1:maxCand
    rwin = rx(d:d+L-1);

    dRx = rwin(2:end) .* conj(rwin(1:end-1));
    dRxEnergy = sum(abs(dRx).^2) + eps;

    c = sum(conj(dRef) .* dRx);
    metric(d) = abs(c)^2 / (dRefEnergy * dRxEnergy);
end

[~, peakIndex] = max(metric);

end