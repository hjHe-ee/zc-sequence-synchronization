function [metric, peakIndex] = zc_pauli_symmetric_sync(rx, zcSeq, cpLen)
% zc_pauli_symmetric_sync
% 对称序列的Pauli相关同步方法
%
% 输入：
%   rx    : 接收信号
%   zcSeq : ZC基础序列，长度N
%   cpLen : CP长度
%
% 输出：
%   metric    : Pauli相关同步度量
%   peakIndex : 最大度量对应的候选起点
%
% 本函数假设本地前导结构为：
%   body = [zcSeq ; conj(flipud(zcSeq))]
%   preamble = [body(end-cpLen+1:end) ; body]
%
% Pauli相关思想：
%   对称前导可以构造二分量向量：
%
%       r_n = [ r_left(n) ;
%               r_right_mirror(n) ]
%
%       s_n = [ zc(n) ;
%               conj(zc(n)) ]
%
%   其中 r_right_mirror 是接收右半部分反向后的序列。
%
%   使用 Pauli 基：
%       I, sigma_x, sigma_y, sigma_z
%
%   分别计算：
%       C_a = sum_n s_n^H * Sigma_a * r_n
%
%   最后将多个Pauli通道的能量合并为同步度量。
%
%   该方法利用了前导序列的镜像共轭对称结构，
%   在多径和噪声场景下可提供额外的结构性检测增益。

rx = rx(:);
zcSeq = zcSeq(:);

N = length(zcSeq);
bodyLen = 2*N;
preambleLen = cpLen + bodyLen;

rxLen = length(rx);

if rxLen < preambleLen
    error('接收信号长度不足。');
end

maxCand = rxLen - preambleLen + 1;
metric = zeros(maxCand, 1);

% 本地二分量参考
s1 = zcSeq;
s2 = conj(zcSeq);

sEnergy = sum(abs(s1).^2 + abs(s2).^2) + eps;

for d = 1:maxCand
    bodyStart = d + cpLen;
    body = rx(bodyStart : bodyStart + bodyLen - 1);

    rLeft  = body(1:N);
    rRight = body(N+1:end);

    % 右半部分反向，与左半部分逐点配对
    r2 = flipud(rRight);
    r1 = rLeft;

    rEnergy = sum(abs(r1).^2 + abs(r2).^2) + eps;

    % Pauli-I:
    % s^H * I * r
    cI = sum(conj(s1).*r1 + conj(s2).*r2);

    % Pauli-X:
    % sigma_x = [0 1; 1 0]
    cX = sum(conj(s1).*r2 + conj(s2).*r1);

    % Pauli-Y:
    % sigma_y = [0 -j; j 0]
    cY = sum(conj(s1).*(-1j*r2) + conj(s2).*(1j*r1));

    % Pauli-Z:
    % sigma_z = [1 0; 0 -1]
    cZ = sum(conj(s1).*r1 - conj(s2).*r2);

    % 合并Pauli通道能量
    metric(d) = (abs(cI)^2 + abs(cX)^2 + abs(cY)^2 + abs(cZ)^2) ...
                / (4 * sEnergy * rEnergy);
end

[~, peakIndex] = max(metric);

end