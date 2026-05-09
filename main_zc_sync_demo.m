%% main_zc_sync_demo.m
% ZC序列符号同步演示
% 场景：多径 Rayleigh 信道 + AWGN
% 方法：
%   1) 分段相关
%   2) 差分相关
%   3) CP阈值检测
%   4) 对称序列Pauli相关

clear; clc; close all;

%% ===================== 系统参数 =====================

Nzc        = 127;        % ZC序列长度，建议取奇数
u          = 25;         % ZC根，需与Nzc互素
cpLen      = 32;         % CP长度
numSeg     = 8;          % 分段相关的分段数
snrDb      = 10;          % 信噪比
guardLen   = 180;        % 帧前保护间隔
payloadLen = 600;        % 随机负载长度

% 多径信道参数
pathDelay  = [0 3 7];                 % 多径延迟，单位：采样点
pathPowerDb = [0 -8 -12];           % 各径平均功率，dB

%% ===================== 生成ZC序列 =====================
n = (0:Nzc-1).';

% 奇长度ZC序列
zc = exp(-1j*pi*u*n.*(n+1)/Nzc);
zc = zc / sqrt(mean(abs(zc).^2));

% 构造对称ZC前导：
% 第一半：zc
% 第二半：conj(flipud(zc))
%
% 这种结构便于普通相关、差分相关和Pauli对称相关同时工作。
symBody = [zc; conj(flipud(zc))];
symLen  = length(symBody);

% 加CP
preamble = [symBody(end-cpLen+1:end); symBody];
preambleLen = length(preamble);

%% ===================== 生成随机负载 =====================
bitsI = 2*randi([0 1], payloadLen, 1) - 1;
bitsQ = 2*randi([0 1], payloadLen, 1) - 1;
payload = (bitsI + 1j*bitsQ) / sqrt(2);

tx = [zeros(guardLen,1); preamble; payload];

trueStart = guardLen + 1;        % 前导CP起点
trueBodyStart = trueStart + cpLen;

%% ===================== 多径信道 =====================
maxDelay = max(pathDelay);
h = zeros(maxDelay+1, 1);

pathAmp = 10.^(pathPowerDb(:)/20);
rayleighCoeff = (randn(length(pathDelay),1) + 1j*randn(length(pathDelay),1)) / sqrt(2);
pathCoeff = pathAmp .* rayleighCoeff;

for k = 1:length(pathDelay)
    h(pathDelay(k)+1) = pathCoeff(k);
end

% 归一化信道能量
h = h / norm(h);

rxClean = filter(h, 1, tx);

%% ===================== 加AWGN =====================
sigPower = mean(abs(rxClean).^2);
noisePower = sigPower / 10^(snrDb/10);
noise = sqrt(noisePower/2) * (randn(size(rxClean)) + 1j*randn(size(rxClean)));
rx = rxClean + noise;

%% ===================== 四种同步方法（带计时） =====================

% 1) 分段相关
tic;
[metricSeg, idxSeg] = zc_segmented_corr_sync(rx, preamble, numSeg);
timeSeg = toc;

% 2) 差分相关
tic;
[metricDiff, idxDiff] = zc_diff_corr_sync(rx, preamble);
timeDiff = toc;

% 3) CP阈值检测
cpThreshold = 0.75;
tic;
[metricCP, idxCP, cpThUsed, idxCPPeak] = zc_cp_threshold_sync(rx, symLen, cpLen, cpThreshold);
timeCP = toc;

% 4) Pauli对称相关
tic;
[metricPauli, idxPauli] = zc_pauli_symmetric_sync(rx, zc, cpLen);
timePauli = toc;

%% ===================== 结果输出 =====================
fprintf('\n========== ZC符号同步结果 ==========\n');
fprintf('真实前导CP起点        : %d\n', trueStart);
fprintf('真实ZC主体起点        : %d\n', trueBodyStart);
fprintf('------------------------------------\n');
fprintf('分段相关检测起点      : %d, 误差 = %+d samples\n', idxSeg, idxSeg - trueStart);
fprintf('差分相关检测起点      : %d, 误差 = %+d samples\n', idxDiff, idxDiff - trueStart);
fprintf('CP阈值检测起点        : %d, 误差 = %+d samples\n', idxCP, idxCP - trueStart);
fprintf('CP相关峰值起点        : %d, 误差 = %+d samples\n', idxCPPeak, idxCPPeak - trueStart);
fprintf('Pauli相关检测起点     : %d, 误差 = %+d samples\n', idxPauli, idxPauli - trueStart);
fprintf('====================================\n\n');

%% ===================== 运行时间统计 =====================
fprintf('\n========== 算法运行时间 ==========\n');
fprintf('分段相关      : %.4f ms\n', timeSeg * 1000);
fprintf('差分相关      : %.4f ms\n', timeDiff * 1000);
fprintf('CP阈值检测    : %.4f ms\n', timeCP * 1000);
fprintf('Pauli对称相关 : %.4f ms\n', timePauli * 1000);
fprintf('================================\n\n');

%% ===================== 可视化 =====================
figure('Name','ZC同步检测过程','Color','w','Position',[100 80 1200 850]);

subplot(5,1,1);
stem(0:length(h)-1, abs(h), 'filled'); grid on;
xlabel('Delay / samples');
ylabel('|h|');
title('多径信道冲激响应幅度');

subplot(5,1,2);
plot(abs(rx), 'LineWidth', 1); grid on; hold on;
xline(trueStart, 'k--', 'True CP Start', 'LineWidth', 1.2);
xline(trueBodyStart, 'r--', 'True Body Start', 'LineWidth', 1.2);
xlabel('Sample index');
ylabel('|r[n]|');
title(sprintf('接收信号幅度，多径 + AWGN，SNR = %.1f dB', snrDb));

subplot(5,1,3);
plot(metricSeg, 'LineWidth', 1.2); grid on; hold on;
xline(trueStart, 'k--', 'True');
xline(idxSeg, 'r-', 'Segmented');
xlabel('Candidate start index');
ylabel('Metric');
title('分段相关同步度量');

subplot(5,1,4);
plot(metricDiff, 'LineWidth', 1.2); grid on; hold on;
xline(trueStart, 'k--', 'True');
xline(idxDiff, 'r-', 'Differential');
xlabel('Candidate start index');
ylabel('Metric');
title('差分相关同步度量');

subplot(5,1,5);
plot(metricCP, 'LineWidth', 1.2); grid on; hold on;
yline(cpThUsed, 'm--', 'CP threshold');
xline(trueStart, 'k--', 'True');
xline(idxCP, 'r-', 'CP threshold');
xline(idxCPPeak, 'b-', 'CP peak');
xlabel('Candidate start index');
ylabel('Metric');
title('CP阈值检测同步度量');

figure('Name','Pauli对称相关同步结果','Color','w','Position',[150 120 1100 500]);

plot(metricPauli, 'LineWidth', 1.3); grid on; hold on;
xline(trueStart, 'k--', 'True CP Start', 'LineWidth', 1.2);
xline(idxPauli, 'r-', 'Pauli Detection', 'LineWidth', 1.2);
xlabel('Candidate start index');
ylabel('Metric');
title('对称ZC序列Pauli相关同步度量');

%% ===================== 局部放大比较 =====================
winLeft  = 80;
winRight = 160;
zoomStart = max(1, trueStart - winLeft);
zoomEnd = min(length(metricSeg), trueStart + winRight);

figure('Name','同步度量局部放大比较','Color','w','Position',[180 140 1200 700]);

subplot(4,1,1);
plot(zoomStart:zoomEnd, metricSeg(zoomStart:zoomEnd), 'LineWidth', 1.2); grid on; hold on;
xline(trueStart,'k--'); xline(idxSeg,'r-');
ylabel('Metric');
title('分段相关');

subplot(4,1,2);
plot(zoomStart:zoomEnd, metricDiff(zoomStart:zoomEnd), 'LineWidth', 1.2); grid on; hold on;
xline(trueStart,'k--'); xline(idxDiff,'r-');
ylabel('Metric');
title('差分相关');

subplot(4,1,3);
plot(zoomStart:zoomEnd, metricCP(zoomStart:zoomEnd), 'LineWidth', 1.2); grid on; hold on;
yline(cpThUsed, 'm--');
xline(trueStart,'k--'); xline(idxCP,'r-'); xline(idxCPPeak,'b-');
ylabel('Metric');
title('CP阈值检测');

subplot(4,1,4);
plot(zoomStart:zoomEnd, metricPauli(zoomStart:zoomEnd), 'LineWidth', 1.2); grid on; hold on;
xline(trueStart,'k--'); xline(idxPauli,'r-');
xlabel('Candidate start index');
ylabel('Metric');
title('Pauli对称相关');

%% ===================== 算法运行时间柱状图 =====================
figure('Name','算法运行时间对比','Color','w','Position',[200 160 800 500]);

% 准备数据
algorithms = {'分段相关', '差分相关', 'CP阈值检测', 'Pauli对称相关'};
executionTimes = [timeSeg, timeDiff, timeCP, timePauli] * 1000; % 转换为毫秒

% 绘制柱状图
bar(executionTimes, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k', 'LineWidth', 1.2);
grid on;
set(gca, 'XTickLabel', algorithms, 'FontSize', 11);
ylabel('运行时间 (ms)', 'FontSize', 12);
xlabel('同步算法', 'FontSize', 12);
title(sprintf('各算法运行时间对比 (SNR = %.1f dB, 序列长度 = %d)', snrDb, Nzc), 'FontSize', 13);

% 在柱状图顶部添加数值标签
for i = 1:length(executionTimes)
    text(i, executionTimes(i) + max(executionTimes)*0.02, ...
         sprintf('%.3f ms', executionTimes(i)), ...
         'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold');
end

% 设置y轴范围，留出标签空间
ylim([0, max(executionTimes) * 1.15]);

