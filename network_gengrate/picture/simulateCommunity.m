function [time, X, lambda_stage2, lambda_stage3] = simulateCommunity(T, eco, dt, n)
% simulateCommunity 模拟三阶段群落动力学过程
%
% 输入参数：
%   T   : [T1, T2, T3] —— 各阶段持续时间 (秒)
%   eco : 结构体，包含生态参数字段：
%           eco.sigma1, eco.sigma2  —— Toeplitz 核参数
%           eco.d1, eco.d2          —— 物种间距
%           eco.s                   —— 自限制强度 (标量或向量)
%   dt  : 欧拉积分步长
%   n   : 物种数量
%
% 输出参数：
%   time            —— 时间向量
%   X               —— 各物种丰度随时间的矩阵 (n × t)
%   lambda_stage2   —— 阶段2理论最大特征值估计
%   lambda_stage3   —— 阶段3理论最大特征值估计
%
% 示例：
%   T = [2, 1, 3];
%   eco = struct('sigma1',10,'sigma2',2,'d1',6,'d2',2,'s',10);
%   [time,X,lam2,lam3] = simulateCommunity(T,eco,0.01,50);
%

%% ==================== 参数与初始化 ====================
T1 = T(1); T2 = T(2); T3 = T(3);
steps1 = round(T1/dt);
steps2 = round(T2/dt);
steps3 = round(T3/dt);
steps_total = steps1 + steps2 + steps3;

if isscalar(eco.s)
    s = eco.s * ones(n,1);
else
    s = eco.s;
end

x = ones(n,1);
X = zeros(n, steps_total+1);
X(:,1) = x;

%% ==================== 阶段1: 保持平衡 ====================
for k = 1:steps1
    X(:,k+1) = x;  % 保持不变
end

%% ==================== 阶段2: 扰动阶段 ====================
x = x + (-0.3 + 0.6*rand(n,1));  % 添加扰动
A = buildToeplitzMatrix(n, eco.d1, eco.sigma1);
r = s - sum(A,2);

for k = steps1+1 : steps1+steps2
    f = x .* (r - s.*x + (A*x - diag(A).*x));
    x = x + dt*f;
    x(x<0) = 0;
    X(:,k+1) = x;
end

%% ==================== 阶段3: 生态位收缩 ====================
A = buildToeplitzMatrix(n, eco.d2, eco.sigma2);
r = s - sum(A,2);

for k = steps1+steps2+1 : steps_total
    f = x .* (r - s.*x + (A*x - diag(A).*x));
    x = x + dt*f;
    x(x<0) = 0;
    X(:,k+1) = x;
end

%% ==================== 输出与绘图 ====================
time = (0:steps_total)*dt;

figure;
plot(time, X', 'LineWidth', 1);
xlabel('时间 t');
ylabel('丰度 x_i(t)');
title(sprintf('群落状态随时间变化: 全1(%.1fs) → 扰动(d=%.1f,σ=%.1f) → 收缩(d=%.1f,σ=%.1f)', ...
    T1, eco.d1, eco.sigma1, eco.d2, eco.sigma2));
grid on;
xline(T1,'--r','扰动开始');
xline(T1+T2,'--r','间距减小');

%% ==================== 理论特征值估计 ====================
lambda_stage2 = -s(1) + 2*eco.sigma1*sqrt(pi)/eco.d1;
lambda_stage3 = -s(1) + 2*eco.sigma2*sqrt(pi)/eco.d2;

fprintf('阶段2 理论最大特征值估计 λ ≈ %.3f\n', lambda_stage2);
fprintf('阶段3 理论最大特征值估计 λ ≈ %.3f\n', lambda_stage3);

end

%% ==================== 辅助函数 ====================
function A = buildToeplitzMatrix(n, d, sigma)
    a = d^2 / (4*sigma^2);
    c = exp(-a*((0:n-1).^2));
    A = toeplitz(c);
    A = A - diag(diag(A));  % 去掉自作用项
end
