%% ===========================
% 斯蒂尔杰斯反演法估计谱分布
% ===========================
clear; clc;

n = 200;
sigma = 3;
d_mu = 1;

% 构造 Toeplitz 矩阵
mu = (0:n-1) * d_mu;
T = toeplitz(exp(-((0:n-1).^2)/(4*sigma^2)));

% 构造正对角阵
D = diag(abs(randn(n,1)));

% 构造 M
M = D * T;

% 定义复数平面上的点 z = λ + iε
lambda = linspace(-5,5,400);
epsilon = 0.05;   % 小虚部，越小越精细
rho = zeros(size(lambda));

for k = 1:length(lambda)
    z = lambda(k) + 1i*epsilon;
    resolvent = (z*eye(n) - M);
    g = trace(inv(resolvent)) / n;   % Stieltjes transform
    rho(k) = -imag(g)/pi;            % 反演得到谱密度
end

% 归一化
rho = rho / trapz(lambda, rho);

% 绘制结果
figure;
plot(lambda, rho, 'LineWidth', 2);
xlabel('\lambda'); ylabel('\rho(\lambda)');
title('Stieltjes transform inversion of the spectrum');
grid on;

eig_M = eig(M);
figure()
histogram(real(eig_M),30)