% 简单版：斯蒂尔杰斯积分反推出谱分布
% 这个是验证的模式，就是说知道了特征值，求斯蒂尔杰斯积分
% 的复部取极限可以得到谱密度
clear; clc;

% 生成一个对称矩阵（可以换成你自己的矩阵）
n = 200;
A = randn(n);
A = (A + A') / 2;

% 计算特征值
lambda = eig(A);
n = length(lambda);

% 设置参数
eta = 0.5; % 平滑参数，越小越尖锐，越大越平滑
x = linspace(min(lambda)-1, max(lambda)+1, 500); % 横坐标网格

% 斯蒂尔杰斯反演计算谱密度
rho = zeros(size(x));
for k = 1:length(x)
    rho(k) = sum( eta ./ ( (x(k) - lambda).^2 + eta^2 ) ) / (pi * n);
end

% 绘图
plot(x, rho, 'LineWidth',1.2);
xlabel('x'); ylabel('\rho(x)');
title('Spectral Density from Stieltjes Transform');
