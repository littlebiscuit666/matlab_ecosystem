%% 特征值扰动的三种估计方法比较
clc; clear; rng(1);

n = 50;
sigma = 4;              % 固定Toeplitz矩阵的sigma
k = 0:n-1;
first_row = exp(-(k.^2)/(4*sigma^2));
K = toeplitz(first_row);

% 最大特征值及向量
[vecs, vals] = eigs(K,1,'la');
lambda0 = real(vals);
v0 = vecs(:,1);
v0 = v0/norm(v0);
S4 = sum(v0.^4);

% 计算所有特征对用于二阶修正
[U, Lambda] = eig(K);
lambda_all = diag(Lambda);
[lambda_sorted, idx] = sort(lambda_all, 'descend');
U_sorted = U(:, idx);

% 计算二阶修正系数
c_theory = 0;
for j = 2:n
    Sk = sum((v0.^2) .* (U_sorted(:,j).^2));
    c_theory = c_theory + Sk / (lambda0 - lambda_sorted(j));
end
c_theory = lambda0 * c_theory;

fprintf('二阶修正系数 c_theory = %.6f\n', c_theory);

% 参数设置
sigma_x_values = 0:0.1:1;       % 横轴
trials = 300;                   % Monte Carlo 次数
z = 1.96;                       % 约95%置信水平
delta = 0.05;                   % 用于Chebyshev

% 存储结果
true_mean = zeros(size(sigma_x_values));
true_std = zeros(size(sigma_x_values));
true_max = zeros(size(sigma_x_values));

% 三种方法的上下界存储
cheb_upper = zeros(size(sigma_x_values));
cheb_lower = zeros(size(sigma_x_values));
first_order_upper = zeros(size(sigma_x_values));
first_order_lower = zeros(size(sigma_x_values));
second_order_upper = zeros(size(sigma_x_values));
second_order_lower = zeros(size(sigma_x_values));

for ii = 1:length(sigma_x_values)
    sigma_x = sigma_x_values(ii);

    % ---- Monte Carlo 模拟真实最大特征值 ----
    lambdas = zeros(trials,1);
    for t=1:trials
        X = diag(1 + sigma_x*randn(n,1));
        M = X*K;
        ev = eig(M);
        lambdas(t) = max(real(ev));
    end
    true_mean(ii) = mean(lambdas);
    true_std(ii)  = std(lambdas);
    true_max(ii)  = mean(lambdas);

    % ---- 公共参数 ----
    var_est = (lambda0^2) * (sigma_x^2) * S4;
    std_est = sqrt(var_est);
    
    % ---- 方法1：Chebyshev界 ----
    cheb_bound = std_est / sqrt(delta);
    cheb_upper(ii) = lambda0 + cheb_bound;
    cheb_lower(ii) = lambda0 - cheb_bound;
    
    % ---- 方法2：一阶估计（正态近似） ----
    first_order_upper(ii) = lambda0 + z * std_est;
    first_order_lower(ii) = lambda0 - z * std_est;
    
    % ---- 方法3：二阶估计 ----
    % 期望值：λ₀ + c_theory * σ_x²
    lambda_second_order_mean = lambda0 + c_theory * sigma_x^2;
    % 方差仍然用一阶近似（因为二阶方差计算复杂）
    second_order_upper(ii) = lambda_second_order_mean + z * std_est;
    second_order_lower(ii) = lambda_second_order_mean - z * std_est;
end

% ---------- 绘图 ----------
figure; hold on; box on;

% 1. Chebyshev区间（最宽，最淡）
fill([sigma_x_values, fliplr(sigma_x_values)], ...
     [cheb_upper, fliplr(cheb_lower)], ...
     [1 0.95 0.95], 'EdgeColor', [1 0.8 0.8], 'LineWidth', 1, ...
     'DisplayName','Chebyshev bound (δ=0.05)');

% 2. 一阶估计区间（蓝色更突出）
fill([sigma_x_values, fliplr(sigma_x_values)], ...
     [first_order_upper, fliplr(first_order_lower)], ...
     [0.7 0.8 1], 'EdgeColor', [0.2 0.4 0.9], 'LineWidth', 1, ...
     'DisplayName','First order (95% normal)');

% 3. 二阶估计区间（绿色内缩，更淡）
fill([sigma_x_values, fliplr(sigma_x_values)], ...
     [second_order_upper, fliplr(second_order_lower)], ...
     [0.95 1 0.95], 'EdgeColor', [0.7 0.9 0.7], 'LineWidth', 1, ...
     'DisplayName','Second order (95% normal)');

% 理论参考线
yline(lambda0, 'k--', 'LineWidth', 2, 'DisplayName','λ₀ (Toeplitz)');

% 二阶期望理论线（绿色虚线）
lambda_second_order_theory = lambda0 + c_theory * sigma_x_values.^2;
plot(sigma_x_values, lambda_second_order_theory, '--', 'Color', [0.1 0.6 0.1], 'LineWidth', 1.5, ...
    'DisplayName','Second order mean E[λ]');

% 一阶期望理论线（蓝色实线，更突出）
plot(sigma_x_values, lambda0*ones(size(sigma_x_values)), 'b-', 'LineWidth', 1.5, ...
    'DisplayName','First order mean E[λ]');

% 实际平均最大特征值
plot(sigma_x_values, true_max, 'ko-', 'LineWidth', 3, ...
    'DisplayName','Actual mean(max Re(\lambda))', 'MarkerSize', 3, 'MarkerFaceColor', 'k');


xlabel('\sigma_x', 'FontSize', 12);
ylabel('Max Re(\lambda)', 'FontSize', 12);
title(sprintf('特征值扰动分析: 三种估计方法比较 (n=%d)', n), 'FontSize', 13);
legend('Location', 'northwest', 'FontSize', 10);
grid on;

% 设置坐标轴范围，更好地显示区间
ylim([lambda0 - 1, max(cheb_upper) + 0.5]);
hold off;

% ---------- 打印关键信息 ----------
fprintf('\n=== 关键参数 ===\n');
fprintf('λ₀ = %.6f\n', lambda0);
fprintf('S₄ = %.6f\n', S4);
fprintf('1/n = %.6f (均匀参考)\n', 1/n);
fprintf('S₄/(1/n) = %.3f (集中度指标)\n', S4 * n);
fprintf('二阶修正系数 c = %.6f\n', c_theory);

% 显示在σ_x=1时的区间宽度比较
fprintf('\n=== 在σ_x=1时的区间宽度比较 ===\n');
fprintf('Chebyshev区间宽度: %.4f\n', cheb_upper(end) - cheb_lower(end));
fprintf('一阶估计区间宽度: %.4f\n', first_order_upper(end) - first_order_lower(end));
fprintf('二阶估计区间宽度: %.4f\n', second_order_upper(end) - second_order_lower(end));
fprintf('Chebyshev/一阶宽度比: %.2f\n', (cheb_upper(end)-cheb_lower(end))/(first_order_upper(end)-first_order_lower(end)));