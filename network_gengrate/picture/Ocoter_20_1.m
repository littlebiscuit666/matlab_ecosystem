%% 丰度上下界的两种估计方法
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

% 参数设置
sigma_x_values = 0:0.1:1;       % 横轴
trials = 300;                   % Monte Carlo 次数
z = 1.96;                       % 约95%置信水平
delta = 0.05;                   % 用于Chebyshev

% 存储结果
true_mean = zeros(size(sigma_x_values));
true_std = zeros(size(sigma_x_values));
true_max = zeros(size(sigma_x_values));
norm_upper = zeros(size(sigma_x_values));
norm_lower = zeros(size(sigma_x_values));
cheb_upper = zeros(size(sigma_x_values));
cheb_lower = zeros(size(sigma_x_values));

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
    true_max(ii)  = mean(lambdas); % 画平均实际最大值曲线

    % ---- 方法1：正态近似（Delta方法） ----
    var_est = (lambda0^2) * (sigma_x^2) * S4;
    norm_upper(ii) = lambda0 + z*sqrt(var_est);
    norm_lower(ii) = lambda0 - z*sqrt(var_est);

    % ---- 方法2：Chebyshev界（以概率 ≥1−δ）----
    cheb_bound = sqrt(var_est / delta);
    cheb_upper(ii) = lambda0 + cheb_bound;
    cheb_lower(ii) = lambda0 - cheb_bound;
end

% ---------- 绘图 ----------
figure; hold on; box on;

% 实际平均最大特征值
plot(sigma_x_values, true_max, 'ko-', 'LineWidth', 2, ...
    'DisplayName','Actual  mean(max Re(\lambda))');

% 正态近似区间
fill([sigma_x_values, fliplr(sigma_x_values)], ...
     [norm_upper, fliplr(norm_lower)], ...
     [0.6 0.8 1], 'EdgeColor','b', 'FaceAlpha',0.3, ...
     'DisplayName','Normal approx (95%)');

% Chebyshev区间
fill([sigma_x_values, fliplr(sigma_x_values)], ...
     [cheb_upper, fliplr(cheb_lower)], ...
     [1 0.7 0.7], 'EdgeColor','r', 'FaceAlpha',0.3, ...
     'DisplayName','Chebyshev bound (δ=0.05)');

% 理论lambda0直线
yline(lambda0, 'k--', 'LineWidth',1.5, 'DisplayName','λ₀ (Toeplitz)');

xlabel('\sigma_x', 'FontSize', 12);
ylabel('Max Re(\lambda)', 'FontSize', 12);
title(sprintf('Max eigenvalue vs. \\sigma_x (σ = %.1f, n=%d)', sigma, n), 'FontSize', 13);
legend('Location','best');
grid on;
% ===== 添加理论期望线 =====
c = 0.18;   % 根据拟合或理论修正，0.5~1之间常见
lambda_expected = lambda0 * (1 + c * sigma_x_values.^2);

%% 这又是一个方差，不知道是针对哪一个估计的
plot(sigma_x_values, lambda_expected, '--', 'Color', [0.2 0.6 0.2], ...
    'LineWidth', 2, 'DisplayName', 'E[\lambda_{max}] (theory)');
theory_std = lambda0 * sigma_x_values * sqrt(S4);
plot(sigma_x_values, lambda0 + theory_std, ':k');
plot(sigma_x_values, lambda0 - theory_std, ':k');


hold off;


%%
[U, Lambda] = eig(K);
lambda = diag(Lambda);
[lambda_sorted, idx] = sort(lambda, 'descend');
U = U(:, idx);

lambda1 = lambda_sorted(1);
u1 = U(:,1);

c_theory = lambda1 * sum( ...
    arrayfun(@(j) sum(u1.^2 .* U(:,j).^2) / (lambda1 - lambda_sorted(j)), 2:n) ...
);



