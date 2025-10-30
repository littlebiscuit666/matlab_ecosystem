clear; clc; close all;

% 参数设置
n = 50;                % 矩阵维度
sigma = 10;            % Toeplitz 参数
p_values = 0.1:0.1:1.0; % 连接概率
num_trials = 5;         % 每个 p 重复次数
delta = 0.1;           % 高概率参数
C = 1;                  % Bernstein 常数 (可调)

% 构造 Toeplitz 矩阵 K
k = 0:n-1;
first_row = exp(-(k.^2)/(2*sigma^2));
K = toeplitz(first_row);

% 计算辅助量
V = 2 * sum(exp(-k(2:end).^2 / sigma^2));
L = exp(-1/(2*sigma^2));

% 定义 Szegő 理论主阶函数 f_p(0)
f0 = @(p) 1 + 2*p*sum(exp(-k(2:end).^2/(2*sigma^2)));

% 初始化结果存储
eig_mean = zeros(size(p_values));
eig_upper = zeros(size(p_values));
eig_lower = zeros(size(p_values));
theory = zeros(size(p_values));

% 主循环
for idx = 1:length(p_values)
    p = p_values(idx);
    eigs_all = zeros(1, num_trials);
    
    for t = 1:num_trials
        % 构造对称 ER 掩码 (主对角保留)
        M = triu(rand(n) < p, 1);
        M = M + M' + eye(n);
        
        % 稀疏化矩阵
        Kp = K .* M;
        
        % 最大特征值
        eigs_all(t) = max(eig(Kp));
    end
    
    eig_mean(idx) = mean(eigs_all);
    
    % 理论上下界
    eps_val = C * (sqrt(p*(1-p)*V*log(2*n/delta)) + L*log(2*n/delta));
    eig_upper(idx) = f0(p) + eps_val;
    eig_lower(idx) = f0(p) - eps_val;
    theory(idx)    = f0(p);
end

% 绘图
figure;
plot(p_values, eig_mean, 'o-', 'LineWidth',1.5, 'DisplayName','Simulated \lambda_{max}');
hold on;
plot(p_values, eig_upper, '--', 'LineWidth',1.2, 'DisplayName','Upper bound');
plot(p_values, eig_lower, '--', 'LineWidth',1.2, 'DisplayName','Lower bound');
plot(p_values, theory, ':', 'LineWidth',1.5, 'DisplayName','main term');
xlabel('Connection probability p');
ylabel('\lambda_{max}');
legend('Location','northwest');
grid on; box on;
title('Toeplitz \circ ER network: eigenvalue bounds vs p');
