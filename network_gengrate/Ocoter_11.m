%% Toeplitz ∘ ER 网络：Weyl + Bernstein 界
clear; clc; rng(2);
n = 300; sigma = 4;
p_list = 0.1:0.1:1;
num_trials = 5;

% --- Toeplitz 矩阵 ---
k = 0:n-1;
first_row = exp(-(k.^2)/(2*sigma^2));
T = toeplitz(first_row);
lambda_T = max(eig(T));
F_T = norm(T,'fro');     % Frobenius 范数

lambda_real = zeros(size(p_list));
lambda_upper = zeros(size(p_list));
lambda_lower = zeros(size(p_list));
lambda_theory = zeros(size(p_list));
lambda_Bern_up = zeros(size(p_list));
lambda_Bern_low = zeros(size(p_list));

for ip = 1:length(p_list)
    p = p_list(ip);
    eigvals_p = zeros(1,num_trials);
    delta_norms = zeros(1,num_trials);

    for t = 1:num_trials
        A = triu(rand(n)<p,1);
        A = A + A' + eye(n);
        K_rand = T .* A;
        K_mean = p*T + (1-p)*eye(n);
        Delta = K_rand - K_mean;

        eigvals_p(t) = max(eig(K_rand));
        delta_norms(t) = norm(Delta,2);
    end

    lambda_real(ip) = mean(eigvals_p);
    mean_Delta = mean(delta_norms);
    lambda_E = max(eig(K_mean));

    % --- Weyl 上下界 ---
    lambda_upper(ip) = lambda_E + mean_Delta;
    lambda_lower(ip) = lambda_E - mean_Delta;

    % --- Szegő 理论主项 ---
    lambda_theory(ip) = 1 + p*(lambda_T - 1);

    % --- Bernstein 误差项 ---
    sigma_sq = p*(1-p)*(F_T^2);
    C = sqrt(2*sigma_sq*log(n));
    lambda_Bern_up(ip) = p*lambda_T + C/n;
    lambda_Bern_low(ip) = p*lambda_T - C/n;
end

figure; hold on; box on;
plot(p_list, lambda_real, 'bo-', 'LineWidth',1.5, 'DisplayName','真实 λ_{max}');
plot(p_list, lambda_theory, 'k--', 'LineWidth',1.5, 'DisplayName','Szegő 理论');
plot(p_list, lambda_upper, 'r--', 'LineWidth',1.3, 'DisplayName','Weyl 上界');
plot(p_list, lambda_lower, 'g--', 'LineWidth',1.3, 'DisplayName','Weyl 下界');
plot(p_list, lambda_Bern_up, 'm:', 'LineWidth',1.8, 'DisplayName','Bernstein 上界');
plot(p_list, lambda_Bern_low, 'c:', 'LineWidth',1.8, 'DisplayName','Bernstein 下界');
xlabel('连接概率 p'); ylabel('最大特征值 λ_{max}');
legend('Location','northwest'); grid on;
title('Toeplitz ∘ ER 网络的 Weyl + Bernstein 特征值界');
