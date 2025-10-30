% MLON 群落矩阵 + 随机网络结构影响
clear; clc; rng(1);

%% 参数
n = 50;            % 矩阵大小（物种数）
sigma = 5;       % 高斯核参数
p = 0.3;            % 保留边的概率（Erdős–Rényi随机网络）

%% Step 1: 构造 MLON 矩阵 (Toeplitz 结构，高斯核)
k = 0:n-1;  
first_row = exp(- (k.^2) / (2*sigma^2));
K = toeplitz(first_row);   % 群落矩阵 (对称正定)
eig_K = eig(K);
fprintf('最大特征值: %.4f\n', max(real(eig_K)));

%% Step 2: 构造随机网络掩码
M = rand(n) < p;     
M = triu(M,1);       
M = M + M';          % 保证对称 & 无自环

%% Step 3: 稀疏化群落矩阵
K_sparse = K .* M;   

%% Step 4: 计算特征值
eigvals = eig(K_sparse);
lambda_max = max(eigvals);

fprintf('最大特征值: %.4f\n', lambda_max);

%% Step 5: 可视化
figure;

subplot(1,3,1);
imagesc(K); colorbar;
title('原始 MLON 群落矩阵');

subplot(1,3,2);
imagesc(K_sparse); colorbar;
title(sprintf('随机稀疏化矩阵 (p=%.2f)', p));

subplot(1,3,3);
histogram(eigvals,20);
title('稀疏化矩阵的特征值分布');
xlabel('Eigenvalue'); ylabel('Count');
