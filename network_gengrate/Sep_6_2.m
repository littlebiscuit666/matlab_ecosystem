%% 参数设置
clear
S = 200;                 % 矩阵大小
sigma_noise = 1.0;       % 高斯随机交互的标准差
sigma_toep = 10.0;       % Toeplitz 核的尺度参数

%% 1. 生成 Toeplitz 核
c = exp(- (0:S-1).^2 / (2 * sigma_toep^2));   % 高斯核
T = toeplitz(c);                              % Toeplitz 矩阵

%% 2. 生成异质度分布 (例如 Pareto-like)
% 参数设置
gamma = 9;      % 幂律指数
kmin = 1;         % 最小度数

%% 生成幂律分布的节点度向量,然后作为mask，作用于Toeplitz矩阵
u = rand(S,1);                       % 均匀随机数
k = kmin * (1 - u).^(-1/(gamma-1));  % 反函数变换生成幂律

% 可选：取整得到离散度
k_mean = mean(k);

% 可视化度分布
figure;
histogram(k,50,'Normalization','probability');
xlabel('Degree k');
ylabel('Probability');
title(['Power-law Degree Distribution, \gamma = ', num2str(gamma)]);

%% 3. 计算连接概率 pij
pij = (k' * k) / (2 * k_mean * S);            % 外积除归一化
pij = min(pij, 1.0);                          % clip 到 [0,1]

%% 4. 随机 mask
mask = rand(S) < pij;                         % Bernoulli 抽样

%% 5. 构造两种 M
% 方案 A: 结构化 Toeplitz 被稀疏化
M_A = T .* mask;

% 方案 B: T不加入网络结构的toeplitz
M_B = T;

%% 7. 计算特征值
eig_MA = eig(M_A);
eig_MB = eig(M_B);

%% 8. 绘制结果
figure;
subplot(1,2,1);
plot(real(eig_MA), imag(eig_MA), 'k.', 'MarkerSize', 6);
axis equal;
title('Spectrum of Toeplitz masked');
xlabel('Real'); ylabel('Imag');

subplot(1,2,2);
plot(real(eig_MB), imag(eig_MB), 'b.', 'MarkerSize', 6);
axis equal;
title('Spectrum of Toeplitz');
xlabel('Real'); ylabel('Imag');

