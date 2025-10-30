%% 参数设置
clear
S = 100; % 矩阵大小
rng(1); % 固定随机种子，保证可重复

%% 生成随机矩阵 H, L, R
H = randn(S);        % 原矩阵 H
L = randn(S);        % 左矩阵 L
R = randn(S);        % 右矩阵 R

%% 计算 H 的谱半径
r_H = max(abs(eig(H)));

%% 计算 L*R 的奇异值
mu = svd(L*R);

%% 计算理论半径
r_H_hat = r_H * sqrt(mean(mu.^2));

%% 计算 \hat{H} = L*H*R 的特征值
H_hat = L*H*R;
eig_H_hat = eig(H_hat);

%% 绘图验证
theta = linspace(0, 2*pi, 200);
circle_x = r_H_hat*cos(theta);
circle_y = r_H_hat*sin(theta);

figure;
plot(real(eig_H_hat), imag(eig_H_hat), 'ro', 'MarkerSize', 8, 'LineWidth',1.5); hold on;
plot(circle_x, circle_y, 'b-', 'LineWidth',2);
axis equal;
grid on;
xlabel('Re(\lambda)');
ylabel('Im(\lambda)');

