% 参数设置
%% 这个是修改了左下角和右上角的比例
clear
n = 200;        % 矩阵大小
sigma = 3;      % 高斯核参数
alpha = 2.5;    % 左下角缩放系数

% 生成 Toeplitz 矩阵首行
k = 0:(n-1);
c = exp(-k.^2 / (2*sigma^2));   % 高斯核
T = toeplitz(c);                % 对称 Toeplitz 矩阵

% 修改：右上角保持不变，左下角乘 alpha
for i = 1:n
    for j = 1:n
        if i > j
            T(i,j) = alpha * T(i,j);  % 左下角缩放
        end
%         if i<j
%             T(i,j) = T(i,j);
%         end
    end
end

% 计算特征值
eigvals = eig(T);

% 绘图
figure;
plot(real(eigvals), imag(eigvals), 'b.', 'MarkerSize', 8);
xlabel('Re(\lambda)');
ylabel('Im(\lambda)');
title(sprintf('Eigenvalue Distribution of Modified Toeplitz (n=%d, sigma=%g, alpha=%.2f)', n, sigma, alpha));
axis equal;
grid on;

% 计算 Toeplitz 符号函数
% ------------------------
theta = linspace(0, 2*pi, 2000);   % 采样点
m = n-1;                           % 截断阶数 (取到 n-1 阶)

% 系数向量，包含 k = -m..m
kvec = -m:m;
coeffs = exp(-(abs(kvec)).^2 / (2*sigma^2));   % c_{|k|}

% 计算符号函数 f(theta) = sum_k c_{|k|} * exp(i*k*theta)
Ktheta = kvec.' * theta;           % (2m+1) x length(theta)
f_theta = coeffs * exp(1i * Ktheta);

% 在同一图上绘制符号曲线
hold on;
plot(real(f_theta), imag(f_theta), 'r-', 'LineWidth', 1.5);
legend('Eigenvalues','Symbol function f(e^{i\theta})','Location','best');


%%
% ------------------------
% 计算 非对称 符号函数
% ------------------------
theta = linspace(0, 2*pi, 2000);   % 采样点
m = n-1;                           % 截断阶数

f_alpha = zeros(size(theta));
for k = 1:m
    ck = exp(-k^2 / (2*sigma^2));  % 高斯核系数
    f_alpha = f_alpha + ck * (exp(1i*k*theta) + alpha*exp(-1i*k*theta));
end
c0 = 1;  % k=0 时 c0 = exp(0) = 1
f_alpha = f_alpha + c0;

% 在特征值图上叠加非对称符号函数曲线
hold on;
plot(real(f_alpha), imag(f_alpha), 'r-', 'LineWidth', 1.5);
legend('Eigenvalues','Asymmetric symbol f_\alpha(e^{i\theta})','Location','best');

