%% 丰度的上下界
clc, clear

n = 50;
sigma = 4;  % 固定Toeplitz矩阵的sigma
k = 0:n-1;

% 定义4个不同的sigma_x值
sigma_x_values = [0, 1, 2, 3];
colors = ['r', 'g', 'b', 'm']; % 不同颜色
markers = ['o', 's', '^', 'd']; % 不同标记

% 生成固定的Toeplitz矩阵K
first_row = exp(-(k.^2)/(4*sigma^2));
K = toeplitz(first_row);     % diag(K) = 1

figure
hold on

% 存储每个sigma_x的最大特征值实部
max_real_eigenvalues = zeros(1, length(sigma_x_values));

for i = 1:length(sigma_x_values)
    sigma_x = sigma_x_values(i);
    
    % 生成对角矩阵X（每次重新生成随机性）
    X = zeros(n,n);
    for j = 1:n
        X(j,j) = 1 + sigma_x * randn();
    end
    
    % 计算M矩阵及其特征值
    M = X*K;
    eigenvalues = eig(M);
    real_parts = real(eigenvalues);
    imag_parts = imag(eigenvalues);
    
    % 找到最大特征值实部
    max_real = max(real_parts);
    max_real_eigenvalues(i) = max_real;
    
    % 绘制特征值分布
    plot(real_parts, imag_parts, [colors(i) markers(i)], ...
         'MarkerSize', 6, 'LineWidth', 1.5, ...
         'DisplayName', ['\sigma_x = ' num2str(sigma_x)]);
    
    % 标记最大特征值实部点
    max_idx = find(real_parts == max_real, 1);
    plot(max_real, imag_parts(max_idx), [colors(i) markers(i)], ...
         'MarkerSize', 10, 'LineWidth', 2, ...
         'HandleVisibility', 'off');
end

% 为每个sigma_x画垂直于x轴的虚线
for i = 1:length(sigma_x_values)
    x_line = max_real_eigenvalues(i);
    y_limits = ylim;
    plot([x_line, x_line], y_limits, '--', 'Color', colors(i), ...
         'LineWidth', 1, 'HandleVisibility', 'off');
    
    % 添加文本标注
    text(x_line, y_limits(2) - 0.05*diff(y_limits), ...
         sprintf('max Re(λ)=%.3f', x_line), ...
         'Color', colors(i), 'FontSize', 10, ...
         'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'top');
end

xlabel('实部 (Re(\lambda))', 'FontSize', 12);
ylabel('虚部 (Im(\lambda))', 'FontSize', 12);
title(['不同\sigma_x值下M矩阵特征值分布 (固定\sigma=' num2str(sigma) ')'], 'FontSize', 14);
legend('show', 'Location', 'best');
grid on;
hold off;