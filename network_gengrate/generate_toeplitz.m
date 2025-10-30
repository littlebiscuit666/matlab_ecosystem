function [T, lambda_max_T] = generate_toeplitz(n, sigma)
% 生成 Toeplitz 高斯核矩阵，并返回其最大特征值
% 输入: n     - 矩阵维度
%      sigma - 高斯核参数
% 输出: T             - Toeplitz 矩阵
%      lambda_max_T   - 最大特征值

    % 构建 Toeplitz 第一列
    k = 0:(n-1);
    first_col = exp(- (k.^2) / (2 * sigma^2));

    % Toeplitz 矩阵
    T = toeplitz(first_col);

    % 最大特征值
    eigs_T = eig(T);
    lambda_max_T = max(real(eigs_T));

    % 显示结果
    fprintf('Toeplitz 矩阵大小: %dx%d, sigma=%.2f\n', n, n, sigma);
    fprintf('λ_max(T) = %.4f\n', lambda_max_T);
end
