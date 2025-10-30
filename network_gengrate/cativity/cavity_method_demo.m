function cavity_method_demo()
    % 腔方法计算稀疏随机矩阵谱密度的演示代码
    % 包含两种情况：
    % 1. 树状对称矩阵
    % 2. 稀疏协方差矩阵
    
    fprintf('腔方法谱密度计算演示\n');
    fprintf('====================\n');
    
    % 选择计算类型
    calculation_type = 1; % 1: 树状对称矩阵, 2: 稀疏协方差矩阵
    
    switch calculation_type
        case 1
            tree_like_symmetric_matrices();
        case 2
            sparse_covariance_matrices();
    end
end

function tree_like_symmetric_matrices()
    % 树状对称矩阵的腔方法实现
    
    fprintf('\n=== 树状对称矩阵谱密度计算 ===\n');
    
    % 参数设置
    N = 1000;           % 矩阵大小
    c = 3;              % 平均连接度
    epsilon = 0.001;    % 小正数，用于数值稳定性
    max_iter = 1000;    % 最大迭代次数
    tol = 1e-8;         % 收敛容差
    
    % 生成稀疏对称随机矩阵（泊松图）
    fprintf('生成稀疏对称矩阵...\n');
    A = generate_sparse_symmetric_matrix(N, c, 'bimodal');
    
    % 设置要计算的lambda范围
    lambda_min = -3;
    lambda_max = 3;
    n_points = 100;
    lambda_values = linspace(lambda_min, lambda_max, n_points);
    
    % 计算谱密度
    fprintf('计算谱密度...\n');
    spectral_density = zeros(size(lambda_values));
    
    for i = 1:length(lambda_values)
        lambda = lambda_values(i);
        z = lambda - 1i * epsilon;
        
        % 使用腔方法计算该lambda点的谱密度
        rho_val = cavity_tree_like(A, z, max_iter, tol);
        spectral_density(i) = rho_val;
        
        if mod(i, 20) == 0
            fprintf('进度: %d/%d\n', i, length(lambda_values));
        end
    end
    
    % 绘制结果
    figure;
    plot(lambda_values, spectral_density, 'b-', 'LineWidth', 2);
    xlabel('\lambda');
    ylabel('\rho(\lambda)');
    title('树状对称矩阵的谱密度');
    grid on;
    
    % 与数值对角化比较（小矩阵用于验证）
    if N <= 1000
        fprintf('进行数值对角化验证...\n');
        eigenvalues = eig(A);
        [rho_num, lambda_num] = ksdensity(eigenvalues, lambda_values);
        
        hold on;
        plot(lambda_num, rho_num, 'r--', 'LineWidth', 1.5);
        legend('腔方法', '数值对角化');
    end
end

function rho = cavity_tree_like(A, z, max_iter, tol)
    % 树状对称矩阵的腔方法实现
    % 输入: A - 对称矩阵, z - 复参数, max_iter - 最大迭代次数, tol - 收敛容差
    % 输出: rho - 谱密度值
    
    N = size(A, 1);
    
    % 构建邻接表
    adj_list = cell(N, 1);
    for i = 1:N
        neighbors = find(A(i, :) ~= 0);
        adj_list{i} = neighbors(neighbors ~= i); % 排除对角线
    end
    
    % 初始化腔方差
    Delta_cavity = containers.Map(); % 使用字典存储 Delta_i^{(j)}
    
    % 为所有边初始化腔方差
    for i = 1:N
        for j = adj_list{i}
            key = sprintf('%d_%d', i, j);
            Delta_cavity(key) = 1 / z; % 初始猜测
        end
    end
    
    % 迭代腔方程
    for iter = 1:max_iter
        max_diff = 0;
        Delta_cavity_new = containers.Map();
        
        % 更新所有腔方差
        for i = 1:N
            for j = adj_list{i}
                % 计算求和项: sum_{l in ∂i\j} A_il^2 * Delta_l^{(i)}
                sum_term = 0;
                for l = adj_list{i}
                    if l ~= j
                        key_l = sprintf('%d_%d', l, i);
                        if isKey(Delta_cavity, key_l)
                            sum_term = sum_term + A(i, l)^2 * Delta_cavity(key_l);
                        end
                    end
                end
                
                % 更新腔方差
                key_ij = sprintf('%d_%d', i, j);
                if abs(z - sum_term) > 1e-12
                    Delta_cavity_new(key_ij) = 1 / (z - sum_term);
                else
                    Delta_cavity_new(key_ij) = 1e12; % 处理奇异情况
                end
                
                % 计算最大变化
                if isKey(Delta_cavity, key_ij)
                    diff = abs(Delta_cavity_new(key_ij) - Delta_cavity(key_ij));
                    max_diff = max(max_diff, diff);
                end
            end
        end
        
        % 更新腔方差
        Delta_cavity = Delta_cavity_new;
        
        % 检查收敛
        if max_diff < tol
            fprintf('腔方程在 %d 次迭代后收敛\n', iter);
            break;
        end
        
        if iter == max_iter
            fprintf('警告: 达到最大迭代次数 %d\n', max_iter);
        end
    end
    
    % 计算边际方差和谱密度
    sum_imag = 0;
    for i = 1:N
        % 计算 Delta_i
        sum_term = 0;
        for j = adj_list{i}
            key_ij = sprintf('%d_%d', j, i);
            if isKey(Delta_cavity, key_ij)
                sum_term = sum_term + A(i, j)^2 * Delta_cavity(key_ij);
            end
        end
        
        if abs(z - sum_term) > 1e-12
            Delta_i = 1 / (z - sum_term);
        else
            Delta_i = 1e12;
        end
        
        sum_imag = sum_imag + imag(Delta_i);
    end
    
    rho = (1 / (pi * N)) * sum_imag;
end

function sparse_covariance_matrices()
    % 稀疏协方差矩阵的腔方法实现
    
    fprintf('\n=== 稀疏协方差矩阵谱密度计算 ===\n');
    
    % 参数设置
    N = 1000;           % 变量数
    P = 300;            % 样本数
    d = 12;             % m节点的平均连接度
    alpha = P / N;      % 比例参数
    epsilon = 0.001;
    max_iter = 1000;
    tol = 1e-8;
    
    % 生成稀疏矩阵 ξ
    fprintf('生成稀疏矩阵 ξ...\n');
    xi = generate_sparse_xi_matrix(N, P, d, 'bimodal');
    
    % 计算协方差矩阵 A = (1/d) * ξ * ξ'
    A = (1/d) * (xi * xi');
    
    % 设置lambda范围
    lambda_min = 0;
    lambda_max = 3;
    n_points = 100;
    lambda_values = linspace(lambda_min, lambda_max, n_points);
    
    % 计算谱密度
    fprintf('计算谱密度...\n');
    spectral_density = zeros(size(lambda_values));
    
    for i = 1:length(lambda_values)
        lambda = lambda_values(i);
        z = lambda - 1i * epsilon;
        
        rho_val = cavity_covariance(xi, z, d, max_iter, tol);
        spectral_density(i) = rho_val;
        
        if mod(i, 20) == 0
            fprintf('进度: %d/%d\n', i, length(lambda_values));
        end
    end
    
    % 绘制结果
    figure;
    plot(lambda_values, spectral_density, 'b-', 'LineWidth', 2);
    xlabel('\lambda');
    ylabel('\rho(\lambda)');
    title('稀疏协方差矩阵的谱密度');
    grid on;
    
    % 数值验证
    if N <= 1000
        fprintf('进行数值对角化验证...\n');
        eigenvalues = eig(A);
        eigenvalues = eigenvalues(eigenvalues > 0); % 只取正特征值
        
        [rho_num, lambda_num] = ksdensity(eigenvalues, lambda_values);
        
        hold on;
        plot(lambda_num, rho_num, 'r--', 'LineWidth', 1.5);
        legend('腔方法', '数值对角化');
    end
end

function rho = cavity_covariance(xi, z, d, max_iter, tol)
    % 稀疏协方差矩阵的腔方法实现
    % 使用二分图方法
    
    [N, P] = size(xi);
    
    % 构建二分图的邻接表
    x_adj = cell(N, 1); % x节点的邻居（m节点）
    m_adj = cell(P, 1); % m节点的邻居（x节点）
    
    for i = 1:N
        x_adj{i} = find(xi(i, :) ~= 0);
    end
    
    for mu = 1:P
        m_adj{mu} = find(xi(:, mu) ~= 0)';
    end
    
    % 初始化腔方差
    Delta_cavity = containers.Map(); % Δ_i^(μ)
    Gamma_cavity = containers.Map(); % Γ_μ^(i)
    
    % 初始化所有腔方差
    for i = 1:N
        for mu = x_adj{i}
            key_Delta = sprintf('D_%d_%d', i, mu);
            Delta_cavity(key_Delta) = 1 / z;
        end
    end
    
    for mu = 1:P
        for i = m_adj{mu}
            key_Gamma = sprintf('G_%d_%d', mu, i);
            Gamma_cavity(key_Gamma) = 0.1; % 初始猜测
        end
    end
    
    % 迭代腔方程
    for iter = 1:max_iter
        max_diff = 0;
        
        % 更新 Γ_μ^(i)
        Gamma_cavity_new = containers.Map();
        for mu = 1:P
            for i = m_adj{mu}
                sum_term = 0;
                for l = m_adj{mu}
                    if l ~= i
                        key_Delta_l = sprintf('D_%d_%d', l, mu);
                        if isKey(Delta_cavity, key_Delta_l)
                            sum_term = sum_term + xi(l, mu)^2 * Delta_cavity(key_Delta_l);
                        end
                    end
                end
                
                key_Gamma = sprintf('G_%d_%d', mu, i);
                Gamma_cavity_new(key_Gamma) = (1/d) * sum_term;
                
                if isKey(Gamma_cavity, key_Gamma)
                    diff = abs(Gamma_cavity_new(key_Gamma) - Gamma_cavity(key_Gamma));
                    max_diff = max(max_diff, diff);
                end
            end
        end
        
        % 更新 Δ_i^(μ)
        Delta_cavity_new = containers.Map();
        for i = 1:N
            for mu = x_adj{i}
                sum_term = 0;
                for nu = x_adj{i}
                    if nu ~= mu
                        key_Gamma_nu = sprintf('G_%d_%d', nu, i);
                        if isKey(Gamma_cavity_new, key_Gamma_nu)
                            denominator = 1 - Gamma_cavity_new(key_Gamma_nu);
                            if abs(denominator) > 1e-12
                                sum_term = sum_term + xi(i, nu)^2 / denominator;
                            end
                        end
                    end
                end
                
                key_Delta = sprintf('D_%d_%d', i, mu);
                denominator = z - (1/d) * sum_term;
                if abs(denominator) > 1e-12
                    Delta_cavity_new(key_Delta) = 1 / denominator;
                else
                    Delta_cavity_new(key_Delta) = 1e12;
                end
                
                if isKey(Delta_cavity, key_Delta)
                    diff = abs(Delta_cavity_new(key_Delta) - Delta_cavity(key_Delta));
                    max_diff = max(max_diff, diff);
                end
            end
        end
        
        % 更新腔方差
        Delta_cavity = Delta_cavity_new;
        Gamma_cavity = Gamma_cavity_new;
        
        % 检查收敛
        if max_diff < tol
            fprintf('腔方程在 %d 次迭代后收敛\n', iter);
            break;
        end
    end
    
    % 计算边际方差和谱密度
    sum_imag = 0;
    for i = 1:N
        sum_term = 0;
        for mu = x_adj{i}
            key_Gamma = sprintf('G_%d_%d', mu, i);
            if isKey(Gamma_cavity, key_Gamma)
                denominator = 1 - Gamma_cavity(key_Gamma);
                if abs(denominator) > 1e-12
                    sum_term = sum_term + xi(i, mu)^2 / denominator;
                end
            end
        end
        
        denominator = z - (1/d) * sum_term;
        if abs(denominator) > 1e-12
            Delta_i = 1 / denominator;
        else
            Delta_i = 1e12;
        end
        
        sum_imag = sum_imag + imag(Delta_i);
    end
    
    rho = (1 / (pi * N)) * sum_imag;
end

function A = generate_sparse_symmetric_matrix(N, c, distribution)
    % 生成稀疏对称随机矩阵
    A = spalloc(N, N, round(c * N));
    
    for i = 1:N
        for j = i+1:N
            if rand() < c/N
                switch distribution
                    case 'bimodal'
                        A(i, j) = 2 * randi(2) - 3; % ±1
                    case 'gaussian'
                        A(i, j) = randn() / sqrt(c);
                end
                A(j, i) = A(i, j);
            end
        end
    end
end

function xi = generate_sparse_xi_matrix(N, P, d, distribution)
    % 生成稀疏矩阵 ξ
    xi = spalloc(N, P, round(d * P));
    
    for i = 1:N
        for mu = 1:P
            if rand() < d/N
                switch distribution
                    case 'bimodal'
                        xi(i, mu) = 2 * randi(2) - 3; % ±1
                    case 'gaussian'
                        xi(i, mu) = randn();
                end
            end
        end
    end
end


% 调用简单测试
