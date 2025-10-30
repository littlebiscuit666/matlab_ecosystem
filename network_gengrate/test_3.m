%% 嵌套
clear
S = 60;
mu = linspace(1, 10, S)';           % 物种沿生态位轴有序排列
sigma = linspace(0.5, 6, S)';       % 前面物种特化，后面泛化 → 形成嵌套

matrix_nested = zeros(S);

for i = 1:S
    for j = 1:S
%         matrix_nested(i,j) = exp(-(mu(j) - mu(i))^2 / (4 * sigma(i)^2));
matrix_nested(i,j) = sqrt((2*sigma(i)^2)/(sigma(i)^2+sigma(j)^2))...
    *exp(-(mu(i)-mu(j))^2/(2*(sigma(i)^2+sigma(j)^2)));
    end
end

% 可视化
figure;
imagesc(matrix_nested);
colormap(white_to_red_exp())
title('嵌套性相互作用矩阵');
colorbar;
axis equal tight;

%% 模块化
clear;
S = 60;

% 物种沿生态位轴有序排列
mu = linspace(1, 10, S)';

% 分组设置
num_groups = 4;
group_size = S / num_groups;  % 每组 15 个物种

% 每组的 sigma 范围（起始和结束值相近）
% 例如：每组都在 2.0 ~ 3.5 之间线性递增
sigma_min = [2.0, 4.1, 6.9, 8.2];  % 起始值相近
sigma_max = [3.5, 5.4, 7.6, 9.3];  % 结束值相近

sigma = zeros(S, 1);

for k = 1:num_groups
    start_idx = (k-1) * group_size + 1;
    end_idx = k * group_size;
    
    % 在每组内生成均匀递增的 sigma
    sigma_group = linspace(sigma_min(k), sigma_max(k), group_size)';
    
    sigma(start_idx:end_idx) = sigma_group;
end

% 构建群落相互作用矩阵
matrix_nested = zeros(S);

for i = 1:S
    for j = 1:S
        matrix_nested(i,j) = sqrt((2 * sigma(i)^2) / (sigma(i)^2 + sigma(j)^2)) * ...
            exp(-(mu(i) - mu(j))^2 / (2 * (sigma(i)^2 + sigma(j)^2)));
    end
end

% 可视化 sigma 分布
figure('Position', [100, 500, 800, 300]);

% 左图：sigma 分布
subplot(1,2,1);
plot(1:S, sigma, 'o-');
xlabel('Species Index');
ylabel('\sigma (Niche Width)');
title('Sigma Values: 4 Groups with Similar Range and Within-Group Increase');
grid on;
xlim([1, S]);
ylim([min(sigma_min)-0.2, max(sigma_max)+0.2]);

% 右图：相互作用矩阵
subplot(1,2,2);
imagesc(matrix_nested);
colorbar;
title('Interaction Matrix with Similar Sigma Ranges Across Groups');
xlabel('Species Index');
ylabel('Species Index');
colormap(gray);
axis equal tight;
% 可视化
figure;
imagesc(matrix_nested);
title('模块化相互作用矩阵');
colormap(white_to_red_exp());
axis equal tight;

%% 嵌套和模块化同时加入
S = 60;
num_modules = 3;
group_size = 20;

mu = zeros(S,1);
sigma = zeros(S,1);

module_centers = [3, 6, 9];

for i = 1:num_modules
    idx = ((i-1)*group_size + 1):(i*group_size);
    mu(idx) = module_centers(i) + 0.5*rand(group_size,1);
    
    % 每个模块内部：部分泛化，部分特化
    sigma(idx) = [1.0*ones(10,1); 4.0*ones(10,1)];  % 前10个特化，后10个泛化
end

matrix_hybrid = zeros(S);

for i = 1:S
    for j = 1:S
        matrix_hybrid(i,j) = exp(-(mu(j) - mu(i))^2 / (4 * sigma(i)^2));
    end
end

% 稀疏化：弱连接设为0
threshold = 0.1;
matrix_hybrid(matrix_hybrid < threshold) = 0;

% 可视化
figure;
imagesc(matrix_hybrid);
title('嵌套 + 模块化 混合结构');
colorbar;
axis equal tight;
