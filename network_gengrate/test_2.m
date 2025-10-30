clear;
%% 这个是不同网络结构下，特征值随竞争强度的变化
% 参数设置
S = 50;           % 物种数量
p = 0.3;          % ER 网络连接概率
k_values = 0.01:0.06:1.8;     % k 的取值范围
num_repetitions = 10;        % 重复次数

% 存储三种相互作用类型的平均最大特征值
avg_max_eig_comp = zeros(length(k_values), 1);  % 竞争
avg_max_eig_mut  = zeros(length(k_values), 1);  % 互惠
avg_max_eig_pred = zeros(length(k_values), 1);  % 捕食

for k_idx = 1:length(k_values)
    k = k_values(k_idx);
    
    % 临时存储每次重复的结果
    eig_comp_temp = zeros(num_repetitions, 1);
    eig_mut_temp  = zeros(num_repetitions, 1);
    eig_pred_temp = zeros(num_repetitions, 1);
    
    for rep = 1:num_repetitions
        %% 1. 生成 ER 网络结构（对称邻接矩阵）
        A = generate_ER_network(S, p);
        % 确保是对称的（无向网络）
        structure_ER = (A + A') > 0;  % 转为无向（如果原函数生成有向）
        structure_ER = double(structure_ER);

        %% 2. 生成 niche 空间参数
        mu = (rand(S, 1));           % 物种的生态位中心
        sigma = k * (rand(S, 1));    % 宽度参数，受 k 控制

        %% 3. 构建三种相互作用强度矩阵（基于生态位距离）

        % (1) 竞争（Competition）：对称，负-负
        strength_comp = zeros(S);
        for i = 1:S
            for j = 1:S
                if i ~= j  % 非对角
                    val = -exp(-(mu(j) - mu(i))^2 / (4 * sigma(i)^2));
                    strength_comp(i,j) = val;
                    strength_comp(j,i) = val;  % 对称
                end
            end
        end

        % (2) 互惠（Mutualism）：对称，正-正
        strength_mut = zeros(S);
        for i = 1:S
            for j = 1:S
                if i ~= j
                    val = exp(-(mu(j) - mu(i))^2 / (4 * sigma(i)^2));
                    strength_mut(i,j) = val;
                    strength_mut(j,i) = val;
                end
            end
        end

        % (3) 捕食（Predation）：非对称，i 捕食 j ⇒ (i,j) > 0, (j,i) < 0
        strength_pred = zeros(S);
        % 注意：这里我们随机指定方向，或基于索引定义谁捕食谁
        % 简单起见：我们让编号大的“倾向于”捕食编号小的（模拟食物链）
        % 实际也可随机分配方向
        for i = 1:S
            for j = 1:S
                if i ~= j   % 只在有连接时定义方向
                    overlap = exp(-(mu(j) - mu(i))^2 / (4 * sigma(i)^2));
                    if i > j
                        strength_pred(i,j) =  overlap;  % i 捕食 j
                        strength_pred(j,i) = -overlap;  % j 被 i 捕食
                    else
                        strength_pred(i,j) = -overlap;
                        strength_pred(j,i) =  overlap;
                    end
                end
            end
        end

        %% 4. 构建最终的 Jacobian 矩阵：结构 × 强度，并设置对角线为 -1
        matrix_comp = structure_ER .* strength_comp;
        matrix_mut  = structure_ER .* strength_mut;
        matrix_pred = structure_ER .* strength_pred;

        % 设置对角线为 -1（自抑制）
        matrix_comp(logical(eye(S))) = -1;
        matrix_mut(logical(eye(S)))  = -1;
        matrix_pred(logical(eye(S))) = -1;

        %% 5. 计算最大实特征值
        eig_comp_temp(rep) = max(real(eig(matrix_comp)));
        eig_mut_temp(rep)  = max(real(eig(matrix_mut)));
        eig_pred_temp(rep) = max(real(eig(matrix_pred)));
    end

    % 计算当前 k 下的平均最大特征值
    avg_max_eig_comp(k_idx) = mean(eig_comp_temp);
    avg_max_eig_mut(k_idx)  = mean(eig_mut_temp);
    avg_max_eig_pred(k_idx) = mean(eig_pred_temp);

    disp(['完成 k = ', num2str(k), ' 的循环']);
end

%% 绘图：三种相互作用类型对比
figure;
plot(k_values, avg_max_eig_comp, '-o', 'DisplayName', 'Competition');
hold on;
plot(k_values, avg_max_eig_mut,  '-s', 'DisplayName', 'Mutualism');
plot(k_values, avg_max_eig_pred, '-^', 'DisplayName', 'Predation');
xlabel('k 值（控制 niche 强度分布尺度）');
ylabel('平均最大特征值（实部）');
title('相同 ER 网络下，不同相互作用类型的最大特征值随 k 的变化');
legend('Location', 'best');
grid on;
hold off;