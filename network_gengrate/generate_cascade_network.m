function A = generate_cascade_network(S, alpha)
    % S: 网络大小（节点数量）
    % alpha: 用于计算节点权重的参数

    % 初始化邻接矩阵为全零矩阵
    A = zeros(S);

    % 计算每个节点的权重
    weights = (1:S).^(-alpha);
    avg_weight = mean(weights);

    % 遍历所有可能的边对(i, j)，其中i < j
    for i = 1:S-1
        for j = i+1:S
            % 根据节点权重决定是否添加边
            if rand() < weights(i) / (S * avg_weight)
                A(j,i) = 1; % 添加从节点i到节点j的有向边
            end
        end
    end
    imagesc(A);
    colorbar
end