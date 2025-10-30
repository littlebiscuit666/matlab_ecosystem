function A = generate_q_modal_network(S, q, mean_k, variance)
    % 初始化邻接矩阵
    A = zeros(S);

    % 计算每个度类别的基础节点数量和额外需要分配的节点数量
    nodes_per_degree = floor(S / q);
    extra_nodes = mod(S, q); % 剩余的节点数量

    degrees = linspace(mean_k - sqrt(variance), mean_k + sqrt(variance), q); % 度分布在平均值周围均匀分布

    % 创建一个包含所有节点及其预设度的列表
    node_degrees = [];
    for i = 1:q
        if i <= extra_nodes
            % 给前extra_nodes个度类别各多分配一个节点
            node_degrees = [node_degrees; repmat(degrees(i), nodes_per_degree + 1, 1)];
        else
            node_degrees = [node_degrees; repmat(degrees(i), nodes_per_degree, 1)];
        end
    end

    % 随机打乱节点顺序以避免模式
    node_degrees = node_degrees(randperm(S));

    % 边计数器
    edge_count = 0;

    while edge_count < S * mean_k / 2
        % 随机选择两个不同的节点
        i = randi(S);
        j = randi(S);
        while i == j || A(i, j) == 1
            j = randi(S);
        end

        % 检查添加边是否满足度的要求
        if node_degrees(i) > sum(A(i, :)) && node_degrees(j) > sum(A(:, j))
            A(i, j) = 1;
            A(j, i) = 1; % 因为是无向图
            edge_count = edge_count + 1;
        end
    end
    imagesc(A);
    colorbar;
end