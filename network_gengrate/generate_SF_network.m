function [A, deg] = generate_SF_network(N, m0, m)
    % 生成 BA 无标度网络
    % 输入：
    %   N   : 网络总节点数
    %   m0  : 初始完全连接网络的节点数（通常 m0 >= 2）
    %   m   : 每次新增节点连接的已有节点数（m <= m0）
    % 输出：
    %   A   : 邻接矩阵 (N x N)
    %   deg : 每个节点的度向量

    if m0 < 2 || m0 >= N
        error('m0 应满足 2 <= m0 < N');
    end
    if m < 1 || m > m0
        error('m 应满足 1 <= m <= m0');
    end

    % 初始化邻接矩阵（对称）
    A = zeros(N);

    % 创建初始完全连接网络（前 m0 个节点全连接）
    A(1:m0, 1:m0) = 1;
    A = A - diag(diag(A));  % 去除自环

    % 记录每个节点的当前度
    deg = sum(A, 2);

    % 从第 m0+1 个节点开始，逐个添加节点
    for i = m0+1:N
        % 获取当前已有节点的索引（1 到 i-1）
        existing_nodes = 1:i-1;
        current_deg = deg(existing_nodes);

        % 计算连接概率（与度成正比）
        prob = current_deg / sum(current_deg);

        % 随机选择 m 个不同的节点进行连接（按概率抽样）
        selected = randsample(existing_nodes, m, true, prob);
        % 注意：randsample 允许重复，但实际网络中通常不允许重复边
        % 所以我们用循环避免重复选择
        selected = unique(selected);  % 去重
        while length(selected) < m
            % 补足不足的连接数
            remaining = m - length(selected);
            new_choices = randsample(existing_nodes, remaining, true, prob);
            selected = unique([selected, new_choices]);
        end
        % 如果仍不足，说明 m 太大，但理论上 m <= 当前节点数，应能连接
        % 保险起见，随机补全（虽然概率极小）
        if length(selected) < m
            candidates = setdiff(existing_nodes, selected);
            additional = randsample(candidates, m - length(selected));
            selected = [selected, additional];
        end

        % 添加边（无向图）
        A(i, selected) = 1;
        A(selected, i) = 1;
        
        % 更新度向量
        deg(i) = m;
        deg(selected) = deg(selected) + 1;
    end

    % 确保矩阵对称（数值误差处理）
    A = round((A + A') / 2);
    A = A - diag(diag(A));  % 去除自环
end