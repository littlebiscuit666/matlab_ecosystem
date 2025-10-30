function A = generate_ER_network(S, p)
    % S: 网络大小（节点数量）
    % p: 连接概率

    % 初始化邻接矩阵为全零矩阵
    A = zeros(S);

    % 对于每个可能的边对(i, j)，决定是否添加边
    for i = 1:S-1
        for j = i+1:S
            % 生成一个0到1之间的随机数
            if rand() < p
                % 如果随机数小于p，则在节点i和j之间添加一条边
                A(i,j) = 1;
                A(j,i) = 1; % 因为是无向图，所以A是对称的
            end
        end
    end
    imagesc(A);
    colorbar
end