function degree_distribution(A)
% 假设邻接矩阵是 A，大小为 n x n
% A 应该是对称的(无向图)，且没有自环（对角线上为0）

% 1. 计算每个节点的度
degree = sum(A, 2);   % 行求和，得到每个节点的度 (n x 1 向量)

% 2. 统计度的分布
max_degree = max(degree);
[counts, edges] = histcounts(degree, 'BinMethod', 'integers'); 
counts = counts / sum(counts);

% 3. 画柱状图
figure;
bar(edges(1:end-1), counts, 'FaceColor',[0.2 0.6 0.8]);
xlabel('Degree');
ylabel('Number of nodes');
title('Degree distribution');
grid on;
