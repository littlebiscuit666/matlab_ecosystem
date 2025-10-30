clear
%% q模态网络
S = 50;
q = 5;
mean_k = 16;
variance = 9; 
% 通过q可以计算得到一个var的最小值，var必须大于这个才能生成网络
A = generate_q_modal_network(S, q, mean_k, variance);
degree_distribution(A)

%% ER网络
clear
S = 100;
p = 0.3;
A = generate_ER_network(S,p);
col = sum(A,2);
degree_distribution(A)

%% scale_free网络
clear
% 示例：生成一个 100 个节点的 BA 网络
N  = 100;   % 总节点数
m0 = 6;     % 初始网络大小
m  = 4;     % 每次新增连接数

[A, deg] = generate_SF_network(N, m0, m);
imagesc(A)
colorbar
degree_distribution(A)

%% cascade网络
clear
S = 50;
alpha = 0.3;
A = generate_cascade_network(S, alpha);
imagesc(A)
degree_distribution(A)
colorbar
