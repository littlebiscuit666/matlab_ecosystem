clear
% toeplitz矩阵
n = 50;
sigma = 4;
[T, lambda_max_T] = generate_toeplitz(n, sigma);
figure(4)
colorbar

% ER网络
S = n;
p = 0.3;
A = generate_ER_network(S,p);
col = sum(A,2);
degree_distribution(A);
 
% 两个网络结合
M = T.*A;

eig_M = eig(M);
fprintf('λ_max(T) = %.4f\n', max(real(eig_M)));

figure()
subplot(2,2,1)
imagesc(A)
colormap(white_to_red());
title("ER网络结构")

% subplot(1,3,2)
% imagesc(T);
% colormap(white_to_red());
% title("具有生态位重叠的群落矩阵")

subplot(2,2,2)
imagesc(M)
colormap(white_to_red());
title("具有ER网络结构的群落矩阵")


%% SF网络
N  = 50;   % 总节点数
m0 = 6;     % 初始网络大小
m  = 6;     % 每次新增连接数

[A_sf, deg] = generate_SF_network(N, m0, m);
subplot(2,2,3)
imagesc(A_sf)
colormap(white_to_red());
title("SF网络结构")


M_sf = A_sf.*T;

subplot(2,2,4)
imagesc(M_sf)
colormap(white_to_red)
title("具有SF网络结构的群落矩阵")








