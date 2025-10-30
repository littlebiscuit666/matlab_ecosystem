%% 参数设置
clear; clc;

n = 50;                 % 物种数量
sigma = 10;             % Toeplitz 高斯核参数
s = 10*ones(n,1);       % 自限制强度
dt = 0.01;              % 欧拉法时间步长

T1 = 2;                 % 阶段1: 保持不变
T2 = 1;                 % 阶段2: d=6
T3 = 3;                 % 阶段3: d=2
steps1 = T1/dt;
steps2 = T2/dt;
steps3 = T3/dt;
steps_total = steps1 + steps2 + steps3;

% 初始丰度 (全1)
x = ones(n,1);

% 存储轨迹
X = zeros(n, steps_total+1);
X(:,1) = x;

%% 阶段 1: 保持全1 (2秒)
for k = 1:steps1
    X(:,k+1) = x;   % 保持不变
end

%% 阶段 2: 加扰动 + d=6 (1秒)
x = x + (-0.3 + (0.6).*rand(n,1));   % 加扰动

d = 2.6;
a = d^2/(4*sigma^2);
c = exp(-a*((0:n-1).^2));
A = toeplitz(c);
A = A - diag(diag(A));  % 去掉对角
r = s - sum(A,2);

for k = steps1+1:steps1+steps2
    f = zeros(n,1);
    for i = 1:n
        interaction = sum(A(i,:).*x') - A(i,i)*x(i);
        f(i) = x(i) * ( r(i) - s(i)*x(i) + interaction );
    end
    x = x + dt*f;
    x(x<0) = 0;
    X(:,k+1) = x;
end

%% 阶段 3: d=3 (3秒)
d = 2;
sigma = 2;
a = d^2/(4*sigma^2);
c = exp(-a*((0:n-1).^2));
A = toeplitz(c);
A = A - diag(diag(A));
r = s - sum(A,2);

for k = steps1+steps2+1:steps_total
    f = zeros(n,1);
    for i = 1:n
        interaction = sum(A(i,:).*x') - A(i,i)*x(i);
        f(i) = x(i) * ( r(i) - s(i)*x(i) + interaction );
    end
    x = x + dt*f;
    x(x<0) = 0;
    X(:,k+1) = x;
end

%% 时间向量
time = (0:steps_total)*dt;

%% 画图
figure;
plot(time, X');
xlabel('时间 t');
ylabel('丰度 x_i(t)');
title('群落状态随时间变化: 全1(2s) → sigma=10(1s) → sigma=2(3s)');
grid on;
xline(T1,'--r','扰动,d=6');
xline(T1+T2,'--r','间隔变小,d=2');

%% 
d = 6;
theory_stage1_lambda = -s(1) + 2 * sigma * sqrt(pi) / d;
d = 2;
theory_stage2_lambda = -s(1) + 2 * sigma * sqrt(pi) / d;