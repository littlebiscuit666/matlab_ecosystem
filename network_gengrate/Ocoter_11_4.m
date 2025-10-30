clear; clc;
n = 50;
A = randn(n); A = (A + A') / 2;

eta = 0.5;               % 更大的平滑参数
nv = 100;                % 更多随机向量
x = linspace(-10, 10, 300);

I = speye(n);
rho = zeros(size(x));

for k = 1:length(x)
    z = x(k) + 1i*eta;
    trace_est = 0;
    for t = 1:nv
        v = randn(n,1);
        y = (A - z*I) \ v;
        trace_est = trace_est + v' * y;
    end
    m_z = trace_est / (n * nv);
    rho(k) = imag(m_z) / pi;
end

figure;
plot(x, rho, 'LineWidth',1.3);
xlabel('x'); ylabel('\rho(x)');
title('Spectral density from Stieltjes transform (smoothed)');
