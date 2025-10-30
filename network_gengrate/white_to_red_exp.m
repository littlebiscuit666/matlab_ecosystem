function cmap = white_to_red_exp()
    n = 256;
    
    % 生成指数增长的基变量
    x = linspace(0, 5, n);        % 线性空间
    v_exp = exp(x);               % 指数增长
    v_norm = (v_exp - 1) / (exp(5) - 1);  % 手动归一化到 [0,1]

    % 非线性控制参数（可选增强）
    alpha = 1.5;
    t = v_norm.^alpha;  % 进一步调整曲线

    % 构造颜色映射矩阵：R=1, G/B 从 1 降到 0.7
    red   = ones(n, 1);           % 红色通道保持为 1
    green = 1 - 0.7 * t;          % 从 1 降到 0.7
    blue  = 1 - 0.7 * t;

    % 确保都是列向量（防止 horzcat 错误）
    green = green(:);
    blue  = blue(:);

    cmap = [red, green, blue];    % 水平拼接为 n×3 的 colormap
end