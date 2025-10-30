function cmap = white_to_red()
    n = 256;  % 颜色等级数

    % 创建一个从 1 到 100 的对数空间，并归一化到 [0,1]
    v_log = logspace(0, 2, n);  % 生成从 10^0 到 10^2 的值
    v_norm = (v_log - min(v_log)) ./ (max(v_log) - min(v_log));  % 归一化到 [0,1]

    % 使用非线性变换来调整颜色变化的速度
    alpha = 0.2;  % 控制曲线陡峭程度
    t = v_norm.^alpha;  % 对数型非线性变换

    % 确保 't' 是一个列向量
    if size(t, 2) > 1
        t = t';  % 如果 't' 不是列向量，则转置它
    end
    k = 0.7;

    % 构造 RGB：R=1（始终红色），G/B = 1 - 0.3*t
    cmap = [ones(n,1), (1 - k*t), (1 - k*t)];
end