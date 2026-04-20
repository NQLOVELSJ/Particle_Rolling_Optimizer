function f = complex_benchmark(x, variant)
% COMPLEX_BENCHMARK - 用于检验全局优化算法的高难度复合测试函数
%
% 输入：
%   x       - N维列向量或矩阵（每行一个点）
%   variant - 可选，指定函数变体（1~4），默认1
%
% 输出：
%   f       - 函数值（标量或列向量）
%
% 特征：
%   - 大量局部极小值（正弦扰动）
%   - 全局最优位于狭长深谷（Rosenbrock成分）
%   - 边界区域存在欺骗性深谷（偏移Ackley成分）
%   - 整体非凸、不可分、条件数差
%   - 支持任意维度 N ≥ 2

    if nargin < 2
        variant = 1;
    end

    % 确保x是列向量或矩阵（每列为一个变量维度）
    if isvector(x)
        x = x(:)';
    end
    [nRows, N] = size(x);
    f = zeros(nRows, 1);

    % 根据变体选择不同的参数组合
    switch variant
        case 1
            % 变体1：标准难度
            w1 = 1.0;   w2 = 0.5;   w3 = 0.3;   w4 = 0.2;
            shift = zeros(1, N);
            rotate = false;
        case 2
            % 变体2：高维旋转（增加不可分性）
            w1 = 1.0;   w2 = 0.5;   w3 = 0.3;   w4 = 0.2;
            shift = zeros(1, N);
            rotate = true;
        case 3
            % 变体3：全局最优偏移至非零点
            w1 = 1.0;   w2 = 0.5;   w3 = 0.3;   w4 = 0.2;
            shift = 2.5 * ones(1, N);
            rotate = true;
        case 4
            % 变体4：极端多峰 + 深谷欺骗
            w1 = 1.5;   w2 = 0.8;   w3 = 0.6;   w4 = 0.4;
            shift = 1.0 * ones(1, N);
            rotate = true;
        otherwise
            error('variant 必须为 1,2,3,4');
    end

    % 生成随机旋转矩阵（固定种子以保证可复现）
    if rotate && N > 1
        rng(2025, 'twister');  % 固定随机种子
        [Q, ~] = qr(randn(N));
        rng('shuffle');
    else
        Q = eye(N);
    end

    % 对每个点计算函数值
    for i = 1:nRows
        xi = x(i, :);
        
        % 应用偏移和旋转
        xi_shifted = xi - shift;
        y = xi_shifted * Q;   % 旋转后的坐标

        % ---- 成分1：Rastrigin-like 多峰扰动（大量局部极小） ----
        f1 = sum(y.^2 - 10 * cos(2 * pi * y) + 10);

        % ---- 成分2：Rosenbrock-like 狭长山谷（难以定位全局最优） ----
        if N >= 2
            f2 = sum(100 * (y(2:end) - y(1:end-1).^2).^2 + (1 - y(1:end-1)).^2);
        else
            f2 = 0;
        end

        % ---- 成分3：偏移的Ackley函数（边界欺骗性深谷） ----
        % 在距离原点较远处制造一个较深的局部极小
        ackley_shift = 3.0;   % 偏移量
        z = y - ackley_shift;
        term1 = -20 * exp(-0.2 * sqrt(mean(z.^2)));
        term2 = -exp(mean(cos(2 * pi * z)));
        f3 = 20 + exp(1) + term1 + term2;

        % ---- 成分4：Griewank-like 乘积扰动（高维相关性） ----
        sum_sq = sum(y.^2);
        prod_cos = prod(cos(y ./ sqrt(1:N)));
        f4 = 1 + sum_sq / 4000 - prod_cos;

        % ---- 加权组合 ----
        f(i) = w1 * f1 + w2 * f2 + w3 * f3 + w4 * f4;
    end

    % 当输入为列向量时，返回标量
    if nRows == 1
        f = f(1);
    end
end