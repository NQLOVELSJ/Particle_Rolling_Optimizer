function f = rastrigin(x)
    % Rastrigin函数，全局最小值 f(0,...,0) = 0
    f = sum(x.^2 - 10*cos(2*pi*x) + 10);
end