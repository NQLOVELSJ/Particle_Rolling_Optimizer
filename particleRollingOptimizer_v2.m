function [bestX, bestFval, allLocalMinima, history] = particleRollingOptimizer_v2(fun, lb, ub, ...
    numParticles, options)
% PARTICLE ROLLING OPTIMIZER V2 - 改进版粒子滚落全局优化算法
%
% 输入参数：
%   fun         - 目标函数句柄，格式：f = fun(x)，x为N维列向量
%   lb          - 变量下界，N维向量
%   ub          - 变量上界，N维向量
%   numParticles- 初始粒子数量
%   options     - 可选参数结构体（字段说明见下文）
%
% 输出参数：
%   bestX       - 全局最优解坐标
%   bestFval    - 全局最优函数值
%   allLocalMinima - 发现的局部极小值结构体数组
%   history     - 优化过程记录

%% ===== 参数解析与默认值 =====
if nargin < 5, options = struct(); end

% 维度
N = length(lb);
lb = lb(:)';
ub = ub(:)';

% 默认参数值
defaultOpt = struct(...
    'Method', 'gradient', ...          % 'gradient' 或 'derivative-free'
    'ClusterEpsilon', 1e-3 * norm(ub-lb), ... % 聚类半径（相对尺度）
    'MinPts', 3, ...
    'MaxIter', 3, ...                  % 动态跳跃的最大轮数
    'JumpLength', 0.5, ...             % 跳跃扰动系数（相对范围）
    'UseAdaptiveEpsilon', true, ...    % 是否自适应调整聚类半径
    'Display', 'iter', ...             % 'off', 'iter', 'final'
    'UseParallel', false, ...          % 是否使用并行计算（需要Parallel Toolbox）
    'NumWorkers', 'auto', ...
    'LocalOptimOptions', []);          % 局部优化器参数（留空则使用默认）

% 合并用户选项
optFields = fieldnames(defaultOpt);
for i = 1:length(optFields)
    if ~isfield(options, optFields{i})
        options.(optFields{i}) = defaultOpt.(optFields{i});
    end
end

% 显示设置
if strcmp(options.Display, 'iter') || strcmp(options.Display, 'final')
    fprintf('======= 粒子滚落优化算法 V2 (改进版) =======\n');
    fprintf('维度 N = %d, 初始粒子数 M = %d\n', N, numParticles);
    fprintf('方法: %s, 最大跳跃轮数: %d\n', options.Method, options.MaxIter);
end

%% ===== 初始化记录 =====
history.initialPoints = [];
history.localSearchCalls = 0;
history.functionEvaluations = 0;
history.clusterEvolution = {}; % 记录每轮发现的谷底数量

%% ===== 步骤1：均匀洒粒子（高维适应性采样）=====
if strcmp(options.Display, 'iter')
    fprintf('\n[步骤1] 生成初始粒子...\n');
end

% 尝试使用拉丁超立方采样（LHS），它在高维下比Sobol更稳定
try
    initialPoints = lhsdesign(numParticles, N, 'criterion', 'maximin', 'iterations', 5);
    initialPoints = lb + initialPoints .* (ub - lb);
    if strcmp(options.Display, 'iter')
        fprintf('  ✓ 使用拉丁超立方采样 (LHS) 生成初始点\n');
    end
catch
    % 回退到均匀随机
    initialPoints = lb + rand(numParticles, N) .* (ub - lb);
    if strcmp(options.Display, 'iter')
        fprintf('  ! LHS不可用，使用均匀随机采样\n');
    end
end
history.initialPoints = initialPoints;

%% ===== 准备局部优化器配置 =====
% 根据所选方法配置局部搜索器
switch lower(options.Method)
    case 'gradient'
        % 基于梯度的优化器 (fmincon SQP)
        if isempty(options.LocalOptimOptions)
            localOpts = optimoptions('fmincon', ...
                'Algorithm', 'sqp', ...
                'Display', 'off', ...
                'MaxIterations', 800, ...
                'OptimalityTolerance', 1e-7, ...
                'StepTolerance', 1e-10);
        else
            localOpts = options.LocalOptimOptions;
        end
        localSolver = @(x0) fmincon_wrapper(fun, x0, lb, ub, localOpts);
        
    case 'derivative-free'
        % 无梯度优化器 (patternsearch 或 fminsearch)
        if isempty(options.LocalOptimOptions)
            localOpts = optimoptions('patternsearch', ...
                'Display', 'off', ...
                'MaxIterations', 1000, ...
                'MeshTolerance', 1e-6, ...
                'StepTolerance', 1e-6);
        else
            localOpts = options.LocalOptimOptions;
        end
        localSolver = @(x0) patternsearch_wrapper(fun, x0, lb, ub, localOpts);
        
    otherwise
        error('未知方法: %s，请选择 "gradient" 或 "derivative-free"', options.Method);
end

%% ===== 动态跳跃主循环（Basin Hopping 风格）=====
% 存储所有探索到的局部极小值（历史最佳）
allFoundMinima.x = [];
allFoundMinima.fval = [];
allFoundMinima.count = [];

currentPoints = initialPoints;
round = 0;

while round < options.MaxIter
    round = round + 1;
    
    if strcmp(options.Display, 'iter')
        fprintf('\n[轮次 %d/%d] 执行粒子滚落...\n', round, options.MaxIter);
    end
    
    %% 步骤2：自由滚落（局部优化）
    numCurrent = size(currentPoints, 1);
    rollResults = zeros(numCurrent, N);
    rollFvals = zeros(numCurrent, 1);
    exitFlags = zeros(numCurrent, 1);
    

if options.UseParallel
    % 获取可用工作进程数
    if isfield(options, 'NumWorkers')
        numWorkers = get_available_workers(options.NumWorkers);
    else
        numWorkers = get_available_workers('auto');
    end
    
    hasParallel = license('test', 'Distrib_Computing_Toolbox');
    
    if hasParallel
        pool = gcp('nocreate');
        if isempty(pool)
            try
                parpool('local', numWorkers);
            catch
                parpool;
            end
            pool = gcp;
        end
        actualWorkers = pool.NumWorkers;
        if strcmp(options.Display, 'iter')
            fprintf('  并行计算已启用，使用 %d 个工作进程\n', actualWorkers);
        end
        
        % 并行执行局部搜索（注意变量名改为 numCurrent）
        parfor i = 1:numCurrent
            [xOpt, fOpt, exitflag] = localSolver(currentPoints(i, :)');
            rollResults(i, :) = xOpt';
            rollFvals(i) = fOpt;
            exitFlags(i) = exitflag;
        end
    else
        if strcmp(options.Display, 'iter')
            fprintf('  ! 未检测到 Parallel Computing Toolbox，回退到串行执行\n');
        end
        options.UseParallel = false;  % 回退标志
    end
end

% 如果未启用并行或回退，执行串行循环
if ~options.UseParallel
    for i = 1:numCurrent
        [xOpt, fOpt, exitflag] = localSolver(currentPoints(i, :)');
        rollResults(i, :) = xOpt';
        rollFvals(i) = fOpt;
        exitFlags(i) = exitflag;
        
        if strcmp(options.Display, 'iter') && mod(i, max(1, floor(numCurrent/5))) == 0
            fprintf('  进度: %d/%d\n', i, numCurrent);
        end
    end
end
% 筛选成功收敛的点
validIdx = exitFlags > 0;
validRes = rollResults(validIdx, :);
validFvals = rollFvals(validIdx);

if isempty(validRes)
    warning('本轮无粒子成功收敛，终止跳跃');
    break;
end    
    %% 步骤3：自适应聚类去重
    % 根据当前轮次自适应调整聚类半径（高维下放宽阈值）
    if options.UseAdaptiveEpsilon
        % 计算数据范围
        dataRange = max(validRes) - min(validRes);
        dataRange(dataRange < 1e-6) = 1;
        adaptiveEps = options.ClusterEpsilon * sqrt(N) * mean(dataRange);
    else
        adaptiveEps = options.ClusterEpsilon;
    end
    
    % 执行DBSCAN聚类
    try
        clusterIndices = dbscan(validRes, adaptiveEps, options.MinPts);
    catch
        % 如果DBSCAN不可用，回退到基于距离阈值的简单聚类
        clusterIndices = simple_cluster(validRes, adaptiveEps);
    end
    
    uniqueClusters = unique(clusterIndices);
    uniqueClusters(uniqueClusters == -1) = [];
    numClusters = length(uniqueClusters);
    
    if strcmp(options.Display, 'iter')
        fprintf('  发现 %d 个不同谷底 (eps=%.2e)\n', numClusters, adaptiveEps);
    end
    history.clusterEvolution{round} = numClusters;
    
    %% 步骤4：提取各谷底最优值并更新全局记录
    roundMinima.x = [];
    roundMinima.fval = [];
    
    for c = 1:numClusters
        clusterId = uniqueClusters(c);
        clusterMembers = validRes(clusterIndices == clusterId, :);
        clusterFvals = validFvals(clusterIndices == clusterId);
        
        % 取聚类内函数值最小的点
        [minFval, idx] = min(clusterFvals);
        repX = clusterMembers(idx, :);
        
        % 存入本轮记录
        roundMinima.x = [roundMinima.x; repX];
        roundMinima.fval = [roundMinima.fval; minFval];
        
        % 更新全局记录（合并不同轮次发现的相同谷底）
        [allFoundMinima, isNew] = add_to_global_minima(allFoundMinima, repX, minFval, adaptiveEps);
    end
    
    %% 步骤5：动态跳跃生成下一轮起点
    if round < options.MaxIter
        % 策略：从当前发现的谷底中，选择部分进行小范围随机扰动
        % 这模拟了 Basin Hopping 的 "跳跃" 机制
        
        % 决定每个谷底生成多少个跳跃点（启发式）
        numJumpsPerBasin = max(1, ceil(numParticles / max(1, size(roundMinima.x, 1)) / 2));
        jumpPoints = [];
        
        for i = 1:size(roundMinima.x, 1)
            baseX = roundMinima.x(i, :);
            % 扰动强度随轮次衰减（模拟退火风格）
            jumpScale = options.JumpLength * exp(-0.5 * round) * (ub - lb);
            
            % 生成跳跃点（高斯扰动）
            jumps = baseX + jumpScale .* randn(numJumpsPerBasin, N);
            % 边界反射
            jumps = max(lb, min(ub, jumps));
            jumpPoints = [jumpPoints; jumps];
        end
        
        % 混合一部分全新随机点，保持探索性
        numNewRandom = max(5, ceil(0.1 * numParticles));
        newRandom = lb + rand(numNewRandom, N) .* (ub - lb);
        
        currentPoints = [jumpPoints; newRandom];
        
        if strcmp(options.Display, 'iter')
            fprintf('  生成 %d 个跳跃点 + %d 个新随机点作为下一轮起点\n', ...
                size(jumpPoints,1), numNewRandom);
        end
    end
end

%% ===== 汇总最终结果 =====
if isempty(allFoundMinima.x)
    error('算法未能找到任何有效局部极小值');
end

% 找出全局最优
[bestFval, bestIdx] = min(allFoundMinima.fval);
bestX = allFoundMinima.x(bestIdx, :)';

% 构建输出结构体
allLocalMinima = struct('x', {}, 'fval', {}, 'count', {});
for i = 1:length(allFoundMinima.fval)
    allLocalMinima(i).x = allFoundMinima.x(i, :)';
    allLocalMinima(i).fval = allFoundMinima.fval(i);
    allLocalMinima(i).count = allFoundMinima.count(i);
end

if strcmp(options.Display, 'iter') || strcmp(options.Display, 'final')
    fprintf('\n======= 优化完成 =======\n');
    fprintf('全局最优值: %.8e\n', bestFval);
    fprintf('发现的局部极小值总数: %d\n', length(allFoundMinima.fval));
    fprintf('总局部搜索次数: %d\n', history.localSearchCalls);
    fprintf('总函数评估次数(估): %d\n', history.functionEvaluations);
end

end

%% ===== 局部优化器包装函数 =====

function [xOpt, fOpt, exitflag] = fmincon_wrapper(fun, x0, lb, ub, opts)
    try
        [xOpt, fOpt, exitflag] = fmincon(fun, x0, [], [], [], [], lb, ub, [], opts);
    catch
        xOpt = x0;
        fOpt = fun(x0);
        exitflag = -1;
    end
end

function [xOpt, fOpt, exitflag] = patternsearch_wrapper(fun, x0, lb, ub, opts)
    try
        [xOpt, fOpt, exitflag] = patternsearch(fun, x0, [], [], [], [], lb, ub, [], opts);
    catch
        xOpt = x0;
        fOpt = fun(x0);
        exitflag = -1;
    end
end

%% ===== 辅助函数：简单距离聚类（DBSCAN不可用时的回退）=====
function idx = simple_cluster(data, epsilon)
    n = size(data, 1);
    idx = zeros(n, 1) - 1;
    clusterId = 0;
    for i = 1:n
        if idx(i) ~= -1, continue; end
        % 寻找邻域点
        dists = sqrt(sum((data - data(i,:)).^2, 2));
        neighbors = find(dists <= epsilon);
        if length(neighbors) >= 2
            clusterId = clusterId + 1;
            idx(neighbors) = clusterId;
        end
    end
end

%% ===== 辅助函数：合并全局极小值记录 =====
function [globalMinima, isNew] = add_to_global_minima(globalMinima, newX, newFval, eps)
    isNew = true;
    if isempty(globalMinima.x)
        globalMinima.x = newX;
        globalMinima.fval = newFval;
        globalMinima.count = 1;
        return;
    end
    
    % 检查是否与已有记录重复
    dists = sqrt(sum((globalMinima.x - newX).^2, 2));
    [minDist, idx] = min(dists);
    
    if minDist <= eps
        % 相同谷底，保留函数值更小的
        isNew = false;
        if newFval < globalMinima.fval(idx)
            globalMinima.x(idx, :) = newX;
            globalMinima.fval(idx) = newFval;
        end
        globalMinima.count(idx) = globalMinima.count(idx) + 1;
    else
        % 新谷底
        globalMinima.x = [globalMinima.x; newX];
        globalMinima.fval = [globalMinima.fval; newFval];
        globalMinima.count = [globalMinima.count; 1];
    end
end
function numWorkers = get_available_workers(requested)
% 获取可用的并行工作进程数
% requested: 用户指定的数量（可以是整数或 'auto'）
    if ischar(requested) && strcmpi(requested, 'auto')
        % 自动检测物理核心数
        try
            % MATLAB R2023b+ 推荐方法
            c = parcluster('local');
            numWorkers = c.NumWorkers;
        catch
            try
                % 较老版本方法
                numWorkers = feature('numcores');
            catch
                % 最终回退
                numWorkers = 4;
            end
        end
        % 保守策略：使用物理核心数，但不超过8（避免过度占用系统资源）
        numWorkers = min(numWorkers, 8);
    elseif isnumeric(requested) && requested > 0
        numWorkers = min(round(requested), feature('numcores'));
    else
        numWorkers = 4;  % 默认值
    end
end
% 将匿名函数转换为独立文件（自动生成临时文件）
function fname = save_anonymous_fun(fun_handle, dim)
    % 此辅助函数可将匿名函数保存为临时 .m 文件，供并行 worker 调用
    % 返回临时文件名（不含 .m）
    fstr = func2str(fun_handle);
    % 简单处理，仅支持形如 @(x) expression 的匿名函数
    % 更复杂的处理可自行扩展
    fname = ['temp_obj_', datestr(now, 'yyyymmdd_HHMMSSFFF')];
    fid = fopen([fname, '.m'], 'w');
    fprintf(fid, 'function f = %s(x)\n', fname);
    fprintf(fid, '    f = %s;\n', fstr(strfind(fstr, ')')+1:end));
    fprintf(fid, 'end');
    fclose(fid);
    % 将临时目录加入路径
    addpath(pwd);
end