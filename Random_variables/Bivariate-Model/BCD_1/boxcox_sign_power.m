%% input
%samples：原始数据样本，数值向量或矩阵
%samples = [1.2, -0.5, 3.1, -2.4, 0.8, ...]

%alpha0: 变换参数的初始猜测值，标量（0-1之间）
%
%% output
%alpha_opt:最优的幂变换参数，0.001-0.999之间

function alpha_opt = boxcox_sign_power(samples, alpha0)
    % 对称幂变换参数优化
    % 目标：最小化偏度和峰度与高斯分布的差异
    options = optimoptions('fmincon', 'MaxIterations', 800, 'Algorithm', 'sqp', ...
                          'Display', 'off', 'FunctionTolerance', 1e-6);
    
    objective = @(alpha) calculate_symmetric_objective(samples, alpha);

    lb = 0.001;% 设置合理的边界：0 < alpha < 1
    ub = 0.999;
    
    [alpha_opt, fval] = fmincon(objective, alpha0, [], [], [], [], lb, ub, [], options);
    
    %fprintf('最优 alpha: %.4f, 目标函数值: %.6f\n', alpha_opt, fval);
end
%% 应用对称幂变换
function transformed = apply_symmetric_transform(samples, alpha) 
    transformed = sign(samples) .* (abs(samples).^alpha);
end
%% 计算对称变换后的目标函数
function obj = calculate_symmetric_objective(samples, alpha)
    transformed = apply_symmetric_transform(samples, alpha);
    if any(~isfinite(transformed))
        obj = 1e10;
        return;
    end  
    try
        sk = skewness(transformed);% 计算偏度和峰度
        kt = kurtosis(transformed);
        N = length(transformed);
        obj = (sk.^2)/(6/N) + ((kt - 3).^2)/(24/N);% 目标：最小化偏度的平方和峰度与3的差异的平方     
    catch
        obj = 1e10;
    end
end