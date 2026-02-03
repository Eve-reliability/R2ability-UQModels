function x = TMINT(u,moment_x)
%%
% This function is to conduct inverse normal transformation using the third 
% moment normal transformation based on the standardized central moments 
%--------------------------------------------------------------------------
% Input:
%   moment_x - vector of central moments of the random variable X
%              (mean, standard deviation, skewnss)
%   u - value of normal to be transformed, could be a vector
% -------------------------------------------------------------------------
% Output:
%   x - corresponding unnormal random variable
% -------------------------------------------------------------------------
% Reference: 秦琪, 张玄一*, 卢朝辉, 赵衍刚. 简化三阶矩拟正态变换及其在结构可靠度分析中
% 的应用[J]. 工程力学, 2020, 37(12): 85-93(120). 
% DOI：10.6052/j.issn.1000-4750.2020.01.0015
% -------------------------------------------------------------------------
% Initial version created by Xuan-Yi Zhang on 30/Dec/2025
%%
mu  = moment_x(1);
sd  = moment_x(2);
sk  = moment_x(3);

% parameters for the reliability index
a   = TMNTP(sk);
a1  = a(3);
a2  = a(2);
a3  = a(1);

% normal transformation
x  = (a3*u.^2 + a2*u + a1).*sd + mu;
end