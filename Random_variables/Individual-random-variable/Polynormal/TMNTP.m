function [a] = TMNTP(sk)
%%
% This function is to compute parameters for the third moment normal transformation
% based on the standardized central moments 
%--------------------------------------------------------------------------
% Input:
%   sk - skewness of the random variable X
% -------------------------------------------------------------------------
% Output:
%   a - parameters of third moment normal transformation (a3, a2, a1)
% -------------------------------------------------------------------------
% Reference: 秦琪, 张玄一*, 卢朝辉, 赵衍刚. 简化三阶矩拟正态变换及其在结构可靠度分析中
% 的应用[J]. 工程力学, 2020, 37(12): 85-93(120). 
% DOI：10.6052/j.issn.1000-4750.2020.01.0015
% -------------------------------------------------------------------------
% Initial version created by Xuan-Yi Zhang on 30/Dec/2025
%%
a1  = -sqrt(3)/10*sk;
a2  = sqrt(1-2*a1^2);
% a2  = 1-sqrt(3)/50*sk.^2;
a3  = sqrt(3)/10*sk;
a   = [a3, a2, a1];
end