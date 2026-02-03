function [a] = FMNTP(alfa3, alfa4)
%%
% This function is to compute parameters for the fourth moment normal transformation
% based on the standardized central moments 
%--------------------------------------------------------------------------
% Input:
%   alfa3 - skewness of the random variable X
%   alfa4 - kurtosis of the random variable X
% -------------------------------------------------------------------------
% Output:
%   a - parameters of third moment normal transformation (a3, a2, a1)
% -------------------------------------------------------------------------
% Reference: Zhang, X. Y., Zhao, Y. G., Lu, Z. H*. Unified Hermite polynomial
% model and its application in estimating non-Gaussian processes. Journal
% of Engineering Mechanics ASCE, 2019, 145(3): 04019001.
% -------------------------------------------------------------------------
% Initial version created by Xuan-Yi Zhang on 04/Jan/2026
%%
a0    =  (sqrt(3*alfa4 - 4*alfa3^2 - 5) - 2)/(1 - (3*alfa3^2 + 1)/alfa4^2);
a40   =  2*a0/(2*a0 + 46*(1 - 1/alfa4^2) - alfa3^2);
a30   =  (5 + (35 - alfa3^2)*a40^2)/(9*a0 + 30 - 0.8*alfa3^2)*alfa3;
k0    =  1/sqrt(2*a30^2 + 6*a40^2 + 1);
a4    =  a40 * k0;
a3    =  a30 * k0;
a2    =  (1 - 3 * a40) * k0;
a   = [a4, a3, a2];
end