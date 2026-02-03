function x = FMINT(u,moment_x)
%%
% This function is to conduct inverse normal transformation using the third 
% moment normal transformation based on the standardized central moments 
%--------------------------------------------------------------------------
% Input:
%   moment_x - vector of central moments of the random variable X
%              (mean, standard deviation, skewnss, kurtosis)
%   u - value of normal to be transformed, could be a vector
% -------------------------------------------------------------------------
% Output:
%   x - corresponding unnormal random variable
% -------------------------------------------------------------------------
% Reference: Zhao, Y. G., Zhang, X. Y., Lu, Z. H*. Complete monotonic
% expression of the fourth-moment normal transformation for structural
% reliability. Computers and Structures, 2018, 196: 185-199.
% -------------------------------------------------------------------------
% Initial version created by Xuan-Yi Zhang on 30/Dec/2025
%%
mu    =  moment_x(1);
sd    =  moment_x(2);
alfa3 =  moment_x(3);
alfa4 =  moment_x(4);

% parameters for the reliability index
a   = FMNTP(alfa3, alfa4);
a4  = a(1);
a3  = a(2);
a2  = a(3);

% normal transformation
x  = (a4* u.^3 + a3*u.^2 + a2*u - a3).*sd + mu;
end