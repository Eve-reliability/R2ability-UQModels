function f = SND_m(moment3, x, index)
%% SND - Cumulative or Probability Density of Square Normal Distribution
%
% Computes either the cumulative distribution function (CDF) or the
% probability density function (PDF) of square normal distributions
% for a vector x, based on the first four three moments.
% -------------------------------------------------------------------------
% Syntax:
%   f = SND_m(moment3, x, index)
% -------------------------------------------------------------------------
% Inputs:
%   moment3 - a vector of the first three moments
%             [mean, standard deviation, skewness]
%   x       - A vector of values of the random variable
%   index   - 1 for CDF, 2 for PDF
% -------------------------------------------------------------------------
% Outputs:
%   f       - A vector of the CDF or PDF
% -------------------------------------------------------------------------
% References:
% [1] Y. G. Zhao, T. Ono, H. Idota, T. Hirano, A three-parameter distribution
% used for structural reliability evaluation, Journal of Structural and
% Construction Engineering (Transactions ofAIJ)66 (546) (2001) 31–38.
% Parameters for square normal distribution
% [2] Q. Qin, X. Y. Zhang, Z. H. Lu, Y. G. Zhao, Simplified third-order
% normal transformation and its application in structural reliability analysis,
% Engineering Mechanics 37 (12) (2020) 78–86,131-113.
% doi:10.6052/j.issn.1000-4750.2020.01.0015 (in Chinese)
% -------------------------------------------------------------------------
% Version History: - Initial version created by Xuan-Yi Zhang on
% 09/Jan/2026

%% Parameters

mu    = moment3(1);
sd    = moment3(2);
alfa3 = moment3(3);
% parameters for the reliability index
a   = TMNTP(alfa3);
a2  = a(2);
a3  = a(1);

A   = 1+2*a3.^2+4*a3.*(x-mu)./sd;

if abs(a3)>10^(-2)
    uu  = (sqrt(A)-a2)./(2*a3);
    uu(imag(uu) ~= 0) = 100; % delete those out of the applicable range
else
    uu  = (y-mu)./sd;
end

%% Output
if index == 1
    f = normcdf(uu, 0, 1);
else
    f = normpdf(uu)./sd./sqrt(A);
end
end

