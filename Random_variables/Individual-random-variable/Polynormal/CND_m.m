function f = CND_m(moment4, x, index)
%% CND - Cumulative or Probability Density of Cubic Normal Distribution
%
% Computes either the cumulative distribution function (CDF) or the
% probability density function (PDF) of cubic normal distributions
% for a vector x, based on the first four central moments.
% -------------------------------------------------------------------------
% Syntax:
%   f = CND_m(moment4, x, index)
% -------------------------------------------------------------------------
% Inputs:
%   moment4 - a matrix, with each row representing the first four moments of the ith variable
%             [mean, standard deviation, skewness, kurtosis]
%   x       - A vector of values of the random variable
%   index   - 1 for CDF, 2 for PDF
% -------------------------------------------------------------------------
% Outputs:
%   f       - A vector of the CDF or PDF
% -------------------------------------------------------------------------
% References:
%   [1] Zhao, Y. G., Zhang, X. Y., Lu, Z. H. (2018).
%       Complete monotonic expression of the fourth-moment normal
%       transformation for structural reliability.
%       Computers and Structures, 196: 185-199.
%   [2] Zhang, X. Y., Zhao, Y. G., Lu, Z. H. (2019).
%       Unified Hermite polynomial model and its application in estimating
%       non-Gaussian processes. Journal of Engineering Mechanics ASCE,
%       145(3): 04019001.
% -------------------------------------------------------------------------
% Created by Xuan-Yi Zhang, 15-Aug-2024

%% Parameters
f = zeros(1,length(x));
for i = 1 : length(x)
    mu    = moment4(1);
    sd    = moment4(2);
    alfa3 = moment4(3);
    alfa4 = moment4(4);

    a0  = (sqrt(3*alfa4 - 4*alfa3^2 - 5) - 2) / ...
        (1 - (3*alfa3^2 + 1) / alfa4^2);
    a40 = 2*a0 / (2*a0 + 46*(1 - 1/alfa4^2) - alfa3^2);
    a30 = (5 + (35 - alfa3^2)*a40^2) / ...
        (9*a0 + 30 - 0.8*alfa3^2) * alfa3;
    k0  = 1 / sqrt(2*a30^2 + 6*a40^2 + 1);

    a4 = a40 * k0;
    a3 = a30 * k0;
    a2 = (1 - 3*a40) * k0;

    %% Transformation
    xs = (x(i) - mu) / sd;

    if abs(a4) <= 1e-4 && abs(a3) <= 1e-4
        u = xs;
    else
        a     = a3 / a4;
        b     = a2 / a4;
        p     = b - a^2 / 3;
        r     = sqrt(-p / 3);
        J1    =  2*r^3 + 2*a^3/27 - a*b/3 - a;
        J2    = -2*r^3 + 2*a^3/27 - a*b/3 - a;
        c     = (-a3 - xs) / a4;
        q     = 2*a^3/27 + c - a*b/3;
        delta = (q/2)^2 + (p/3)^3;
        seta  = acos(-q/2 / r^3);

        A  = -q/2 + sqrt(delta);
        B  = -q/2 - sqrt(delta);

        u1 =  2*r*cos(seta/3)           - a/3;
        u2 = -2*r*cos((seta + pi) / 3)  - a/3;
        u3 = -2*r*cos((seta - pi) / 3)  - a/3;
        u4 =  sign(A)*abs(A)^(1/3) + sign(B)*abs(B)^(1/3) - a/3;
        u5 = (-a2 + sqrt(a2^2 + 4*a3*(a3 + xs))) / (2*a3);

        % Choose u based on conditions
        if abs(a4) < 1e-10
            if a2^2 + 4*a3*(a3 + xs) >= 0
                u = u5;
            else
                u = xs;
            end
        elseif a4 < -1e-10
            if J2 < xs/a4 && xs/a4 < J1
                u = u2;
            else
                u = xs;
            end
        elseif p >= 0
            u = u4;
        else
            if a3 >= 0
                if J2 < xs/a4 && xs/a4 < J1
                    u = u1;
                else
                    u = u4;
                end
            else
                if J2 < xs/a4 && xs/a4 < J1
                    u = u3;
                else
                    u = u4;
                end
            end
        end
    end

    %% Output
    if index == 1
        f(i) = normcdf(u, 0, 1);
    else
        f(i) = normpdf(u, 0, 1) ./ (3*a4*u.^2 + 2*a3*u + a2) / sd;
    end
end
end
