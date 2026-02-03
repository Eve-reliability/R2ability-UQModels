function u = FMNT(x, moment_x)
%%
% normal (u-x) transformation of a random variables based on fourth moment
% normal transformation (FMNT)
% -------------------------------------------------------------------------
% Input:
%   x - unnormal random variable to be transformed
%   moment_x - first four central moments of performance function,
%             (mean, standard, skewness and kurtosis)
% -------------------------------------------------------------------------
% Output:
%   u       - corresponding normal random variable
% -------------------------------------------------------------------------
% Reference: [1] Zhao, Y. G., Zhang, X. Y., Lu, Z. H*. Complete monotonic
% expression of the fourth-moment normal transformation for structural
% reliability. Computers and Structures, 2018, 196: 185-199.
%
% [2] Zhang, X. Y., Zhao, Y. G., Lu, Z. H*. Unified Hermite polynomial
% model and its application in estimating non-Gaussian processes. Journal
% of Engineering Mechanics ASCE, 2019, 145(3): 04019001.
% -------------------------------------------------------------------------
% Last updated: 04/Jan/2026
%% Parameters
mu    =  moment_x(1);
sd    =  moment_x(2);
alfa3 =  moment_x(3);
alfa4 =  moment_x(4);

% parameters for the reliability index
a   = FMNTP(alfa3, alfa4);
a4  = a(1);
a3  = a(2);
a2  = a(3);

%% Transformation
xs     =  (x-mu)/sd;
if abs(a4) <= 0.0001 && abs(a3) <= 0.0001
    u  =  xs;
else
    a  =  a3/a4;
    b  =  a2/a4;
    p  =  b-a^2/3;
    r  =  sqrt(-p/3);
    J1 =  (2*r^3  + 2*a^3/27 - a*b/3 - a);
    J2 =  (-2*r^3 + 2*a^3/27 - a*b/3 - a);
    c  =  (-a3 - xs)/a4;
    q  =  2*a^3/27 + c - a*b/3;
    delta = (q/2)^2 + (p/3)^3;
    seta  = acos(-q/2/(r^3));
    A  =  -q/2 + sqrt(delta);
    B  =  -q/2 - sqrt(delta);
    u1 =  2*r*cos(seta/3)-a/3;
    u2 =  -2*r*cos((seta + pi)/3) - a/3;
    u3 =  -2*r*cos((seta - pi)/3) - a/3;
    u4 =  sign(A)*abs(A)^(1/3) + sign(B)*abs(B)^(1/3) - a/3;
    u5 =  (-a2 + sqrt(a2^2 + 4*a3*(a3 + xs)))/2/a3;
    % set value of u
    switch true
        case abs(a4) < 1*10^(-10)
            if a2^2 + 4*a3*(a3 + xs) >= 0
                u = u5;
            else
                u = xs;
            end

        case a4 < -1*10^(-10)
            if J2 < xs/a4 && xs/a4 < J1
                u = u2;
            else
                u = xs;
            end

        case p >= 0
            u = u4;

        otherwise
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
end
