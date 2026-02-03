function u = xuFMNT(mu,sd,alfa3,alfa4,x)
%%
% normal x-u transformation of a random variables based on fourth moment
% normal transformation (FMNT)
% -------------------------------------------------------------------------
% Note: This function can be used to compute fourth moment reliability
% index, with x set to be 0 and moment4=the first four moments of
% performance function. And the fourth moment reliability index is -u.
% -------------------------------------------------------------------------
% Input:
%   x       - a random variable to be transformed
%   moment4 - first four moments of x, (mean, standard, skewness and
%   kurtosis)
% -------------------------------------------------------------------------
% Output:
%   u       - an equivalent standard normal random variable corresponding
%   to x
% -------------------------------------------------------------------------
% Reference: 
% [1] Zhao, Y. G., Zhang, X. Y., Lu, Z. H*. Complete monotonic
% expression of the fourth-moment normal transformation for structural
% reliability. Computers and Structures, 2018, 196: 185-199.
%
% [2] Zhang, X. Y., Zhao, Y. G., Lu, Z. H*. Unified Hermite polynomial
% model and its application in estimating non-Gaussian processes. Journal
% of Engineering Mechanics ASCE, 2019, 145(3): 04019001.
%==============================
% Last update 13/Oct/2025
%% Parameters
% mu    =  moment4(1);
% sd    =  moment4(2);
% alfa3 =  moment4(3);
% alfa4 =  moment4(4);
a0    =  (sqrt(3*alfa4 - 4*alfa3^2 - 5) - 2)/(1 - (3*alfa3^2 + 1)/alfa4^2);
a40   =  2*a0/(2*a0 + 46*(1 - 1/alfa4^2) - alfa3^2);
a30   =  (5 + (35 - alfa3^2)*a40^2)/(9*a0 + 30 - 0.8*alfa3^2)*alfa3;
k0    =  1/sqrt(2*a30^2 + 6*a40^2 + 1);
a4    =  a40 * k0;
a3    =  a30 * k0;
a2    =  (1 - 3 * a40) * k0;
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
    delta = (q/2).^2 + (p/3)^3;
    seta  = acos(-q/2/(r^3));
    A  =  -q/2 + sqrt(delta);
    B  =  -q/2 - sqrt(delta);
    u1 =  2*r*cos(seta/3)-a/3;
    u2 =  -2*r*cos((seta + pi)/3) - a/3;
    u3 =  -2*r*cos((seta - pi)/3) - a/3;
    u4 = sign(A) .* abs(A).^(1/3) + sign(B) .* abs(B).^(1/3) - a/3;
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
                    u = xs;
                end
            else
                if J2 < xs/a4 && xs/a4 < J1
                    u = u3;
                else
                    u = xs;
                end
            end
    end

end
end
