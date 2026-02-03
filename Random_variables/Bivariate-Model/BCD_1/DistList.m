function dl = DistList(str,mx,sx,a3x)
%%
% A function used to create a vector composed of distributions, of which
% parameters are determined according to the first second/thrid moments of variables
%{
---------------------------------------------------------------------------
Input:
* str - A array composed of types of distributions
* mx  - Means of distributions
* sx  - Standard deviations of distributions
* a3x - Skewnesses of distributions
---------------------------------------------------------------------------
Output:
* dl -
---------------------------------------------------------------------------
%}
if nargin<4
    a3x=zeros(size(mx));
end

dl(1,length(str))=makedist('Normal','mu',0,'sigma',1);
% dl：分布对象数组
for i=1:length(str)
    switch str(i)
        case 0 % 均匀分布
            max   = mx(i)+sqrt(3.)*sx(i);
            min   = mx(i)-sqrt(3.)*sx(i);
            dl(i) = makedist('Uniform','Lower',min,'Upper',max);
        case 1 % 正态分布
            dl(i) = makedist('Normal','mu',mx(i),'sigma',sx(i));
        case 2 % 对数正态分布
            sigma = sqrt(log(1.0+(sx(i)/mx(i))^2));
            miu   = log(mx(i))-0.5*sigma^2;
            dl(i) = makedist('Lognormal','mu',miu,'sigma',sigma);
        case 3 % 指数分布
            miu   = mx(i);
            dl(i) = makedist('Exponential','mu',miu);
        case 4 % Gamma分布（指数分布、卡方分布均为其特例）
            a     = (mx(i)/sx(i))^2;
            b     = sx(i)^2/mx(i);
            dl(i) = makedist('Gamma','a',a,'b',b);
        case 5 % Weibull分布
            b     = fzero(@(x)(1+(sx(i)/mx(i))^2)*(gamma(1+1/x))^2-gamma(1+2/x),[0.5,40]);
            a     = mx(i)/gamma(1+1/b);
            dl(i) = makedist('Weibull','a',a,'b',b);
        case 6 % Beta分布
            if mx(i)>=1||mx(i)<=0
                disp('Warning:Beta分布的均值应落于(0,1)之间!');
            end
            a     = (1-mx(i)-sx(i)^2/mx(i))*(mx(i)/sx(i))^2;
            b     = a*(1-mx(i))/mx(i);
            dl(i) = makedist('Beta','a',a,'b',b);
        case 7 % Rayleigh分布
            b = sqrt(2/pi)*mx(i);
            dl(i) = makedist('Rayleigh','b',b);
        case 8 % I型极小值分布
            sigma = sqrt(6.)*sx(i)/pi;
            miu   = mx(i)+double(eulergamma)*sigma;
            dl(i) = makedist('ExtremeValue','mu',miu,'sigma',sigma);
        case 9 % Gumbel分布(I型极大值分布)
            k = 0;
            sigma = sqrt(6.)*sx(i)/pi;
            miu = mx(i)-double(eulergamma)*sigma;
            dl(i) = makedist('GeneralizedExtremeValue','k',k,'sigma',sigma,'mu',miu);
        case 10 % 截断正态分布 [a,b]=[0,inf]
            a = 0;b = inf;
            fun=@(x)[x(1)+x(2)*normpdf((a-x(1))/x(2))/(normcdf((b-x(1))/x(2))-normcdf((a-x(1))/x(2)))-mx(i);...
                x(2)^2*(1+(a-x(1))/x(2)*normpdf((a-x(1))/x(2))/(normcdf((b-x(1))/x(2))-normcdf((a-x(1))/x(2)))-(normpdf((a-x(1))/x(2))/(normcdf((b-x(1))/x(2))-normcdf((a-x(1))/x(2))))^2)-sx(i)^2];
            x=fsolve(fun,[mx(i);sx(i)]);
            dl(i) = truncate(makedist('Normal','mu',x(1),'sigma',x(2)),a,b);
        case 11 % 逆高斯分布
            miu = mx(i);
            lamda = miu^3/sx(i)^2;
            dl(i) = makedist('InverseGaussian','mu',miu,'lambda',lamda);
    end
end
end