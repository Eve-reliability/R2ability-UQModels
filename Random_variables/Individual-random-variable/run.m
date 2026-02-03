clear;clc;close all;
%%
% To simulate distribution functions, including probability density
% function (PDF) and cumulative distribution function (CDF) using square
% normal (SQ) or cubic normal (QN) distribution based on samples.
% --------------------------------------------------- 
% References: 
% Square normal distribution: 
% [1] Y. G. Zhao, T. Ono, H. Idota, T. Hirano, A three-parameter distribution
% used for structural reliability evaluation, Journal of Structural and
% Construction Engineering (Transactions ofAIJ)66 (546) (2001) 31–38.
% Parameters for square normal distribution 
% [2] Q. Qin, X. Y. Zhang, Z. H. Lu, Y. G. Zhao, Simplified third-order 
% normal transformation and its application in structural reliability analysis,
% Engineering Mechanics 37 (12) (2020) 78–86,131-113.
% doi:10.6052/j.issn.1000-4750.2020.01.0015 (in Chinese) 
% Cubic normal distribution: 
% [3] Zhao, Yan-Gang, Xuan-Yi Zhang, and Zhao-Hui Lu. "A flexible distribution 
% and its application in reliability engineering." Reliability Engineering 
% & System Safety 176 (2018): 1-12. 
% [4] Zhang, X. Y., Zhao, Y. G., Lu, Z. H. (2019). Unified Hermite polynomial 
% model and its application in estimating non-Gaussian processes. Journal of
% Engineering Mechanics ASCE, 145(3): 04019001.
% -------------------------------------------------------------------------
% Inputs: 1.
% -------------------------------------------------------------------------
% Version History: - Initial version created by Xuan-Yi Zhang on
% 09/Jan/2026

%% 1. Load necessary functions and data
addpath(genpath('Polynormal'));         % Basic functions for distributions
addpath(genpath('general'));            % Basic functions 
addpath(genpath('data'));               % Data file

data = readmatrix("data\results.xlsx"); % Please change the path for your problem
data = log(data);                       % Manage data, please modify this based on your data
%% 2. Define data
n_cl   = 1;                 % Select the columns in data file to be simulated. Please modify this parameter
X_data = data(:,n_cl);      % Data to be analyzed
num_X  = length(n_cl);      % number of considered variables

%% 3. Distribution simulation
% Moments evaluation
% Original moments
omoments = [mean(X_data); mean(X_data.^2); mean(X_data.^3); mean(X_data.^4)]; 
% Central moments
cmoments = zeros(num_X,4);
for i = 1 : num_X
    cmoments(i,:) = ocmtrans(omoments(:,i));
end

% 3.2 Cubic normal distribution
% Parameters
a_cn  = FMNTP(cmoments(3),cmoments(4));
% CDFs 
FX_CN = @(x) CND_m(cmoments,x,1);                                  
% PDF
fX_CN = @(x) CND_m(cmoments,x,2);                                  

% 3.3 Square normal distribution
% Parameters
a_sn  = TMNTP(cmoments(3));
% CDFs 
FX_SN = @(x) SND_m(cmoments,x,1);                                  
% PDF
fX_SN = @(x) SND_m(cmoments,x,2);     

%% 4. Comparison between simulated data and fitted distributions
fig = figure('Color','w','Units','centimeters');
fig.Position = [5 5 16 20];   % [left bottom width height] in cm
tiledlayout(2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% Colors
color_hist = [0.75 0.75 0.75];   % histogram
color_CN   = [0.00 0.45 0.74];   % Cubic normal
color_SN   = [0.85 0.33 0.10];   % Square normal

% ================== (a) Histogram + PDFs ==================
nexttile
hold on; box on

% Generate coordinates (mean ± 4 std)
mu_x = cmoments(1);
sd_x = cmoments(2);

coordinate = (mu_x - 4*sd_x) : 0.1*sd_x : (mu_x + 4*sd_x);

pdf_SN = fX_SN(coordinate);
pdf_CN = fX_CN(coordinate);

% Histogram (empirical)
histogram(X_data, ...
    'Normalization','pdf', ...
    'FaceColor',color_hist, ...
    'DisplayName','Sample data');

% Square normal
plot(coordinate, pdf_SN, ...
    'LineStyle','-', ...
    'LineWidth',1.5, ...
    'Color',color_SN,...
    'DisplayName','Square normal');

% Cubic normal
plot(coordinate, pdf_CN, ...
    'LineStyle','--', ...
    'LineWidth',1.8, ...
    'Color',color_CN,...
    'DisplayName','Cubic normal');

xlabel('$x$','Interpreter','latex','FontSize',13)
ylabel('PDF','Interpreter','latex','FontSize',13)

legend('Interpreter','latex','FontSize',11,'Location','best')


% ================== (b) Mathematical definitions ==================
nexttile
axis off

% ---- Cubic normal ----
latex_CN_title = '\textbf{Cubic normal distribution}';

latex_CN_CDF = '$F_X(x)=\Phi(u)$';

latex_CN_PDF = ...
'$f_X(x)=\frac{\phi(u)}{\left|3a_3u^2 + 2a_2u + a_1\right|}$';

latex_CN_u = ...
'$\frac{x-\mu_X}{\sigma_X}=a_3u^3+a_2u^2+a_1u$';

latex_CN_a = [ ...
'$a_3=\mathrm{' num2str(a_cn(3),'%.4g') '},\;' ...
'a_2=\mathrm{' num2str(a_cn(2),'%.4g') '},\;' ...
'a_1=\mathrm{' num2str(a_cn(1),'%.4g') '}$' ];

% ---- Square normal ----
latex_SN_title = '\textbf{Square normal distribution}';

latex_SN_CDF = '$F_X(x)=\Phi(u)$';

latex_SN_PDF = ...
'$f_X(x)=\frac{\phi(u)}{\left|2b_2u + b_1\right|}$';

latex_SN_u = ...
'$\frac{x-\mu_X}{\sigma_X}=b_2u^2+b_1u$';

latex_SN_a = [ ...
'$b_2=\mathrm{' num2str(a_sn(2),'%.4g') '},\;' ...
'b_1=\mathrm{' num2str(a_sn(1),'%.4g') '}$' ];

% ---- Display text (normalized coordinates) ----
text(0.02,0.95,latex_CN_title,'Interpreter','latex','FontSize',15)
text(0.04,0.85,latex_CN_CDF,'Interpreter','latex','FontSize',13)
text(0.04,0.75,latex_CN_PDF,'Interpreter','latex','FontSize',13)
text(0.04,0.65,latex_CN_u,  'Interpreter','latex','FontSize',13)
text(0.04,0.55,latex_CN_a,  'Interpreter','latex','FontSize',13)

text(0.02,0.42,latex_SN_title,'Interpreter','latex','FontSize',15)
text(0.04,0.32,latex_SN_CDF,'Interpreter','latex','FontSize',13)
text(0.04,0.22,latex_SN_PDF,'Interpreter','latex','FontSize',13)
text(0.04,0.12,latex_SN_u,  'Interpreter','latex','FontSize',13)
text(0.04,0.04,latex_SN_a,  'Interpreter','latex','FontSize',13)

