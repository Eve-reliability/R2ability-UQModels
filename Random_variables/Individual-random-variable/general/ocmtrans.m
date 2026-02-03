function cm = ocmtrans(omoment)
%%
% This function is to transform the original moments to central moments
%--------------------------------------------------------------------------
% Input:
%   omoment - vector of original moments 
% -------------------------------------------------------------------------
% Output:
%   cm      -  vector of cenrtal moments
% -------------------------------------------------------------------------
% Last updated: 21/07/2024

%%
switch length(omoment)
    case 2
        mu1  = omoment(1); 
        mu2  = omoment(2); 
        mu   = mu1;
        sd   = sqrt(mu2-mu1^2);
        cm   = [mu, sd];
    case 3
        mu1  = omoment(1); 
        mu2  = omoment(2); 
        mu3  = omoment(3); 
        mu   = mu1;
        sd   = sqrt(mu2-mu1^2);
        sk   = (mu3 - 3*mu1*mu2 + 2*mu1^3)/sd^3;
        cm   = [mu, sd, sk];
    case 4
        mu1  = omoment(1);     
        mu2  = omoment(2); 
        mu3  = omoment(3);
        mu4  = omoment(4);
        mu   = mu1;
        sd   = sqrt(mu2-mu1^2);
        sk   = (mu3 - 3*mu1*mu2 + 2*mu1^3)/sd^3;
        kurt = (mu4-4*mu1*mu3+6*mu1^2*mu2-3*mu1^4)/sd^4;
        cm   = [mu, sd, sk, kurt];
end
end