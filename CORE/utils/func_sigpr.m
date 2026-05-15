function [sigprnod]=func_sigpr(sig_nod)
% NOTES/COMMENTS
% calculate principal stress/moment
%
% VARIABLE
% sig_nod : nodal stress/moment
% sigprnod : nodal stress/moment principal

sigx=sig_nod(:,1); % get stress/moment x
sigy=sig_nod(:,2); % get stress/moment y
tauxy=sig_nod(:,3); % get stress/moment xy

sigpr1=(sigx+sigy)./2+sqrt(((sigx-sigy)./2).^2+tauxy.^2); % stress/moment principal-1
sigpr2=(sigx+sigy)./2-sqrt(((sigx-sigy)./2).^2+tauxy.^2); % stress/moment principal-2
taumax=(sigpr1-sigpr2)/2; % shear max
thetapr=1/2*atand((2*tauxy./(sigx-sigy))); % theta principal (degree unit)

sigprnod(:,1)=sigpr1; % compiled pf stress/moment principal
sigprnod(:,2)=sigpr2;
sigprnod(:,3)=taumax;
end