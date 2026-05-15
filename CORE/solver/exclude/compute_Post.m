function [phi]=compute_post(K,u)


%% post calculation
%% calculate energy
phi=u.'*K*u; % calculate energy

