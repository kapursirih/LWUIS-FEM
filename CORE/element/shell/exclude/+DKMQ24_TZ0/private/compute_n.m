%{
type_n='0j'
x_n=[0 0 0
        4 0 1
        4 3 -1
        0 5 0]
       
gs_corners=[-1 -1; 1 -1; 1 1; -1 1];
       
[n]=compute(gs_corners,x_n)

trisurf([1 2 3 4],x_n(:,1),x_n(:,2),x_n(:,3))
hold on
quiver3(x_n(:,1),x_n(:,2),x_n(:,3),n(1,:).',n(2,:).',n(3,:).')
hold off
axis equal
%}

function [n_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full)


% Compute cross product to get the normal vector
n_full = cross(a_tld_sub1, a_tld_sub2) ./ dA_full;  % Normal vector n = cross(a1, a2) / dA
n_full_T=n_full.';
nx_full = n_full(1,:);
ny_full = n_full(2,:);
nz_full = n_full(3,:);

end
