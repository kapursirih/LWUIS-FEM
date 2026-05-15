function [glob,geom]=modulecore1_R5(FEM,geom,boundr,mat,force)
% NEWEST UPDATE
% need input of normal average on the node (DKMQ24_AVG)
%
% NOTES/COMMMENT
% This module is calculating as follows:
% generate stiffness (K), body force (F), apply external node force, apply
% boundary condition with prescribed displacement, calculating displacement
% (U), and then calculate reaction (R) and energy (phi). the result F, U, R
% will be in a node style.
%
% VARIABLE
% depend on this variable input :
% type_EL : type of element name ('DSQK','BAK-A','BAK-B')
% ndof    : number of degree of freedom
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]
% n_avg   : normal average on node
% BC      : boundary condition on style2 [IDnode, IDdof, presc.displacement]
% Hb      : bending strain - stress relationship matrix
% Hs      : shear strain - stress relationship matrix
% Dmat    : material constitutive matrix [Dm Dmb Db Ds]
% v       : poisson ratio
% kap     : shear correction factor
% fb      : body force matrix [dof1;dof2;...]
% fn      : node force matrix [nodeID dof1 dof2....]
% fd      : distribute force (sinusoidal) - available soon
% rho     : mass matrix

%% extract the structure array input

% FEM
name=FEM.name;
% nmesh=FEM.nmesh;
ndof=FEM.ndof;
coef_fic=FEM.coef_fic;

% geom 
% map=geom.map;
coord=geom.coord;
node_conn=geom.node_conn;
norm_avg=geom.norm_avg;
norm_ril=geom.norm_ril;
t1_def=geom.t1_def;

% boundr
presc=boundr.presc;
% restr=boundr.restr;
% restr_map=boundr.restr_map;

% mat
% E=mat.E;
% h=mat.h;
% nu=mat.nu;
% kappa=mat.kappa;
Hm=mat.Hm;
Hb=mat.Hb;
Hs=mat.Hs;
% Dm=mat.Dm;
% Db=mat.Db;
% Ds=mat.Ds;

% force
fb=force.body_force;
fd=force.distr_force;
fn=force.point_force;

% other internal variable
type_n=0; % for old style
scaling.alpha=coef_fic;
scaling.alphabar=coef_fic;


%% stiffness matrix and force matrix due selfweight
sz=zeros(size(node_conn,1)*(size(node_conn,2)*ndof)^2,1); % size of sparse input matrix
Krow=sz; Kcol=sz; Kval=sz; id_K=0; % make sparse input matrix and start ID from zero
F1=zeros(ndof*size(coord,1),1);
for i=1:size(node_conn,1) %loop for kl assign to Kg (global stiffness matrix)
    ni=node_conn(i,:);
    index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
    idcol=repmat(index(:).',numel(index.'),1); %column map for stiffness sparse
    idrow=repmat(index(:),1,numel(index)); % row map for stiffness sparse
    coord_elem=coord(ni,1:3); %get coordinate [x,y,z] list on selected element
    norm_avg_elem=norm_avg(ni,:);
    norm_ril_elem=norm_ril(ni,:);
    switch name
        %{
      %     case 'DKMQ20 AVG'
%       [K_EL,F_EL]=K_DKMQ20_AVG(xyz_EL,n_avg_EL.',mat,fb);
%     case 'DKMQ20N AVG'
%       [K_EL,F_EL]=K_DKMQ20N_AVG(xyz_EL,n_avg_EL.',mat,fb);
%     case 'DKMQ20N AVG V2'
%       [K_EL,F_EL]=K_DKMQ20N_AVG_V2(xyz_EL,n_avg_EL.',mat,fb);
%       
%     case 'BKWA20'
%       [K_EL,F_EL]=K_BKWA20(xyz_EL,mat,fb);
%     case 'BKWA20S'
%       [K_EL,F_EL]=K_BKWA20S(xyz_EL,mat,fb);
%     case 'BKWA20 AVG'
%       [K_EL,F_EL]=K_BKWA20_AVG(xyz_EL,n_avg_EL.',mat,fb);
%     case 'BKWA20N AVG'
%       [K_EL,F_EL]=K_BKWA20N_AVG(xyz_EL,n_avg_EL.',mat,fb);
%     case 'BKWA20NS AVG'
%       [K_EL,F_EL]=K_BKWA20NS_AVG(xyz_EL,n_avg_EL.',mat,fb);
%     case 'DKMQ24'
%       [K_EL,F_EL]=K_DKMQ24(xyz_EL,mat,fb,scaling);
%     case 'DKMQ24 AVG'
%       [K_EL,F_EL]=K_DKMQ24_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'DKMQ24N AVG'
%       [K_EL,F_EL]=K_DKMQ24N_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'DKMQ24 AVG2'
%       [K_EL,F_EL]=K_DKMQ24_AVG2(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'DKMQ24 AVG3'
%       [K_EL,F_EL]=K_DKMQ24_AVG3(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'DKMQ24 v2'
%       [K_EL,F_EL]=K_DKMQ24_v2(xyz_EL,mat,fb,scaling);
%     case 'BKWA24'
%       [K_EL,F_EL]=K_BKWA24(xyz_EL,mat,fb,scaling);
%     case 'BKWA24 AVG'
%       [K_EL,F_EL]=K_BKWA24_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'BKWA24N AVG'
%       [K_EL,F_EL]=K_BKWA24N_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'BKWA24NS AVG'
%       [K_EL,F_EL]=K_BKWA24NS_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'BKWA24 v2'
%       [K_EL,F_EL]=K_BKWA24_v2(xyz_EL,mat,fb,scaling);
%     case 'BKWA24 v3'
%       [K_EL,F_EL]=K_BKWA24_v3(xyz_EL,mat,fb,scaling);
%     case 'BKWA24 v4'
%       [K_EL,F_EL]=K_BKWA24_v4(xyz_EL,mat,fb,scaling);
%     case 'BKWA24 v4AVG1'
%       [K_EL,F_EL]=K_BKWA24_v4AVG1(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'BKWA24 v4AVG2'
%       [K_EL,F_EL]=K_BKWA24_v4AVG2(xyz_EL,n_avg_EL.',mat,fb,scaling);
%     case 'BKWA24 v5'
%       [K_EL,F_EL]=K_BKWA24_v5(xyz_EL,mat,fb,scaling);
      
%     case 'DKQ24 R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_DKQ24_R1(xyz_EL,mat,type_n,gs);
%       [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'DKMQ24 R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_DKMQ24_R1(xyz_EL,mat,type_n,gs);
%       [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'DKMQ24 AVG R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_DKMQ24_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
%       [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'DKMQ24N AVG R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_DKMQ24N_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
%       [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'DKMQ24N R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_DKMQ24N_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
%       [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'BKWA24 R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_BKWA24_R1(xyz_EL,mat,type_n,gs);
%       [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'BKWA24 AVG R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_BKWA24_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
%       [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'BKWA24N AVG R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_BKWA24N_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
%       [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'BKWA24N2 AVG R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_BKWA24N2_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
%       [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'BKWA24N R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_BKWA24N_R1(xyz_EL,mat,type_n,gs);
%       [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'BKWA24NS AVG R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_BKWA24NS_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
%       [K_EL]=K_BKWA24NS_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
%     case 'BKWA24NS R1' % experimental
%       r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
%       [B,dA_recap] = B_BKWA24NS_R1(xyz_EL,mat,type_n,gs);
%       [K_EL]=K_BKWA24NS_R1(mat,dA_recap,scaling,B);
%       [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        %}
        % MITC24
        case 'MITC24 TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_MITC24_TZ(coord_elem,mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.B_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_MITC24_T(mat,dA_recap,scaling.alphabar,B);
            [F_EL]=F_MITC24_T(dA_recap,fb,gs);
        case 'MITC24 AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_MITC24_AVG_TZ(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.B_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_MITC24_T(mat,dA_recap,scaling.alphabar,B);
            [F_EL]=F_MITC24_T(dA_recap,fb,gs);
        case 'MITC24 RIL TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_MITC24_AVG_TZ(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.B_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_MITC24_T(mat,dA_recap,scaling.alphabar,B);
            [F_EL]=F_MITC24_T(dA_recap,fb,gs);

            % DKQ24
        case 'DKQ24 TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ24_R1(coord_elem,mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'DKQ24 AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ24_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'DKQ24 RIL TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ24_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);

            % DKMQ24
        case 'DKMQ24 TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24_R1(coord_elem,mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'DKMQ24 AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'DKMQ24 RIL TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);

        case 'DKMQ24N TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24N_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'DKMQ24N AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24N_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'DKMQ24N RIL TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24N_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);

            % BKWA24
        case 'BKWA24 TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24_R1(coord_elem,mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'BKWA24 AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'BKWA24 RIL TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);

        case 'BKWA24N TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N_R1(coord_elem,mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'BKWA24N AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'BKWA24N RIL TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);

        case 'BKWA24NS TZ' % experimental      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24NS_R1(coord_elem,mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24NS_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'BKWA24NS AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24NS_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24NS_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'BKWA24NS RIL TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24NS_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24NS_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);

            % 20 DOF
        case 'DKMQ20 R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20_R1(coord_elem,mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);          
        case 'DKMQ20N R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20N_R1(coord_elem,mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        case 'DKMQ20 AVG R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
                    case 'DKMQ20 RIL R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        case 'DKMQ20N AVG R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20N_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);

        case 'DKQ20' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ20(coord_elem,mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);  
        case 'DKQ20 AVG' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ20_AVG(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);            
        case 'DKQ20 RIL' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ20_AVG(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [K_EL]=K_DKMQ20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs); 

        case 'BKWA20 R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20_R1(coord_elem,mat,type_n,gs);
            [K_EL]=K_BKWA20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        case 'BKWA20N R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20N(coord_elem,mat,type_n,gs);
            [K_EL]=K_BKWA20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        case 'BKWA20NS R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20NS_R1(coord_elem,mat,type_n,gs);
            [K_EL]=K_BKWA20NS_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);

        case 'BKWA20 AVG R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [K_EL]=K_BKWA20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        case 'BKWA20N AVG R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20N_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [K_EL]=K_BKWA20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        case 'BKWA24N2 AVG R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N2_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [K_EL]=K_BKWA24_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'BKWA20NS AVG R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20NS_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [K_EL]=K_BKWA20NS_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        case 'BKWA20N RIL R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20N_AVG_R1(coord_elem,norm_ril_elem.',mat,type_n,gs);
            [K_EL]=K_BKWA20_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);


            % WILL BE DELETED
        case 'BKWA24N2 AVG TZ' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N2_AVG_R1(coord_elem,norm_avg_elem.',mat,type_n,gs);
            [B2,~] = B_thtz(coord_elem,mat,type_n,gs);
            B.Bx_thtz_recap=B.Bx_thtz_recap*0;
            B.By_thtz_recap=B.By_thtz_recap*0;
            B.Bbar_thtz_recap=B2.B_thtz_recap;
            [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
            [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
                    case 'BKWA20S R1' % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20S_R1(coord_elem,mat,type_n,gs);
            [K_EL]=K_BKWA20NS_R1(mat,dA_recap,B);
            [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
        otherwise


            func_name = [name, '.K'];       % Build full function name
            fhandle = str2func(func_name);            % Convert to function handle
            [K_EL] = fhandle(Hm,Hb,Hs,coord_elem,norm_avg_elem,t1_def,coef_fic);  % Call it

            func_name = [name, '.F'];       % Build full function name
            fhandle = str2func(func_name);            % Convert to function handle
            [F_EL] = fhandle(coord_elem,body_force);  % Call it
    end
    id_K=id_K(end)+(1:numel(idcol));
    Krow(id_K)=idrow(:);
    Kcol(id_K)=idcol(:);
    Kval(id_K)=K_EL(:);
    F1(index(:))=F1(index(:))+F_EL; %assign local force Fl into global force Fg

    %   rst_recap(i,:,:)=rst;

end
K=sparse(Krow,Kcol,Kval,ndof*size(coord,1).',ndof*size(coord,1).');

%% apply external force (node load)
F2=zeros(ndof*size(coord,1),1);
for i=1:size(fn,1) %loop for Node force
    ni=fn(i,1);
    index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
    f=fn(i,2:end).'; %define local force for current NF
    F2(index)=F2(index)+f; %assign local force Fl into global force Fg
end

% apply external force (uniform distributed load)
F3=zeros(ndof*size(coord,1),1);
for i=1:size(fd,1) %loop for Node force
    ni=fd(i,1:2);
    qd=fd(i,3:end).'; %define local force for current NF
    index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
    coord_elem=coord(ni,:); %get coordinate [x,y] list on selected element

    r = coord_elem(2,:)-coord_elem(1,:);
    d = sqrt(r*r.');          % Find the length of the side
    Fd = [d*qd/2 d*qd/2];        % Add x y force
    f=Fd(:);
    F3(index(:))=F3(index(:))+f; %assign local force Fl into global force Fg
end


F=F1+F2+F3;

%% apply boundary condition and prescribed displacement
U=zeros(size(K,1),1); % zero matrix of u
fixdof=zeros(size(presc,1),1); % zero matrix of fixdof
for i=1:size(presc,1)
    ni=presc(i,1);% nodal boundary condition
    nn1=presc(i,2); % dof boundary condition
    index=(ndof*(ni-1))+nn1; % get the index of dof
    U(index)=presc(i,3); % apply dof value on matrix u
    fixdof(i)=index; % store number dof on matrix fixdof
end
F=F-K*U; % apply prescribed displacement as force

%% calculate displacement
alldof=1:size(K,1); % all number of dof, depended by stiffness K size
freedof=setdiff(alldof,fixdof); % set difference to seek a freedof
Kr=K(freedof,freedof); Fr=F(freedof); % reduction of K and F
% check=condest(Kr);
ur=Kr\Fr; % calculate reducted u from reduction of K and F
U(freedof)=ur; % assign reducted u to u global

%% post calculation
% calculate energy
% phi=U.'*K*U; % calculate energy

% calculate reaction
R=zeros(size(K,1),1);% zero matrix of Reaction, depended by stiffness K size
R(fixdof)=K(fixdof,alldof)*U(alldof)-F(fixdof); % calc. reaction (onnate)
% R1=K(freedof,fixdof).'*u(freedof); % irwan katili
% R2=K(fixdof,alldof)*u(alldof)-F(fixdof); % onnate

%% recap result

% reshape result based on node style
U_node=reshape(U,ndof,[]).'; % displacement in node style
F_node=reshape(F,ndof,[]).'; % force in node style
R_node=reshape(R,ndof,[]).'; % reaction in node style\

% into structure array
% glob
glob.K=K;
glob.F=F;
glob.U=U;
% geom
geom.U_node=U_node;
geom.F_node=F_node;
geom.R_node=R_node;

end