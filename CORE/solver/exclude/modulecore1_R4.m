function [K,F_node,u_node,phi,R_node]=modulecore1_R4(type_EL,ndof,EL,node,n_avg,BC,mat,fb,fn,fd,coef_fic,type_n)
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

%% stiffness matrix and force matrix due selfweight
sz=zeros(size(EL,1)*(size(EL,2)*ndof)^2,1); % size of sparse input matrix
Krow=sz; Kcol=sz; Kval=sz; id_K=0; % make sparse input matrix and start ID from zero
F1=zeros(ndof*size(node,1),1);
for i=1:size(EL,1) %loop for kl assign to Kg (global stiffness matrix)
    ni=EL(i,:);
    index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
    idcol_K=repmat(index(:).',numel(index.'),1); %column map for stiffness sparse
    idrow_K=repmat(index(:),1,numel(index)); % row map for stiffness sparse
    xyz_EL=node(ni,1:3); %get coordinate [x,y,z] list on selected element
    n_avg_EL=n_avg(ni,:);
    switch type_EL

        case "MITC24 TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_MITC24(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "MITC24N TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_MITC24N(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "MITC20" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_MITC20(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "MITC20N" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_MITC20N(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);


        case "DKQ24 TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
            %       [B,dA_recap] = B_DKQ24_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);

            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "DKQ24N TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap,rst] = B_DKQ24N(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKQ20" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ20(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKQ20N" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ20N(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKQ24 FP TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap,rst] = B_DKQ24_FP(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKQ24N FP TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap,rst] = B_DKQ24N_FP(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKQ24 TZ0" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Ds;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
            [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
            [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
            [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
            K_fic=K_tzx+K_tzy+K_tzbar;
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);

        case "DKMQ24 TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "DKMQ24N TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24N(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKMQ20" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKMQ20N" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20N(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKMQ20 AVG" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ20_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "DKMQ24 TZ0" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Ds;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKMQ24(xyz_EL,mat,type_n,gs);
            [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
            [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
            [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
            [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
            K_fic=K_tzx+K_tzy+K_tzbar;
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);

        case "BKWA24 TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA24N TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap,rst] = B_BKWA24N(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA24N TZ REAL" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);



        case "BKWA24NS TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA20" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA20N" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA20NS" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA20S" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);

        case "BKWA24N TZ OLD" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N_OLD(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA24N TZ0" % experimental
            scaling.alpha=mat.Db*coef_fic(1);
            scaling.alphabar=mat.Ds*coef_fic(2);
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N(xyz_EL,mat,type_n,gs);
            [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);
            [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
            [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
            [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
            K_fic=K_tzx+K_tzy+K_tzbar;
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA24N FP TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap,rst] = B_BKWA24N_FP(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA24N AVG TZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap,rst] = B_BKWA24N(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);

            % CASE USING FODHIL MODIFICATION
        case "BKWA24 TZ F" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA24N TZ F" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap,rst] = B_BKWA24N(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA24NS TZ F" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
            [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA20 F" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA20N F" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA20NS F" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA20S F" % experimental
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);

        case "BKWA24N TZ T241215" % experimental
            scaling.alpha=coef_fic(1)*mat.Ds;
            scaling.alphabar=coef_fic(2)*mat.Ds;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];

            [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);

            [B_thtz] = B_TZ_241217(xyz_EL);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,gs,ndof);
        case "BKWA24N TZ AVG T241215" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_BKWA24N_AVG_T241215(xyz_EL,mat,type_n,n_avg_EL.');
            [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);


            [B_thtz] = B_TZ_241217(xyz_EL);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA24N TZ BATOZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;

            [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
            [K_EL]=shell_K_BKWA(mat,dA_recap,B,ndof);

            [B_thtz] = B_TZ_241217(xyz_EL);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA24NS TZ BATOZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;

            [B,dA_recap] = B_BKWA24NS_T241220(xyz_EL,mat,type_n);
            [K_EL]=shell_K_BKWA_S(mat,dA_recap,B,ndof);

            [B_thtz] = B_TZ_241217(xyz_EL);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA24NO TZ BATOZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;

            [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
            [K_EL]=shell_K_BKWA_O(mat,dA_recap,B,ndof);

            [B_thtz] = B_TZ_241217(xyz_EL);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "DKQ24 TZ BATOZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];

            [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
            %       [B,dA_recap] = B_DKQ24_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);

            [B_thtz] = B_TZ_241217(xyz_EL);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);

        case "MITC24 TZ BATOZ" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Db;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];

            [B,dA_recap] = B_MITC24(xyz_EL,mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);

            [B_thtz] = B_TZ_241217(xyz_EL);
            [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);



        case "BKWA24N TZ0 KATILI" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Ds;

            [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
            [K_EL]=shell_K_BKWA(mat,dA_recap,B,ndof);

            [Bx_thtz,By_thtz,Bbar_thtz] = B_TZ0_241217(xyz_EL,type_n);
            [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
            [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
            [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
            K_fic=K_tzx+K_tzy+K_tzbar;

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "BKWA24NS TZ0 KATILI" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Ds;

            [B,dA_recap] = B_BKWA24NS_T241220(xyz_EL,mat,type_n);
            [K_EL]=shell_K_BKWA_S(mat,dA_recap,B,ndof);

            [Bx_thtz,By_thtz,Bbar_thtz] = B_TZ0_241217(xyz_EL,type_n);
            [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
            [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
            [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
            K_fic=K_tzx+K_tzy+K_tzbar;

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "DKQ24 TZ0 KATILI" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Ds;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
            %       [B,dA_recap] = B_DKQ24_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
            [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);


            [Bx_thtz,By_thtz,Bbar_thtz] = B_TZ0_241217(xyz_EL,type_n);
            [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
            [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
            [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
            K_fic=K_tzx+K_tzy+K_tzbar;

            [K_EL]=K_EL+K_fic;
            [F_EL]=F_shell(dA_recap,fb,ndof);
        case "EXPERIMENT" % experimental
            scaling.alpha=coef_fic(1)*mat.Db;
            scaling.alphabar=coef_fic(2)*mat.Ds;
            r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
            [B,dA_recap] = DKMQ24_TZ0.calc_B(xyz_EL,mat,type_n,gs);
            [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = DKMQ24_TZ0.calc_B_fic(xyz_EL,mat,type_n,gs);
            [K_EL] = DKMQ24_TZ0.calc_K(mat,dA_recap,B,ndof);
            [K_tzx] = DKMQ24_TZ0.calc_K_fic(dA_recap,scaling.alpha,Bx_thtz);
            [K_tzy] = DKMQ24_TZ0.calc_K_fic(dA_recap,scaling.alpha,By_thtz);
            [K_tzbar] = DKMQ24_TZ0.calc_K_fic(dA_recap,scaling.alphabar,Bbar_thtz);
            K_fic=K_tzx+K_tzy+K_tzbar;
            [K_EL]=K_EL+K_fic;
            [F_EL]=DKMQ24_TZ0.calc_F(dA_recap,fb,ndof);

    end
    id_K=id_K(end)+(1:numel(idcol_K));
    Krow(id_K)=idrow_K(:);
    Kcol(id_K)=idcol_K(:);
    Kval(id_K)=K_EL(:);
    F1(index(:))=F1(index(:))+F_EL; %assign local force Fl into global force Fg

    %   rst_recap(i,:,:)=rst;

end
K=sparse(Krow,Kcol,Kval,ndof*size(node,1).',ndof*size(node,1).');

%% apply external force (node load)
F2=zeros(ndof*size(node,1),1);
for i=1:size(fn,1) %loop for Node force
    ni=fn(i,1);
    index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
    f=fn(i,2:end).'; %define local force for current NF
    F2(index)=F2(index)+f; %assign local force Fl into global force Fg
end

% apply external force (uniform distributed load)
F3=zeros(ndof*size(node,1),1);
for i=1:size(fd,1) %loop for Node force
    ni=fd(i,1:2);
    qd=fd(i,3:end).'; %define local force for current NF
    index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
    xyz_EL=node(ni,:); %get coordinate [x,y] list on selected element

    r = xyz_EL(2,:)-xyz_EL(1,:);
    d = sqrt(r*r.');          % Find the length of the side
    Fd = [d*qd/2 d*qd/2];        % Add x y force
    f=Fd(:);
    F3(index(:))=F3(index(:))+f; %assign local force Fl into global force Fg
end


F=F1+F2+F3;

%% apply boundary condition and prescribed displacement
u=zeros(size(K,1),1); % zero matrix of u
fixdof=zeros(size(BC,1),1); % zero matrix of fixdof
for i=1:size(BC,1)
    ni=BC(i,1);% nodal boundary condition
    nn1=BC(i,2); % dof boundary condition
    index=(ndof*(ni-1))+nn1; % get the index of dof
    u(index)=BC(i,3); % apply dof value on matrix u
    fixdof(i)=index; % store number dof on matrix fixdof
end
F=F-K*u; % apply prescribed displacement as force

%% calculate displacement
alldof=1:size(K,1); % all number of dof, depended by stiffness K size
freedof=setdiff(alldof,fixdof); % set difference to seek a freedof
Kr=K(freedof,freedof); Fr=F(freedof); % reduction of K and F
% check=condest(Kr);
ur=Kr\Fr; % calculate reducted u from reduction of K and F
u(freedof)=ur; % assign reducted u to u global

%% post calculation
%% calculate energy
phi=u.'*K*u; % calculate energy

%% calculate reaction
R=zeros(size(K,1),1);% zero matrix of Reaction, depended by stiffness K size
R(fixdof)=K(fixdof,alldof)*u(alldof)-F(fixdof); % calc. reaction (onnate)
% R1=K(freedof,fixdof).'*u(freedof); % irwan katili
% R2=K(fixdof,alldof)*u(alldof)-F(fixdof); % onnate

%% reshape result based on node style
u_node=reshape(u,ndof,[]).'; % displacement in node style
F_node=reshape(F,ndof,[]).'; % force in node style
R_node=reshape(R,ndof,[]).'; % reaction in node style


end