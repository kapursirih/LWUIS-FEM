function [geom]=modulepost1_R3(FEM,geom,mat)
func_unpackStruct(FEM);
func_unpackStruct(geom);
func_unpackStruct(mat);


% NOTES/COMMMENT
% This module is calculating as follows:
% calculate Moment, and shear
% calculate bending curvature and shear curvature
%
% VARIABLE
% type_EL : type of element name ('DSQK','BAK-A','BAK-B')
% ndof    : number of degree of freedom
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]
% u       : displacement on dof style [dof1 dof2 dof3 ...]
% Hb      : bending strain - stress relationship matrix
% Hs      : shear strain - stress relationship matrix
% Dmat    : material constitutive matrix [Dm Dmb Db Ds]
% v       : poisson ratio

% generate moment and shear
N_node1=zeros(size(coord,1),3); % moment's node zero matrix
M_node1=zeros(size(coord,1),3); % moment's node zero matrix
T_node1=zeros(size(coord,1),2); % shear's node zero matrix
N_EL=zeros([size(node_conn),3]); % moment's element zero matrix
M_EL=zeros([size(node_conn),3]); % moment's element zero matrix
T_EL=zeros([size(node_conn),2]); % shear's element zero matrix
n_node1=zeros(size(coord,1),1); %node's count zero matrix
r=1; gs=[-r -r; r -r; r r; -r r];
for i=1:size(node_conn,1) %loop for sg assign to Sg (stress element matrix)
    ni=node_conn(i,:); %IDnodes on selected element
    xyz_EL=coord(ni,:); %get coordinate [x,y] list on selected element
    u_EL=reshape(U_node(ni,:).',[],1); % get DOF-style displacement on selected element
    norm_avg_EL=norm_avg(ni,:);
    norm_ril_EL=norm_ril(ni,:);
    switch name
        otherwise
            func_name = [name, '.Mm'];       % Build full function name
            fhandle = str2func(func_name);            % Convert to function handle
            [N,M,T] = fhandle(Hm,Hb,Hs,xyz_EL,norm_avg_EL,t1_def,u_EL);  % Call it
    end
    n_node1(ni,:)=n_node1(ni,:)+1; % nodecount of result (for averaging)
    N_node1(ni,:)=N_node1(ni,:)+N; % accumulating axial in the same node
    M_node1(ni,:)=M_node1(ni,:)+M; % accumulating moment in the same node
    T_node1(ni,:)=T_node1(ni,:)+T; % accumulating shear in the same node
end

N_node=N_node1./n_node1; % averaging moment based on nodecount
M_node=M_node1./n_node1; % averaging moment based on nodecount
T_node=T_node1./n_node1; % averaging shear based on nodecount

Chi_node=[Hb\M_node.'].'; % averaging curvature
Gm_node=[Hs\T_node.'].'; % averaging shear
Mp_node=func_sigpr(M_node); % calculate principal moment

geom=func_packStruct(geom,N_node,M_node,T_node,Chi_node,Gm_node,Mp_node);

end

