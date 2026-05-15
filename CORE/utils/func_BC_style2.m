function out=func_BC_style2(in)
% LAST UPDATE ON 13/03/2025 CREATED BY SUSILO WIDYATMOKO
% change j to start from 1, so it will better for visual consistency loop style
%
% NOTES/COMMENT
% function script berfungsi untuk mengubah bentuk style boundary condition
% [node dof1 dof2 dof3….] (1 artinya dof dikunci, 0 artinya terbebaskan)
% menjadi bentuk style boundary condition [node dofposition value] (value
% artinya dof dipaksakan memiliki value=0)
%
% VARIABLE
% in : matrix BC style [node fixdof1 fixdof2 fixdof3...]
% out : matrix BC's default style [IDnode IDdof, Value_dof]

loop=0; % start loop from zero
out=zeros(size(in,1)*(size(in,2)-1),3); % zero matrix (node x dof, 3)
for i=1:size(in,1) % loop for node
  for j=1:size(in,2)-1 % loop for dof
    if in(i,j+1)==1 % condition for style input [node, dof_i==1]
      loop=loop+1;
      out(loop,:)=[in(i,1) j 0]; % style output [node,dof,value]
    end
  end
end
out(out(:,1)==0,:)=[]; % delete unnecessary zero row
end