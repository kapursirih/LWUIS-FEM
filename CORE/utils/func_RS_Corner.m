function RS=func_RS_Corner(nodemap,mesh_x,mesh_y,ndof,BCtype,BCtype_corner)
% NOTES/COMMENT
% this script convert boundary condition fromm BCtype style to matrix RS 
% style [node fixdof1 fixdof2 fixdof3...]. the BC convertion processing is 
% specialized for square shape. BCtype consist of side boundary condition 
% and corner node boundary condition
% VARIABLE
% nodemap : nodemap of square shape 
% mesh_x : meshing in x axis 
% mesh_y : meshing in y axis
% ndof : number of dof per element
% BCtype : boundary condition type matrix, style [fixdof1 fixdof2 fixdof3
%          ...], row index (bottom-left-up-right), 1 for fixed, 0 for free 
% BCtype_corner : boundary condition type matrix (for corner point) with 
%                 style [fixdof1 fixdof2 fixdof3], row index (bottom-left,
%                 top-left,top-right%bottom-right), 1 for fixed, 0 for free
% RS : boundary condition matrix style [node fixdof1, fixdof2, fixdof3]

%assigning BCtype value to RSmap matrix style
RSmap=zeros((mesh_x+1),(mesh_y+1),ndof);
for i=1:ndof
    if BCtype(1,i)==1
        RSmap(:,1,i)=BCtype(1,i); % bottom
    end
    if BCtype(2,i)==1
        RSmap(1,:,i)=BCtype(2,i); % left
    end
    if BCtype(3,i)==1
        RSmap(:,end,i)=BCtype(3,i); % top
    end
    if BCtype(4,i)==1
        RSmap(end,:,i)=BCtype(4,i); % right
    end
end

%assigning BCtype_corner value to RSmap matrix style
for i=1:ndof
    if BCtype_corner(1,i)==1
        RSmap(1,1,i)=BCtype_corner(1,i); % bottom-left
    end
    if BCtype_corner(2,i)==1
        RSmap(1,end,i)=BCtype_corner(2,i); % top-left
    end
    if BCtype_corner(3,i)==1
        RSmap(end,end,i)=BCtype_corner(3,i); % top - right
    end
    if BCtype_corner(4,i)==1
        RSmap(end,1,i)=BCtype_corner(4,i); % bottom - right
    end
end
RS=[nodemap(:) reshape(RSmap,[],ndof)]; % matrix with style [node fixdof1 fixdof2 fixdof3...]