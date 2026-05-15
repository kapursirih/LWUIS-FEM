function F=assemble_Fn(alldof, input_node,input_force)
% DESCRIPTION
% assemble the Force matrix from the point force data
% INPUT
% alldof : sum of DOF on the system matrix
% input_node : number of input node which the force point located
% input_force : force point data

%  checking for the consistency
ndof=size(input_force,2); % number of input force DOF
if mod(alldof, ndof) ~= 0
    text='system DOF (%d) is not consistent with input force DOF (%d).'
    error(text, alldof, ndof);
end

% assemble global force matrix
F=zeros(alldof,1); % force matrix
for i=1:size(input_node,1) %loop for node of force
    ni=input_node(i,:); % input of force's node
    ID=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2)); % dof ID of the node.
    Fi=input_force(i,:).'; % prepare the force (column data)
    F(ID)=F(ID)+Fi(:); % assemble the force
end
end