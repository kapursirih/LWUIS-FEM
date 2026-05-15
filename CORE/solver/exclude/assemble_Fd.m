function F=assemble_Fd(alldof, input_node,input_force, coord)
% DESCRIPTION
% assemble the Force matrix from the distributed force between 2 nodes
% INPUT
% alldof : sum of DOF on the system matrix
% input_node : number of input node which the force point located
% input_force : force point data
% coord

%  checking for the consistency
ndof=size(input_force,2); % number of input force DOF
if mod(alldof, ndof) ~= 0
    text='system DOF (%d) is not consistent with input force DOF (%d).'
    error(text, alldof, ndof);
end

% apply external force (uniform distributed load)
F=zeros(alldof,1); % force matrix
for i=1:size(input_force,1) %loop for nodes of force
    ni=input_node(i,:); %node of force
    qi=input_force(i,:).'; % uniform force
    ID=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2)); % index
    vi=coord(ni,:); % vector of 2 coordinates
    dLi = norm(vi(2,:)-vi(1,:));  % distance of 2 coordinates
    Fi=1/2*qi*dLi*[1 1]; % node force equivalent of 2 nodes
    F(ID(:))=F(ID(:))+Fi(:); % assemble force
end

end