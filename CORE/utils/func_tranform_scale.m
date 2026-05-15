%{
scale=[0.5 2]
node=[
  0 0
  1 0
  2 0
  0 0.5
  1 0.5
  2 0.5
  ]
node=trial(node,scale)
%}

function node_output=func_tranform_scale(node_input,scale)

node=node_input(:,1:2);
R_scale=eye(size(node,2));
R_scale(1:length(scale),1:length(scale))=diag(scale);

scale_node=[R_scale*node.'].';


node_output=node_input;
node_output(:,1:2)=scale_node;



end


