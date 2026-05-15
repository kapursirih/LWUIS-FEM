%{
tht=pi()/2
node=[
  0 0
  1 0
  2 0
  0 1/2
  1 1/2
  2 1/2
  ]
node=trial(node,tht)
%}

function node_output=func_tranform_rot(node_input,tht)

node=node_input(:,1:2);

R_tht=[
  cos(tht) -sin(tht)
  sin(tht) cos(tht)];

rot_node=[R_tht*node.'].';

node_output=node_input;
node_output(:,1:2)=rot_node;



end


