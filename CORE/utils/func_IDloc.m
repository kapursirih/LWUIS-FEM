%{
% mesh2x2 example
IDmap=reshape(1:(mesh+1)^2,[mesh+1,mesh+1])
typeloc='edge'
[maploc]=trial(IDmap,typeloc)
%}

function [maploc]=func_IDloc(IDmap,typeloc)

% default for square shape
% A,1: on the down-left node (first node)
% B,2: on the down-right node
% C,3: on the up-right node (last node)
% D,4: on the up-left node
% mid: on the mid node
% AB, down : all node on AB side (down side)
% CD, up : all node on CD side(up side)
% BC, right : all node on BC side (right side)
% DA, left : all node on DA side (left side)

switch typeloc
  case {'A','1','start'}
    maploc=IDmap(1);
  case {'B','2'}
    maploc=IDmap(end,1);
  case {'C','3','end'}
    maploc=IDmap(end);
  case {'D','4'}
    maploc=IDmap(1,end);
  case 'mid'
    maploc=(IDmap(end)+1)/2;
  case {'AB','down'}
    maploc=(IDmap(:,1));
  case {'BC','right'}
    maploc=(IDmap(end,:));
  case {'CD','up'}
    maploc=(IDmap(:,end));
  case {'DA','left'}
    maploc=(IDmap(1,:));
  case {'corner'}
    maploc(1,1)=IDmap(1);
    maploc(2,1)=IDmap(end,1);
    maploc(3,1)=IDmap(end);
    maploc(4,1)=IDmap(1,end);
  case {'edge'}
    maploc1=(IDmap(:,1));
    maploc2=(IDmap(end,:)).';
    maploc3=flip(IDmap(:,end));
    maploc4=flip(IDmap(1,:)).';
    maploc=[maploc1.' maploc2.' maploc3.' maploc4.'];
    case 'BC mid'
    pos=(size(IDmap,2)+1)/2;  
    maploc=IDmap(end,pos);  
        case 'CD mid'
    pos=(size(IDmap,1)+1)/2;  
    maploc=IDmap(pos,end);  
end
end