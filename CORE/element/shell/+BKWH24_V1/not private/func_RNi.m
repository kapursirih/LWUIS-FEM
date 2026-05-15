
function [RNi]=func_RNi(nn)


% matrix RN (sz: 3x3x4)
RNi=zeros(3,3,4); sz=zeros(1,4);
RNi(:,1,:)=[sz ;-nn(3,:); nn(2,:)];
RNi(:,2,:) =[nn(3,:); sz; -nn(1,:)];
RNi(:,3,:)=[-nn(2,:); nn(1,:); sz];

end