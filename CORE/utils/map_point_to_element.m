% % {
% sample of using function
clear
clc

input.point=[2,2]; %arbitrary point

input.node=[ % node coordinate
    0 0
    1 0
    3 0
    0 2
    1 2
    4 1
    0 6
    2 6
    3 5];
% input.node=[ % node coordinate
%     0 0
%     2 0
%     4 0
%     0 2
%     2 2
%     4 2
%     0 6
%     2 6
%     4 6];

input.EL=[ % element connectivity
    1 2 5 4
    2 3 6 5
    4 5 8 7
    5 6 9 8];
output=func(input);
%}


function output=func(input)
%% shape function
N=@(s,t) 1/4*[(1-s).*(1-t) (1+s).*(1-t) (1+s).*(1+t) (1-s).*(1+t)]; % linear shape function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
% P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
% dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
% dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];

node=input.node;
EL=input.EL;
point=input.point;
xp=point(1);
yp=point(2);
id=zeros(size(EL,1),1);
loop=0; % iteration counter number
st_ID=zeros(1,2);
ID=zeros(1,1);
lambda=0.5;
itermax=100;
for i=1:size(EL,1) % loop for each element
    x=node(EL(i,:),1); % get x-coordinate on element's nodes
    y=node(EL(i,:),2); % get y-coordinate on element's nodes
    xmin = min(x); xmax = max(x); ymin = min(y); ymax = max(y); % boundary box

    if xp < xmin || xp > xmax || yp < ymin || yp > ymax % skip looping if arbitrary point is locate at outside of boundary box
        continue; % Skip this element
    end

    id(i)=1; % mark the element if arbitrary point is inside of boundary box

    s=0; t=0; % try for [xi,eta]=[0,0]
     xc=mean(x);
     yc=mean(y);
     s=2*(xp-xc)/(xmax-xmin);
     t=2*(yp-yc)/(ymax-ymin);
     if s>1
         s=1;
     elseif s<-1
    s=-1;
     end
         if t>1
         t=1;
     elseif t<-1
    t=-1;
     end


    dst=[0;0]; % try for [dxi,deta]=[0,0]
    tol=10^-3; r=1; % tolerance and initial residual
    loop=loop+1; % increment of iteration counter number (just for log)
    iter=[0];

    while r>=tol % loop while residual greater than tolerance
        iter=iter+1;
        
        if iter >itermax
                        "divergence"
            break

        end

        
        iterr(i)=iter;
        s=s+lambda*dst(1); % update xi
        t=t+lambda*dst(2); % update eta
        Nst=N(s,t); % assign xi,eta into shape function
        rx=xp-Nst*x; ry=yp-Nst*y; % residual distance between updated xi,eta and arbitrary point
        J=[dN_s(t); dN_t(s)]*[x y]; % jacobian (delta [x,y] respect to delta [xi,eta])
        dst=J\[rx; ry]; % calculate [d_xi,d_eta] by invers jacobian and residual distance
        % if dst(1)>1 || dst(2)>1
        %     break
        % end
        r=sqrt(rx^2+ry^2); % resultant of residual distance


    end
    ID(loop)=i; % store the index of element number
    st_ID(loop,:)=[s,t]; %store the [xi,eta] of the element number
end
output.ID=ID;
output.st_ID=st_ID;







% %{
% test xi,eta on element index
for i=1:length(ID)
    x=node(EL(ID(i),:),1);
    y=node(EL(ID(i),:),2);
    s=st_ID(i,1);
    t=st_ID(i,2);
    test_coord(i,:)=[N(s,t)*x N(s,t)*y];
end
%}

% %{
% plot for checking
trisurf(EL,node(:,1),node(:,2),node(:,1)*0)
hold on
plot3(xp,yp,xp*0,'r.', 'MarkerSize', 10, 'LineWidth', 2)
plot3(test_coord(:,1),test_coord(:,2),test_coord(:,1)*0,'b.', 'MarkerSize', 3, 'LineWidth', 1)
hold off
%}



% ID_EL
% st_ID_EL
% test_coord

iterr
end