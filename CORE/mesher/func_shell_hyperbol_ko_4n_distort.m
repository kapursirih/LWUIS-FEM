%{
L=1
t=0.001
N=4
ndof=6
RStype=[
  1 0 0 0 0 0
  0 1 0 0 0 1
  0 0 1 0 1 0
  0 0 0 1 0 0]
[nodeID,node,EL,RS,RSmap,norm]=trial(L,N,RStype,ndof);

figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(30,30); axis equal; 
plot1.FaceColor='none';
xlabel('x-axis')
ylabel('y-axis')
zlabel('z-axis')

hold on
quiver3(node(:,1),node(:,2),node(:,3),norm(:,1),norm(:,2),norm(:,3))
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,2),RS(:,3)*0,RS(:,4)*0)
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3),RS(:,4)*0)
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3)*0,RS(:,4))
hold off

% gap=1/100*L
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
% xlim([0 500])
% ylim([0 500])
% xticks(0:100:500)
% yticks(0:100:500)

% n = get(gcf,'Number')
% figname=strcat('figure',num2str(n))
% print(figname,'-dpng')
%}

function [nodeID,node,EL,RS,RSmap,norm]=func_shell_hyperbol_ko_4n_distort(L,mesh_x,RStype,ndof)
% generate hyperbolic paraboloid with reference ko et al
% DABC corner point are cyclic rotation from D(-a,-b) A(a,-b) B(a,b) C(-a,b)
% half model only take part from D(0,-b) A(a,-b) B(a,b) C(0,b)

%%  anonymous functions
z=@(x,y) y.^2-x.^2;
% N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
% P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
% dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
% dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
% dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
% dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
n=@(x,y) [2.*x -2.*y 1.+x.*0]./((-2.*x).^2+(2*y).^2.+1).^0.5;

%%  general properties
m=0.5; % modifier: 1 for full model, 1/2 for half model
mesh_y=mesh_x/m; % mesh on y axis
a=L/2; % length of a side(x-axis)
b=L; % length of b side (y-axis)

%% generate node and normal vector
[nodeID,node_rectang,~,~,~,~]=func_platsq_4n_distort_incr_var1(ndof,mesh_x,mesh_y,a,b,RStype); % generate square distorted mesh

% translate center coord to (0,b/2)
X=node_rectang(:,1); % x-coordinate
Y=node_rectang(:,2)-b/2; % y-coordinate

node=[X Y z(X,Y)]; % generate node
norm=n(node(:,1),node(:,2)); % generate normal vector
% norm_node=reshape(norm,mesh_x+1,mesh_y+1,3);

%% generate element
EL=zeros(mesh_x*mesh_y,4);
loop=0;
for j=1:mesh_y
    for i=1:mesh_x
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

%% generate restrain
RSmap=zeros([size(nodeID),ndof]);
for i=1:ndof 
    if RStype(1,i)==1
        RSmap(:,1,i)=RStype(1,i); % bottom
    end
    if RStype(2,i)==1
        RSmap(end,:,i)=RStype(2,i); % right
    end
    if RStype(3,i)==1
        RSmap(:,end,i)=RStype(3,i); % up
    end
    if RStype(4,i)==1
        RSmap(1,:,i)=RStype(4,i); % left
    end
end
RS=[nodeID(:) reshape(RSmap,[],ndof)];
end