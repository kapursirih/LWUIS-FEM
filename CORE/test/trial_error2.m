clear
clc
regmesh=4


xt=@(alpha,bheta,R) [R*cos(alpha)*cos(bheta)] %hemispherical x
yt=@(alpha,bheta,R) [R*sin(alpha)*cos(bheta)] % hemispherical y 
zt=@(alpha,bheta,R) [R*sin(bheta)] % hemishperical z
N_tri=@(s,t)[s t 1-s-t] % shape function for triangle
N_quad=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % shape function for quadrilateral

p=[1 0 0; 0 1 0; 0 0 1] %3-point tetrahedral

%generate tetrahedral vector unit on zone1
zone1=[0 0; 0.5 0; 1/3 1/3; 0 0.5] %zone1(atas)
zone2=[0.5 0; 1 0;0.5 0.5; 1/3 1/3]
zone3=[0 0.5; 1/3 1/3;  0.5 0.5; 0 1]




loop=0 %loop for generate alpha bheta (spherical coordinate)
for i=1:size(zone1,1)
        loop=loop+1
    s=zone1(i,1); t=zone1(i,2)
    pe(loop,:)=N_tri(s,t)*p;
end
[alpha,bheta,r] = cart2sph(pe(:,1),pe(:,2),pe(:,3))
%for ilustration
trisurf(delaunay(pe(:,1),pe(:,2)),pe(:,1),pe(:,2),pe(:,3)); hold on
axis equal

%generate tetrahedral mesh coordinate on zone1
[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1)); %isoparametric mesh point on zone1
loop=0 %loop for generate alpha bheta (spherical coordinate)
for i=1:(size(gs_x,1))
  for j=1:(size(gs_y,2))
loop=loop+1
    s=gs_x(i,j)
    t=gs_y(i,j)
    pst(loop,:)=N_quad(s,t)*pe;
  end
end
[alpha,bheta,r] = cart2sph(pst(:,1),pst(:,2),pst(:,3))
trisurf(delaunay(pst(:,1),pst(:,2)),pst(:,1),pst(:,2),pst(:,3)); hold on


%generate hemispherical mesh node
loop=0; R=1
for i=1:size(alpha,1)
    %         loop=(i-1)*length(bheta)+j;
    loop=loop+1
    node(loop,:)=[xt(alpha(i),bheta(i),R)...
                   yt(alpha(i),bheta(i),R)...
                   zt(alpha(i),bheta(i),R)] 
end
trimesh(delaunay(node(:,1),node(:,2)),node(:,1),node(:,2),node(:,3))



       
loop=0
for i=1:size(zone2,1)

    s=zone2(i,1)
    t=zone2(i,2)
    loop=loop+1
    pe(loop,:)=N_tri(s,t)*p;
end
[alpha,bheta,r] = cart2sph(pe(:,1),pe(:,2),pe(:,3))
hold on
trisurf(delaunay(pe(:,1),pe(:,2)),pe(:,1),pe(:,2),pe(:,3)) 
axis equal
hold off
[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1));


loop=0
for i=1:(size(gs_x,1))
  for j=1:(size(gs_y,2))
loop=loop+1
    s=gs_x(i,j)
    t=gs_y(i,j)
    pst(loop,:)=N_quad(s,t)*pe;
  end
end
[alpha,bheta,r] = cart2sph(pst(:,1),pst(:,2),pst(:,3))

hold on
trisurf(delaunay(pst(:,1),pst(:,2)),pst(:,1),pst(:,2),pst(:,3))
axis equal
hold off

loop=0; R=1
for i=1:size(alpha,1)
    %         loop=(i-1)*length(bheta)+j;
    loop=loop+1
    node(loop,:)=[xt(alpha(i),bheta(i),R)...
                   yt(alpha(i),bheta(i),R)...
                   zt(alpha(i),bheta(i),R)] 
end
hold on
trimesh(delaunay(node(:,1),node(:,2)),node(:,1),node(:,2),node(:,3))
axis equal
hold off


       
loop=0
for i=1:size(zone3,1)

    s=zone3(i,1)
    t=zone3(i,2)
    loop=loop+1
    pe(loop,:)=N_tri(s,t)*p;
end
[alpha,bheta,r] = cart2sph(pe(:,1),pe(:,2),pe(:,3))
hold on
trisurf(delaunay(pe(:,1),pe(:,2)),pe(:,1),pe(:,2),pe(:,3)) 
axis equal
hold off
[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1));


loop=0
for i=1:(size(gs_x,1))
  for j=1:(size(gs_y,2))
loop=loop+1
    s=gs_x(i,j)
    t=gs_y(i,j)
    pst(loop,:)=N_quad(s,t)*pe;
  end
end
[alpha,bheta,r] = cart2sph(pst(:,1),pst(:,2),pst(:,3))

hold on
trisurf(delaunay(pst(:,1),pst(:,2)),pst(:,1),pst(:,2),pst(:,3))
axis equal
hold off

loop=0; R=1
for i=1:size(alpha,1)
    %         loop=(i-1)*length(bheta)+j;
    loop=loop+1
    node(loop,:)=[xt(alpha(i),bheta(i),R)...
                   yt(alpha(i),bheta(i),R)...
                   zt(alpha(i),bheta(i),R)] 
end
hold on
trimesh(delaunay(node(:,1),node(:,2)),node(:,1),node(:,2),node(:,3))
axis equal
hold off




