clear
clc
xt=@(alpha,bheta,R) [R*cos(alpha)*cos(bheta)]
yt=@(alpha,bheta,R) [R*sin(alpha)*cos(bheta)]
zt=@(alpha,bheta,R) [R*sin(bheta)]

N=@(s,t)[s t 1-s-t]


p=[1 0 0
0 1 0
0 0 1]

n=6
st_list=[0 0
         0.5 0
         1 0
         0.5 0.5
         0 1
         0 0.5
         1/3 1/3]



loop=0
for i=1:size(st_list,1)

    s=st_list(i,1)
    t=st_list(i,2)
    loop=loop+1
    pst(loop,:)=N(s,t)*p;
end
[alpha,bheta,r] = cart2sph(pst(:,1),pst(:,2),pst(:,3))


trisurf(delaunay(pst(:,1),pst(:,2)),pst(:,1),pst(:,2),pst(:,3))

loop=0; R=3
for i=1:size(alpha,1)
    %         loop=(i-1)*length(bheta)+j;
    loop=loop+1
    node(loop,:)=[xt(alpha(i),bheta(i),R)...
                   yt(alpha(i),bheta(i),R)...
                   zt(alpha(i),bheta(i),R)] 
end
hold on
trisurf(delaunay(node(:,1),node(:,2)),node(:,1),node(:,2),node(:,3))
axis equal
hold off