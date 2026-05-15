a=0.5
b=0.5
mesh=8
RStype=[
  1 1 1 1 1 1 %DA
  0 0 0 0 0 0 %AB
  0 0 0 0 0 0 %BC
  1 0 0 0 1 1] %CD   symmetry side on half model
ndof=6

[nodeID,node,EL,RS,RSmap]=func_platsq_4n_hyperbol_V2(a,mesh,RStype,ndof)


trisurf(EL,node(:,1),node(:,2),node(:,3)); hold on
quiver3(node(:,1),node(:,2),node(:,3),RS(:,1+1)*1,RS(:,1+2)*0,RS(:,1+3)*0); 
quiver3(node(:,1),node(:,2),node(:,3),RS(:,1+1)*0,RS(:,1+2)*1,RS(:,1+3)*0);
quiver3(node(:,1),node(:,2),node(:,3),RS(:,1+1)*0,RS(:,1+2)*0,RS(:,1+3)*1); hold off
axis equal