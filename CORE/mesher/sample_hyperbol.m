%   type_EL='DKMQ24';
  L=1;
  mesh=8
  
RStype=[
  1 1 1 1 1 1 %DA
  0 0 0 0 0 0 %AB
  0 0 0 0 0 0 %BC
  1 0 0 0 1 1]; %CD   symmetry side on half model
  ndof=6;

  % for half model
  [IDmap,node,EL,RS,RSmap]=func_platsq_4n_hyperbol_V2(L,mesh,RStype,ndof);
 
  
  RStype=[
  1 1 1 1 1 1 %DA
  0 0 0 0 0 0 %AB
  0 0 0 0 0 0 %BC
  0 0 0 0 0 0]; %CD   symmetry side on half model
  
  % for full model
    [IDmap,node,EL,RS,RSmap]=func_platsq_4n_hyperbol_full(L,mesh,RStype,ndof);
