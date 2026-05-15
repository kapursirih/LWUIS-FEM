%{
input='0j'
t1_forced=trial(input)
%}
function t1_forced=trial(input)

switch input
  case {'0i','0',0}; t1_forced=[1 0 0].';
  case '0j'; t1_forced=[0 1 0].';
  case '0k'; t1_forced=[0 0 1].';
end

end