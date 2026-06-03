% 1. Evaluate covariant directional vectors xr, xs (Eqs. 30, 32) 
xi_I = [-1; 1; 1; -1]; 
eta_I = [-1; -1; 1; 1]; 

xr = 0.25 * (xi_I.' * xp); % [1x3] 
xs = 0.25 * (eta_I.' * xp); % [1x3]

% 1. Create 3x2 matrix of covariant column vectors
% (Assuming xr and xs are 1x3 row vectors in your code)
J = [xr.', xs.']; 

% 2. Calculate the 2x2 Metric Tensor
G = J.' * J; 

% 3. Calculate Contravariant Matrix (M = J * inv(G))
% In MATLAB, using the slash operator (/) is faster and safer than inv()
M = J / G; 

% Extract the contravariant vectors (as 1x3 row vectors)
mr = M(:, 1).';
ms = M(:, 2).'; 

xd = 0.25 * ((xi_I .* eta_I).' * xp);       % [1x3]
cr = mr * xd.'; 
cs = ms * xd.';
d_val = cr^2 + cs^2 - 1;

aA = (cr * (cr - 1)) / (2 * d_val); 
aB = (cr * (cr + 1)) / (2 * d_val); 
aC = (cs * (cs - 1)) / (2 * d_val); 
aD = (cs * (cs + 1)) / (2 * d_val); 
aE = (2 * cr * cs) / d_val;
