function [Bsdlt]=func_Bsdlt(Bsgm)

% A_delta(eq.60) size=4x4
Adlt=-2/3*diag([1 1 1 1]);

  Bsdlt=Bsgm*Adlt;

end
