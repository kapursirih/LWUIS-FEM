
function [Btz_full] = B_TZ_241217(x_n)

[n_corners_full]=shell_n_corner(x_n);
[Btz_full] = shell_Btz(n_corners_full);

end



