
function H = hess_fd_nondiag(x,h)
% Centered finite difference approximation of the Hessian
% using only function contributions.
% Computational complexity: O(n).

n = length(x);

% Cyclic indexing
xp = [x(2:end); x(1)];
xm = [x(end); x(1:end-1)];

i = (1:n)';
ip = [2:n, 1]';

% Main diagonal: pure second-order differences

ri = x - xp.^2/10;
rim = xm - x.^2/10;

ri_plus = x + h - xp.^2/10;
rim_plus = xm - (x+h).^2/10;

ri_minus = x - h - xp.^2/10;
rim_minus = xm - (x-h).^2/10;

A = ri_plus.^2 + rim_plus.^2;
B = ri.^2 + rim.^2;
C = ri_minus.^2 + rim_minus.^2;

d = (A - 2*B + C)/(2*h^2);

% Off-diagonal elements: mixed centered differences

rpp = x + h - (xp+h).^2/10;
rpm = x + h - (xp-h).^2/10;
rmp = x - h - (xp+h).^2/10;
rmm = x - h - (xp-h).^2/10;

u = (rpp.^2 - rpm.^2 - rmp.^2 + rmm.^2)/(8*h^2);

% Sparse symmetric Hessian assembly
H = sparse([i;i;ip], [i;ip;i], [d;u;u], n,n);

end
