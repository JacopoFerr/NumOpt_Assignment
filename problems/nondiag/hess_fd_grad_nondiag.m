
function H = hess_fd_grad_nondiag(x,h)
% Centered finite difference approximation of the Hessian
% as the Jacobian of the exact gradient.
% Computational complexity: O(n).

n = length(x);

% Cyclic indexing
xp = [x(2:end); x(1)];
xm = [x(end); x(1:end-1)];

i = (1:n)';
ip = [2:n, 1]';
im = [n, 1:n-1]';

% Local expression of the exact gradient
gi = @(a,b,c) b - c.^2/10 - b.*a/5 + b.^3/50;

% Main diagonal: perturbation of x_i
d = (gi(xm,x+h,xp) - gi(xm,x-h,xp))/(2*h);

% Successor: perturbation of x_{i+1}
u = (gi(xm,x,xp+h) - gi(xm,x,xp-h))/(2*h);

% Predecessor: perturbation of x_{i-1}
l = (gi(xm+h,x,xp) - gi(xm-h,x,xp))/(2*h);

% Sparse Hessian assembly
H = sparse([i;i;i], [i;ip;im], [d;u;l], n,n);

% Enforce symmetry
H = (H + H')/2;

end
