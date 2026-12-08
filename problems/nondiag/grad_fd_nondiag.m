
function g = grad_fd_nondiag(x,h)
% Centered finite difference approximation of the gradient.
% Exploits the cyclic summation structure of the function.
% Computational complexity: O(n).

% Cyclic indexing
xp = [x(2:end); x(1)];
xm = [x(end); x(1:end-1)];

% Positive perturbation of x_i
ri_plus = x + h - xp.^2/10;
rim_plus = xm - (x+h).^2/10;

% Negative perturbation of x_i
ri_minus = x - h - xp.^2/10;
rim_minus = xm - (x-h).^2/10;

% Centered finite differences
g = (ri_plus.^2 + rim_plus.^2 ...
    - ri_minus.^2 - rim_minus.^2)/(4*h);

end
