function d = hess_fd_grad_diag(x,h)
% Centered finite difference approximation of the A.2 Hessian diagonal
% as the Jacobian of the exact gradient.
% Computational complexity: O(n).
%
% INPUTS:
% x = n-dimensional column vector.
% h = positive scalar finite difference step.
%
% OUTPUTS:
% d = n-dimensional column vector containing the approximate Hessian diagonal.

    n = length(x);
    i = (1:n)';

    % Coefficients of the sine terms for p = 0.
    a = 2 * ones(n,1);
    a(end) = -(n-1);

    % Version 1: local expression of the exact gradient.
    gi = @(z) i .* sin(z) + a .* cos(z);

    d = (gi(x+h) - gi(x-h))/(2*h);

    % Version 2: using the external gradient function.
    % d = (grad_diag(x+h) - grad_diag(x-h))/(2*h);

end