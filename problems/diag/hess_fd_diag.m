function d = hess_fd_diag(x,h)
% Centered finite difference approximation of the A.2 Hessian diagonal
% using only function contributions.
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

    % Coefficients of the sine terms for p = 0, hence gamma_i = 1.
    a = 2 * ones(n, 1);
    a(end) = -(n - 1);

    % Vector of separate objective contributions, without summation.
    phi = @(z) i .* (1 - cos(z)) + a .* sin(z);

    % Pure second-order differences. Mixed entries are zero by separability.
    d = (phi(x+h) - 2*phi(x) + phi(x-h))/h^2;

end
