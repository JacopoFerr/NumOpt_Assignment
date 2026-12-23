function g = grad_fd_diag(x,h)
% Centered finite difference approximation of the A.2 gradient.
% Exploits separability. Computational complexity: O(n).
%
% INPUTS:
% x = n-dimensional column vector.
% h = positive scalar finite difference step.
%
% OUTPUTS:
% g = n-dimensional column vector containing the approximate gradient.

    n = length(x);
    i = (1:n)';

    % Coefficients of the sine terms for p = 0, hence gamma_i = 1.
    a = 2 * ones(n, 1);
    a(end) = -(n - 1);

    % Vector of separate objective contributions, without summation.
    phi = @(z) i .* (1 - cos(z)) + a .* sin(z);

    % Centered differences for all components simultaneously.
    g = (phi(x+h) - phi(x-h))/(2*h);

end
