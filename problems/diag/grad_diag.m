function g = grad_diag(x)
% Evaluate the exact gradient of the A.2 objective function.
%
% INPUTS:
% x = n-dimensional column vector.
%
% OUTPUTS:
% g = n-dimensional column vector containing the exact gradient.

    n = length(x);
    i = (1:n)';

    % Coefficients of the sine terms for p = 0, hence gamma_i = 1.
    a = 2 * ones(n, 1);
    a(end) = -(n - 1);

    % Exact gradient of the separable objective function.
    g = i .* sin(x) + a .* cos(x);

end
