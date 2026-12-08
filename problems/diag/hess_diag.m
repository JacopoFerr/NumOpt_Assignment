function d = hess_diag(x)
% Evaluate the diagonal of the exact Hessian of the A.2 objective function.
%
% INPUTS:
% x = n-dimensional column vector.
%
% OUTPUTS:
% d = n-dimensional column vector containing the Hessian diagonal.

    n = length(x);
    i = (1:n)';

    % Coefficients of the sine terms for p = 0, hence gamma_i = 1.
    a = 2 * ones(n, 1);
    a(end) = -(n - 1);

    % Exact Hessian diagonal. The off-diagonal entries are zero.
    d = i .* cos(x) - a .* sin(x);

end
