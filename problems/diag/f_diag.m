function f = f_diag(x)
% Evaluate the A.2 objective function with diagonal Hessian.
%
% INPUTS:
% x = n-dimensional column vector.
%
% OUTPUTS:
% f = scalar value of the objective function.

    n = length(x);
    i = (1:n)';

    % Coefficients of the sine terms for p = 0, hence gamma_i = 1.
    a = 2 * ones(n, 1);
    a(end) = -(n - 1);

    % Separable objective function.
    f = sum(i .* (1 - cos(x)) + a .* sin(x));

end
