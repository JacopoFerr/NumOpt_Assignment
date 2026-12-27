function [h_grad, h_hess] = tuned_fd_nondiag(method, n, derivative_type)
% Validated finite difference steps for the non-diagonal problem.
%
% Selected after testing all 72 FD configurations with the
% suggested starting point.
% h = 1e-4 ensures convergence in all selected configurations.

switch derivative_type

    case 'exact'
        h_grad = NaN;
        h_hess = NaN;

    case 'fd_hess'
        h_grad = NaN;
        h_hess = 1e-4;

    case 'fd_both'
        h_grad = 1e-4;
        h_hess = 1e-4;

    otherwise
        error('Unknown derivative type.');

end

end