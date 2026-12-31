function [h_grad, h_hess] = tuned_fd_diag(method, n, derivative_type)
% Selected finite difference steps for the diagonal problem A.2.
%
% INPUTS:
% method = 'modified_newton' or 'ncg_pr';
% n = problem dimension, one of 2, 1000, or 100000;
% derivative_type = 'exact', 'fd_hess', or 'fd_both'.
%
% OUTPUTS:
% h_grad = selected gradient step, or NaN when the exact gradient is used;
% h_hess = selected Hessian step, or NaN when the exact Hessian is used.
%
% Choices are based on results/fd_diag_run_fd_results.csv, using the exact
% gradient check with tolgrad = 1e-6. The uniform h_hess=1e-4 converged in
% fd_hess for both methods and all dimensions. The pair (1e-4,1e-4) is
% selected for fd_both: it is the only convergent pair at n=1000 and gives
% the smallest observed exact gradient norm at n=2 and n=100000. At
% n=100000 it does not converge with tolgrad=1e-6.

valid_methods = {'modified_newton', 'ncg_pr'};
valid_dimensions = [2, 1e3, 1e5];
valid_derivative_types = {'exact', 'fd_hess', 'fd_both'};

if ~ismember(method, valid_methods)
    error('Unknown method for the diagonal problem.');
end
if ~ismember(n, valid_dimensions)
    error('Unsupported dimension for the diagonal problem.');
end
if ~ismember(derivative_type, valid_derivative_types)
    error('Unknown derivative type.');
end

h_grad = NaN;
h_hess = NaN;

switch derivative_type

    case 'exact'
        % No finite difference steps are used.

    case 'fd_hess'
        % Use the exact gradient and approximate only the Hessian.
        h_hess = 1e-4;

    case 'fd_both'
        % Use the best tested pair for each method and dimension.
        h_grad = 1e-4;
        h_hess = 1e-4;

end

end
