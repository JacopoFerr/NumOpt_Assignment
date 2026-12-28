function params = tuned_params_diag(method, n)
% Validated parameters for the diagonal Hessian problem.
%
% INPUTS:
% method = 'modified_newton' or 'ncg_pr';
% n = dimension of the problem (all the choices below hold for
%     n = 2, 1000, 100000).
%
% OUTPUTS:
% params = default_params(method), with only the changes listed below.

switch method

    case 'modified_newton'

        % Default parameters converge for n = 2, 1000, 100000.
        params = default_params(method);

    case 'ncg_pr'

        % Default parameters, plus a diagonal preconditioner.
        % Without it, the CG does not converge for n >= 1000: the Hessian
        % at the minimum has condition number ~0.63*n, because the i-th
        % term of f is multiplied by i. Preconditioning with the Hessian
        % diagonal rescales the variables (condition number ~1).
        params = default_params(method);
        params.precond = 'hess_diag';

    otherwise

        error('Unknown optimization method.');

end

end
