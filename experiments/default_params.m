function params = default_params(method)
% Initialize the optimization method parameters.

% Common parameters
params.kmax = 100;
params.tolgrad = 1e-6;
params.c1 = 1e-4;
params.rho = 0.5;
params.btmax = 50;

switch method

    case 'modified_newton'

        params.beta = 1e-3;
        params.tau_maxit = 100;

    case 'truncated_newton'

        params.fterms = @(k,g) min(0.5,sqrt(norm(g)));
        params.cg_maxit = 100;

    case 'ncg_pr'

        params.alpha0 = 1;
        params.restart = true;

        % Diagonal preconditioner (see run_experiment):
        %   'none'      : no preconditioning (plain PR-CG);
        %   'index'     : m_i = i, the scale factor of the i-th term;
        %   'hess_diag' : m_i = max(|H_ii(x_k)|, precond_floor), from the
        %                 Hessian diagonal (exact or FD, as the derivatives).
        params.precond = 'none';
        params.precond_floor = 1e-2;

    otherwise

        error('Unknown optimization method.');

end

end