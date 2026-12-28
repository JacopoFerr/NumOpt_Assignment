function result = run_experiment(problem,config,params,x0)
% Run a single optimization experiment.

%% Validate experiment inputs

% Check starting point
if ~iscolumn(x0) || length(x0) ~= config.n
    error('Starting point has incompatible dimensions.');
end

if any(~isfinite(x0))
    error('Starting point contains non-finite values.');
end

% Check problem-method compatibility
switch problem.name

    case 'nondiag'

        valid_methods = {'modified_newton', ...
                         'truncated_newton'};

    case 'diag'

        valid_methods = {'modified_newton', ...
                         'ncg_pr'};

    otherwise

        error('Unknown problem.');

end

if ~ismember(config.method,valid_methods)
    error('Method not allowed for the selected problem.');
end

% Check finite difference steps
valid_h = [1e-12, 1e-8, 1e-4];

if strcmp(config.derivative_type,'fd_both')

    if ~ismember(config.h_grad,valid_h)
        error('Invalid gradient FD step.');
    end

end

if ~strcmp(config.method,'ncg_pr') && ...
        ismember(config.derivative_type,{'fd_hess','fd_both'})

    if ~ismember(config.h_hess,valid_h)
        error('Invalid Hessian FD step.');
    end

end

% Check starting point type
if ~ismember(config.start_type,{'suggested','random'})
    error('Unknown starting point type.');
end

%% Select objective function and derivatives

f = problem.f;

switch config.derivative_type

    case 'exact'

        gradf = problem.grad;
        Hessf = problem.hess;

    case 'fd_hess'

        gradf = problem.grad;
        Hessf = @(x) problem.hess_fd_grad(x,config.h_hess);

    case 'fd_both'

        gradf = @(x) problem.grad_fd(x,config.h_grad);
        Hessf = @(x) problem.hess_fd(x,config.h_hess);

    otherwise

        error('Unknown derivative type.');

end

%% Select and run the optimization method

store_xseq = config.store_xseq;

switch config.method

    case 'modified_newton'

        [xk,fk,gradnorm,k,xseq,btseq,info] = ...
            modified_newton_bcktrck( ...
                x0,f,gradf,Hessf, ...
                params.kmax, ...
                params.tolgrad, ...
                params.c1, ...
                params.rho, ...
                params.btmax, ...
                params.beta, ...
                params.tau_maxit, ...
                store_xseq);

    case 'truncated_newton'

        [xk,fk,gradnorm,k,xseq,btseq,info] = ...
            truncated_newton_bcktrck( ...
                x0,f,gradf,Hessf, ...
                params.kmax, ...
                params.tolgrad, ...
                params.c1, ...
                params.rho, ...
                params.btmax, ...
                params.fterms, ...
                params.cg_maxit, ...
                store_xseq);

    case 'ncg_pr'

        % Diagonal preconditioner M = diag(m(x))
        switch params.precond
            case 'none'
                precond = [];
            case 'index'
                % m_i = i: fixed scaling of the variables
                m_index = (1:length(x0))';
                precond = @(x) m_index;
            case 'hess_diag'
                % m_i = |H_ii(x)|, bounded away from zero. Hessf is the
                % exact or the FD Hessian diagonal, as derivative_type.
                precond = @(x) max(abs(Hessf(x)), params.precond_floor);
            otherwise
                error('Unknown preconditioner.');
        end

        [xk,fk,gradnorm,k,xseq,btseq,info] = ...
            ncg_pr_bcktrck( ...
                x0,f,gradf, ...
                params.alpha0, ...
                params.kmax, ...
                params.tolgrad, ...
                params.c1, ...
                params.rho, ...
                params.btmax, ...
                params.restart, ...
                store_xseq, ...
                precond);

    otherwise

        error('Unknown optimization method.');

end

%% Collect experiment results

% Experiment identification
result.problem = problem.name;
result.config = config;
result.params = params;

% Starting and final points
result.x0 = x0;
result.xk = xk;

% Numerical results
result.fk = fk;
result.gradnorm = gradnorm;
result.exact_gradnorm = norm(problem.grad(xk));
result.iterations = k;

% Termination and computational time
result.converged = info.converged;
% With FD gradients the method stops when the APPROXIMATED gradient is
% small: converged_exact judges convergence on the EXACT gradient and is
% the flag to use in the tables.
result.converged_exact = result.exact_gradnorm < params.tolgrad;
result.flag = info.flag;
result.time = info.time;

% Iteration history
result.xseq = xseq;
result.btseq = btseq;
result.info = info;
end