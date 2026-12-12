function problem = config_diag()

problem.name = 'diag';

% Objective function and exact derivatives
problem.f = @f_diag;
problem.grad = @grad_diag;
problem.hess = @hess_diag;

% Finite difference approximations
problem.grad_fd = @grad_fd_diag;
problem.hess_fd_grad = @hess_fd_grad_diag;
problem.hess_fd = @hess_fd_diag;

% Suggested starting point
problem.x0 = @x0_diag;

end