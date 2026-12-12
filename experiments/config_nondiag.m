function problem = config_nondiag()

problem.name = 'nondiag';

% Objective function and exact derivatives
problem.f = @f_nondiag;
problem.grad = @grad_nondiag;
problem.hess = @hess_nondiag;

% Finite difference approximations
problem.grad_fd = @grad_fd_nondiag;
problem.hess_fd_grad = @hess_fd_grad_nondiag;
problem.hess_fd = @hess_fd_nondiag;

% Suggested starting point
problem.x0 = @x0_nondiag;

end