%% Finite difference tests - Diagonal problem A.2
%
% Test 1 - Accuracy:
% Compare approximate and exact derivatives using absolute errors
% for different n and h.
%
% Test 2 - Scalability:
% Measure computational times for increasing problem dimensions.


%% Setup

clear;
clc;
rng(1); % Random seed for reproducibility

% Finite difference step sizes
h_values = [1e-4, 1e-8, 1e-12];


%% Test 1 - Accuracy of finite differences

% Problem dimensions
n_values = [2, 3, 10, 100];

fprintf('\nTEST 1 - FD accuracy\n');

% Display the table header
fprintf('%6s %10s %15s %15s %15s\n','n','h','Grad error','H from grad','H from f');

for n = n_values

    % Generate a random test point
    x = randn(n,1);

    % Compute the exact gradient and Hessian diagonal
    g = grad_diag(x);
    hess = hess_diag(x);

    % Study the effect of different step sizes
    for h = h_values

        % Approximate the gradient from the objective function
        grad_fd = grad_fd_diag(x,h);

        % Approximate the Hessian diagonal from the exact gradient
        hess_fd_grad = hess_fd_grad_diag(x,h);

        % Approximate the Hessian diagonal from the objective function
        hess_fd = hess_fd_diag(x,h);

        % Compute absolute errors with respect to exact derivatives
        err_grad = norm(grad_fd-g);
        err_hess_grad = norm(hess_fd_grad-hess);
        err_hess = norm(hess_fd-hess);

        % Display approximation errors
        fprintf('%6d %10.0e %15.4e %15.4e %15.4e\n',n,h,err_grad,err_hess_grad,err_hess);

    end
end


%% Test 2 - Scalability

fprintf('\nTEST 2 - Computational time\n');

% Large problem dimensions and fixed step size
n_values = [1e4, 1e5, 1e6];
h = 1e-4;

% Display the table header
fprintf('%8s %15s %15s %15s\n','n','Grad FD (s)','Hgrad FD (s)','Hf FD (s)');

for n = n_values

    % Generate a random test point
    x = randn(n,1);

    % Measure the execution time of each approximation
    t_grad = timeit(@() grad_fd_diag(x,h));
    t_hess_grad = timeit(@() hess_fd_grad_diag(x,h));
    t_hess = timeit(@() hess_fd_diag(x,h));

    % Display execution times in seconds
    fprintf('%8d %15.4e %15.4e %15.4e\n',n,t_grad,t_hess_grad,t_hess);

end
 