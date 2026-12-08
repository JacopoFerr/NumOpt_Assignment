
%% Setup

clear;
clc;
rng(1);

h_values = [1e-4, 1e-8, 1e-12];

%% Test 1 - Accuracy of finite differences

n_values = [2, 3, 10, 100];

fprintf('\nTEST 1 - FD accuracy\n');

fprintf('%6s %10s %15s %15s %15s\n', ...
    'n', 'h', 'Grad error', 'H from grad', 'H from f');

for n = n_values

    x = randn(n,1);

    % Exact derivatives
    g = grad_nondiag(x);
    H = hess_nondiag(x);

    for h = h_values

        % Approximated derivatives
        g_fd = grad_fd_nondiag(x,h);
        H_fd_grad = hess_fd_grad_nondiag(x,h);
        H_fd = hess_fd_nondiag(x,h);

        % Relative errors
        err_g = norm(g_fd-g)/max(1,norm(g));

        err_H_grad = norm(H_fd_grad-H,'fro') ...
            /max(1,norm(H,'fro'));

        err_H = norm(H_fd-H,'fro') ...
            /max(1,norm(H,'fro'));

        fprintf('%6d %10.0e %15.4e %15.4e %15.4e\n', ...
            n,h,err_g,err_H_grad,err_H);

    end
end

%% Test 2 - Symmetry and sparsity

fprintf('\nTEST 2 - Symmetry and sparsity\n');

n_values = [2, 3, 10, 100, 1000];
h = 1e-4;

fprintf('%6s %12s %12s %10s %10s %10s\n', ...
    'n', 'Sym Hgrad', 'Sym Hf', ...
    'NNZ Hgrad', 'NNZ Hf', 'Max NNZ');

for n = n_values

    x = randn(n,1);

    H_fd_grad = hess_fd_grad_nondiag(x,h);
    H_fd = hess_fd_nondiag(x,h);

    % Symmetry errors
    sym_grad = norm(H_fd_grad-H_fd_grad','fro');
    sym_f = norm(H_fd-H_fd','fro');

    % Maximum number of structural nonzeros
    max_nnz = min(3*n,n^2);

    fprintf('%6d %12.4e %12.4e %10d %10d %10d\n', ...
        n,sym_grad,sym_f, ...
        nnz(H_fd_grad),nnz(H_fd),max_nnz);

    assert(issparse(H_fd_grad));
    assert(issparse(H_fd));

    assert(sym_grad < 1e-12);
    assert(sym_f < 1e-12);

    assert(nnz(H_fd_grad) <= max_nnz);
    assert(nnz(H_fd) <= max_nnz);

end

fprintf('All structural checks passed.\n');

%% Test 3 - Scalability

fprintf('\nTEST 3 - Computational time\n');

n_values = [1000, 10000, 100000];
h = 1e-4;

fprintf('%8s %15s %15s %15s\n', ...
    'n', 'Grad FD (s)', 'Hgrad FD (s)', 'Hf FD (s)');

for n = n_values

    x = randn(n,1);

    t_grad = timeit(@() grad_fd_nondiag(x,h));

    t_H_grad = timeit(@() hess_fd_grad_nondiag(x,h));

    t_H = timeit(@() hess_fd_nondiag(x,h));

    fprintf('%8d %15.4e %15.4e %15.4e\n', ...
        n,t_grad,t_H_grad,t_H);

end
