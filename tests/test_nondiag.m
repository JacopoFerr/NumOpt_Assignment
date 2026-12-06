%% Setup
clear;
clc;

% Add project folders to MATLAB path
project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(project_root));

%% Test 1 - Analytical reference values

n = 2;
x = x0_nondiag(n);

f = f_nondiag(x)
g = grad_nondiag(x)
H = full(hess_nondiag(x))

%% Test 2 - Numerical validation of exact derivatives

% Reproducibility
rng(1);

% Test parameters
h = 1e-5;
dimensions = [2, 3, 10, 100];

for n = dimensions

    % Random test point
    x = randn(n, 1);

    % Exact derivatives
    g_exact = grad_nondiag(x);
    H_exact = hess_nondiag(x);

    % Numerical derivatives
    g_fd = zeros(n, 1);
    H_fd = zeros(n, n);

    for i = 1:n

        e = zeros(n, 1);
        e(i) = 1;

        % Gradient approximation
        g_fd(i) = (f_nondiag(x + h*e) ...
                 - f_nondiag(x - h*e)) / (2*h);

        % Hessian approximation
        H_fd(:, i) = (grad_nondiag(x + h*e) ...
                    - grad_nondiag(x - h*e)) / (2*h);

    end

    % Relative errors
    err_g = norm(g_exact - g_fd) ...
          / max(1, norm(g_exact));

    err_H = norm(H_exact - H_fd, 'fro') ...
          / max(1, norm(H_exact, 'fro'));

    % Symmetry check
    err_sym = norm(H_exact - H_exact', 'fro');

    % Display results
    fprintf('\nn = %d\n', n);
    fprintf('Gradient error:  %.3e\n', err_g);
    fprintf('Hessian error:   %.3e\n', err_H);
    fprintf('Symmetry error:  %.3e\n', err_sym);

end