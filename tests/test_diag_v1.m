%% Setup
clear;
clc;

%% Basic tests for the diagonal function (A.2)
%
% The aim of this script is to check the implementation
% of the objective function, its exact gradient, its
% exact Hessian and the starting point.
%
% Two problem dimensions are considered:
% n = 2   : small problem, useful for manual verification;
% n = 100 : larger problem, useful to check implementation
%           for a higher dimension.

dimensions = [2, 10];

% Numerical tolerance for analytical comparisons.
tol = 1e-10;

for n = dimensions

    fprintf('\nDimension n = %d\n', n);

    %% Test 1 - Evaluation at the starting point

    fprintf('\n--- TEST 1 ---\n');

    % Generate the starting point.
    x = x0_diag(n);

    % Evaluate the implemented functions.
    f = f_diag(x);
    g = grad_diag(x);
    H = hess_diag(x);

    % Check the starting point.
    assert(isequal(size(x), [n, 1]));
    assert(all(x == 1));

    % Check the dimensions of the outputs.
    assert(isscalar(f));
    assert(isequal(size(g), [n, 1]));
    assert(isequal(size(H), [n, 1]));

    % Check that the computed values are finite.
    assert(isfinite(f));
    assert(all(isfinite(g)));
    assert(all(isfinite(H)));

    % Display the computed values.
    disp('Starting point:');
    disp(x);

    disp('Function value:');
    disp(f);

    disp('Gradient:');
    disp(g);

    disp('Hessian diagonal:');
    disp(H);

    % Display the full Hessian only for n = 2.
    if n == 2
        disp('Hessian matrix:');
        disp(diag(H));
    end

    fprintf('Test 1 passed.\n');

    %% Test 2 - Analytical validation at x = 0

    fprintf('\n--- TEST 2 ---\n');

    % Define the test point.
    x = zeros(n, 1);

    % Evaluate the implemented functions.
    f = f_diag(x);
    g = grad_diag(x);
    H = hess_diag(x);

    % Expected analytical values.
    f_ref = 0;

    g_ref = [2 * ones(n-1, 1); -(n-1)];

    H_ref = (1:n)';

    % Display the test point.
    disp('Test point:');
    disp(x);

    % Display computed and reference values.
    disp('Function [computed, reference]:');
    disp([f, f_ref]);

    disp('Gradient [computed, reference]:');
    disp([g, g_ref]);

    disp('Hessian diagonal [computed, reference]:');
    disp([H, H_ref]);

    % Compute the errors.
    err_f = abs(f - f_ref);
    err_g = norm(g - g_ref);
    err_H = norm(H - H_ref);

    % Display the errors.
    fprintf('Function error: %.3e\n', err_f);
    fprintf('Gradient error: %.3e\n', err_g);
    fprintf('Hessian error:  %.3e\n', err_H);

    % Check that the errors are below the tolerance.
    assert(err_f < tol, 'Incorrect function value');
    assert(err_g < tol, 'Incorrect gradient');
    assert(err_H < tol, 'Incorrect Hessian');

    fprintf('Test 2 passed.\n');

    %% Test 3 - Analytical validation at a non-zero point

    fprintf('\n--- TEST 3 ---\n');

    % Define a non-zero test point.
    x = ones(n, 1);

    % Evaluate the implemented functions.
    f = f_diag(x);
    g = grad_diag(x);
    H = hess_diag(x);

    % Expected analytical values.
    f_ref = n*(n+1)/2 * (1-cos(1)) + (n-1)*sin(1);

    g_ref = [(1:n-1)'*sin(1) + 2*cos(1);
             n*sin(1) - (n-1)*cos(1)];

    H_ref = [(1:n-1)'*cos(1) - 2*sin(1);
             n*cos(1) + (n-1)*sin(1)];

    % Display the test point.
    disp('Test point:');
    disp(x);

    % Display computed and reference values.
    disp('Function [computed, reference]:');
    disp([f, f_ref]);

    disp('Gradient [computed, reference]:');
    disp([g, g_ref]);

    disp('Hessian diagonal [computed, reference]:');
    disp([H, H_ref]);

    % Compute the errors.
    err_f = abs(f - f_ref);
    err_g = norm(g - g_ref);
    err_H = norm(H - H_ref);

    % Display the errors.
    fprintf('Function error: %.3e\n', err_f);
    fprintf('Gradient error: %.3e\n', err_g);
    fprintf('Hessian error:  %.3e\n', err_H);

    % Check that the errors are below the tolerance.
    assert(err_f < tol, 'Incorrect function value');
    assert(err_g < tol, 'Incorrect gradient');
    assert(err_H < tol, 'Incorrect Hessian');

    fprintf('Test 3 passed.\n');

end

fprintf('\nAll basic tests passed.\n');