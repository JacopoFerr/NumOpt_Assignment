%% Basic tests - Diagonal problem A.2
%
% Test 1 - Analytical validation at x = 0.
% Test 2 - Analytical validation at the starting point.

%% Setup

clear;
clc;

n = 3;
tol = 1e-10;


%% Test 1 - Evaluation at x = 0

x = zeros(n,1);

f = f_diag(x);
g = grad_diag(x);
H = hess_diag(x);

% Analytical reference values
f_ref = 0;
g_ref = [2; 2; -2];
H_ref = [1; 2; 3];

% Check the computed values
assert(abs(f-f_ref) < tol);
assert(norm(g-g_ref) < tol);
assert(norm(H-H_ref) < tol);

fprintf('Test 1 passed.\n');

disp('Function value:');
disp(f);

disp('Gradient:');
disp(g);

disp('Hessian diagonal:');
disp(H);


%% Test 2 - Evaluation at the starting point

x = x0_diag(n);

% Check the starting point
assert(isequal(x,[1; 1; 1]));

f = f_diag(x);
g = grad_diag(x);
H = hess_diag(x);

% Analytical reference values
f_ref = 6*(1-cos(1)) + 2*sin(1);

g_ref = [sin(1) + 2*cos(1);
         2*sin(1) + 2*cos(1);
         3*sin(1) - 2*cos(1)];

H_ref = [cos(1) - 2*sin(1);
         2*cos(1) - 2*sin(1);
         3*cos(1) + 2*sin(1)];

% Check output dimensions
assert(isscalar(f));
assert(isequal(size(g),[n,1]));
assert(isequal(size(H),[n,1]));

% Check the computed values
assert(abs(f-f_ref) < tol);
assert(norm(g-g_ref) < tol);
assert(norm(H-H_ref) < tol);

fprintf('Test 2 passed.\n');

disp('Function value:');
disp(f);

disp('Gradient:');
disp(g);

disp('Hessian diagonal:');
disp(H);

fprintf('\nAll basic tests passed.\n');