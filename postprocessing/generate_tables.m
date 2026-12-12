function T = generate_tables(results)
% Generate a summary table from experiment results.

N = numel(results);

% Preallocate table columns
problem = strings(N,1);
method = strings(N,1);
n = zeros(N,1);
derivative_type = strings(N,1);
start_type = strings(N,1);

h_grad = NaN(N,1);
h_hess = NaN(N,1);

fk = zeros(N,1);
gradnorm = zeros(N,1);
exact_gradnorm = zeros(N,1);

iterations = zeros(N,1);
kmax = zeros(N,1);
converged = false(N,1);
time = zeros(N,1);

%% Extract experiment data

for i = 1:N

    r = results(i);

    problem(i) = r.problem;
    method(i) = r.config.method;
    n(i) = r.config.n;

    derivative_type(i) = r.config.derivative_type;
    start_type(i) = r.config.start_type;

    h_grad(i) = r.config.h_grad;
    h_hess(i) = r.config.h_hess;

    fk(i) = r.fk;
    gradnorm(i) = r.gradnorm;
    exact_gradnorm(i) = r.exact_gradnorm;

    iterations(i) = r.iterations;
    kmax(i) = r.params.kmax;
    converged(i) = r.converged;
    time(i) = r.time;

end

%% Build summary table

T = table(problem,method,n,derivative_type, ...
    start_type,h_grad,h_hess,fk,gradnorm, ...
    exact_gradnorm,iterations,kmax,converged,time);

end