clear;
clc;

%% Common configuration

config.n = 100000;
config.start_type = 'suggested';
config.seed = NaN;
config.store_xseq = false;

%% Non-diagonal problem

problem = config_nondiag();
x0 = problem.x0(config.n);

methods = {'modified_newton', 'truncated_newton'};
derivative_types = {'exact', 'fd_hess', 'fd_both'};

for i = 1:length(methods)

    config.method = methods{i};
    params = default_params(config.method);
    params.kmax = 10;

    for j = 1:length(derivative_types)

        config.derivative_type = derivative_types{j};

        config.h_grad = NaN;
        config.h_hess = NaN;

        switch config.derivative_type

            case 'fd_hess'
                config.h_hess = 1e-4;

            case 'fd_both'
                config.h_grad = 1e-4;
                config.h_hess = 1e-4;

        end

        result = run_experiment( ...
            problem,config,params,x0);

        fprintf('\n%s - %s\n', ...
            config.method,config.derivative_type);

        fprintf('Iterations: %d\n',result.iterations);
        fprintf('Final f: %.4e\n',result.fk);
        fprintf('Exact grad norm: %.4e\n', ...
            result.exact_gradnorm);
        fprintf('Converged: %d\n',result.converged);
        fprintf('Time: %.4f s\n',result.time);
        fprintf('Stored iterates: %d\n', ...
            numel(result.xseq));

        whos result

    end

end

%% Diagonal problem

problem = config_diag();

config.derivative_type = 'exact';
config.h_grad = NaN;
config.h_hess = NaN;

x0 = problem.x0(config.n);

methods = {'modified_newton', 'ncg_pr'};

for i = 1:length(methods)

    config.method = methods{i};

    params = default_params(config.method);
    params.kmax = 10;

    result = run_experiment( ...
        problem,config,params,x0);

    fprintf('\n%s - %s - exact\n', ...
        problem.name,config.method);

    fprintf('Iterations: %d\n',result.iterations);
    fprintf('Final f: %.4e\n',result.fk);
    fprintf('Exact grad norm: %.4e\n', ...
        result.exact_gradnorm);
    fprintf('Converged: %d\n',result.converged);
    fprintf('Time: %.4f s\n',result.time);
    fprintf('Stored iterates: %d\n', ...
        numel(result.xseq));

    whos result

end