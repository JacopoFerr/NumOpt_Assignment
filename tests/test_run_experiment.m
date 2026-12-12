clear;
clc;

results = struct([]);

%% Common experiment configuration

config.n = 2;
config.start_type = 'suggested';
config.seed = NaN;
config.store_xseq = true;

%% Non-diagonal problem

problem = config_nondiag();

methods = {'modified_newton', 'truncated_newton'};
derivative_types = {'exact', 'fd_hess', 'fd_both'};

x0 = problem.x0(config.n);

for i = 1:length(methods)

    config.method = methods{i};
    params = default_params(config.method);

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

        if isempty(results)
            results = result;
        else
            results(end+1) = result;
        end

        fprintf('\n%s - %s - %s\n', ...
            result.problem, ...
            config.method, ...
            config.derivative_type);

        fprintf('Iterations: %d\n',result.iterations);
        fprintf('Final f: %.4e\n',result.fk);
        fprintf('Exact grad norm: %.4e\n', ...
            result.exact_gradnorm);
        fprintf('Converged: %d\n',result.converged);

    end

end

%% Diagonal problem

problem = config_diag();

methods = {'modified_newton', 'ncg_pr'};

config.derivative_type = 'exact';
config.h_grad = NaN;
config.h_hess = NaN;

x0 = problem.x0(config.n);

for i = 1:length(methods)

    config.method = methods{i};
    params = default_params(config.method);

    result = run_experiment( ...
        problem,config,params,x0);

    if isempty(results)
        results = result;
    else
        results(end+1) = result;
    end

    fprintf('\n%s - %s - %s\n', ...
        result.problem, ...
        config.method, ...
        config.derivative_type);

    fprintf('Iterations: %d\n',result.iterations);
    fprintf('Final f: %.4e\n',result.fk);
    fprintf('Exact grad norm: %.4e\n', ...
        result.exact_gradnorm);
    fprintf('Converged: %d\n',result.converged);


end

%% Save pilot experiment results

project_root = fileparts(which('setup_project'));

output_file = fullfile(project_root, ...
    'results', 'pilot_results.mat');

save(output_file,'results');

fprintf('\nSaved %d experiments.\n',numel(results));