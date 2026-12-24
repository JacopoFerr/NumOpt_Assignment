%% run_exact.m - Assignment 1.1, point 3
%
% Runs every method on its assignment function, from the suggested
% starting point and with EXACT derivatives, for n = 2, 10^3, 10^5.
%
% Parameters: get_params uses tuned_params_nondiag / tuned_params_diag
% (method, n) when they exist, otherwise default_params(method).
%
% Output: results/exact_results.mat, containing
%     results = struct array with one element per run (see run_experiment);
%     failed  = cell array with the runs stopped by an error.

clear;
clc;
setup_project();

%% Experiment list

n_values = [2, 1e3, 1e5];

% Each row: problem name, methods used for that problem.
experiments = { ...
    'nondiag', {'modified_newton', 'truncated_newton'}; ...
    'diag',    {'modified_newton', 'ncg_pr'}};

%% Run all the experiments

results = struct([]);
failed = {};
t_start = tic;

for p = 1:size(experiments, 1)

    problem = feval(['config_', experiments{p, 1}]);
    methods = experiments{p, 2};

    for m = 1:numel(methods)
        for n = n_values

            % Experiment configuration
            config.method = methods{m};
            config.n = n;
            config.derivative_type = 'exact';
            config.start_type = 'suggested';
            config.h_grad = NaN;
            config.h_hess = NaN;
            config.seed = NaN;
            config.store_xseq = (n == 2);

            % Parameters (tuned if available, otherwise default)
            params = get_params(problem.name, config.method, n);

            % Starting point
            x0 = problem.x0(n);

            % Run experiment (an error stops only this run, not the loop)
            try
                result = run_experiment(problem, config, params, x0);
            catch ME
                failed(end+1, :) = {problem.name, config, ME.message};
                fprintf('%-8s %-17s n=%-7d ERROR: %s\n', ...
                    problem.name, config.method, n, ME.message);
                continue;
            end

            % Convergence judged on the EXACT gradient
            result.converged_exact = ...
                result.exact_gradnorm < params.tolgrad;

            if isempty(results)
                results = result;
            else
                results(end+1) = result;
            end

            fprintf(['%-8s %-17s n=%-7d iters=%4d  ', ...
                     '||g_exact||=%.2e  conv=%d  t=%.3fs\n'], ...
                problem.name, config.method, n, result.iterations, ...
                result.exact_gradnorm, result.converged_exact, result.time);

        end
    end
end

%% Save the results

project_root = fileparts(which('setup_project'));
output_file = fullfile(project_root, 'results', 'exact_results.mat');
save(output_file, 'results', 'failed');

fprintf('\n%d runs completed, %d failed, total time %.1f s.\n', ...
    numel(results), size(failed, 1), toc(t_start));
fprintf('Saved to %s\n', output_file);
