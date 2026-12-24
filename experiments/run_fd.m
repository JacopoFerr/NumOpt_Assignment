%% run_fd.m - Assignment 1.1, point 4
%
% Runs every method on its assignment function, from the suggested
% starting point, for n = 2, 10^3, 10^5, with Finite Differences:
%   - 'fd_hess': exact gradient, FD Hessian (Jacobian of the gradient);
%   - 'fd_both': FD gradient, FD Hessian (from function values only).
% Steps h in {1e-12, 1e-8, 1e-4}.
%
% The parameters are the SAME as point 3 (get_params), as required by the
% assignment: do not change them here.
%
% Output: results/fd_results.mat, containing
%     results = struct array with one element per run (see run_experiment);
%     failed  = cell array with the runs stopped by an error.

clear;
clc;
setup_project();

%% Experiment list

n_values = [2, 1e3, 1e5];
h_values = [1e-12, 1e-8, 1e-4];

% 'all' : every pair (h_grad, h_hess) in the 'fd_both' case (9 runs);
% 'same': only h_grad = h_hess (3 runs).
pair_mode = 'all';

% The nonlinear CG does not use the Hessian, so 'fd_hess' would give the
% same results as the exact case. Set to true only if the CG
% preconditioner uses the (FD) Hessian.
run_ncg_fd_hess = false;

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

        method = methods{m};
        uses_hessian = ~strcmp(method, 'ncg_pr');

        % List of the FD cases for this method.
        % Each row: derivative_type, h_grad, h_hess
        cases = {};

        % Case a: exact gradient, FD Hessian
        if uses_hessian || run_ncg_fd_hess
            for h = h_values
                cases(end+1, :) = {'fd_hess', NaN, h};
            end
        end

        % Case b: FD gradient, FD Hessian
        for hg = h_values
            if ~uses_hessian
                cases(end+1, :) = {'fd_both', hg, NaN};
            elseif strcmp(pair_mode, 'same')
                cases(end+1, :) = {'fd_both', hg, hg};
            else
                for hh = h_values
                    cases(end+1, :) = {'fd_both', hg, hh};
                end
            end
        end

        for n = n_values

            % Same parameters as point 3, and same starting point
            params = get_params(problem.name, method, n);
            x0 = problem.x0(n);

            for c = 1:size(cases, 1)

                % Experiment configuration
                config.method = method;
                config.n = n;
                config.derivative_type = cases{c, 1};
                config.start_type = 'suggested';
                config.h_grad = cases{c, 2};
                config.h_hess = cases{c, 3};
                config.seed = NaN;
                config.store_xseq = (n == 2);

                % Run experiment (an error stops only this run)
                try
                    result = run_experiment(problem, config, params, x0);
                catch ME
                    failed(end+1, :) = {problem.name, config, ME.message};
                    fprintf('%-8s %-17s n=%-7d %-8s ERROR: %s\n', ...
                        problem.name, method, n, config.derivative_type, ...
                        ME.message);
                    continue;
                end

                % With FD gradients the method stops when the APPROXIMATED
                % gradient is small: convergence is judged on the exact one.
                result.converged_exact = ...
                    result.exact_gradnorm < params.tolgrad;

                if isempty(results)
                    results = result;
                else
                    results(end+1) = result;
                end

                fprintf(['%-8s %-17s n=%-7d %-8s h_grad=%-6.0e ', ...
                         'h_hess=%-6.0e iters=%4d  ||g_exact||=%.2e  ', ...
                         'conv=%d  t=%.3fs\n'], ...
                    problem.name, method, n, config.derivative_type, ...
                    config.h_grad, config.h_hess, result.iterations, ...
                    result.exact_gradnorm, result.converged_exact, ...
                    result.time);

            end
        end

    end
end

%% Save the results

project_root = fileparts(which('setup_project'));
output_file = fullfile(project_root, 'results', 'fd_results.mat');
save(output_file, 'results', 'failed');

fprintf('\n%d runs completed, %d failed, total time %.1f s.\n', ...
    numel(results), size(failed, 1), toc(t_start));
fprintf('Saved to %s\n', output_file);
