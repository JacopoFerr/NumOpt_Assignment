%% run_fd.m - Assignment 1.1, point 4
%
% Runs every method on its assignment function, from the suggested
% starting point, for n = 2, 10^3, 10^5, with Finite Differences:
%   - 'fd_hess': exact gradient, FD Hessian (Jacobian of the gradient);
%   - 'fd_both': FD gradient, FD Hessian (from function values only).
%
% Modes for the FD steps and problem selection (variable h_mode below):
%   'tuned': only the steps chosen in tuned_fd_<problem>(method, n,
%            derivative_type), i.e. one run per method, n and case
%            (the runs for Table 3);
%   'all'  : every step h in {1e-12, 1e-8, 1e-4} (exploration, used to
%            choose the steps) for both problems;
%   'diag' : the h grid for the diagonal problem only; pair_mode still
%            selects all h_grad/h_hess pairs or only equal pairs.
%
% The parameters are the SAME as point 3 (get_params), as required by the
% assignment: do not change them here.
%
% Output: results/fd_results.mat ('tuned'), results/fd_all_results.mat
% ('all'), or results/fd_diag_run_fd_results.mat ('diag'), containing
%     results = struct array with one element per run (see run_experiment);
%     failed  = cell array with the runs stopped by an error.

clear;
clc;
setup_project();

%% Experiment list

n_values = [2, 1e3, 1e5];

h_mode = 'tuned';                  % 'tuned', 'all', or 'diag'

% Used for h_mode = 'all' and 'diag':
h_values = [1e-12, 1e-8, 1e-4];
% 'all' : every pair (h_grad, h_hess) in 'fd_both' (9 pairs);
% 'same': only h_grad = h_hess (3 pairs).
pair_mode = 'all';

experiments = { ...
    'nondiag', {'modified_newton', 'truncated_newton'}; ...
    'diag',    {'modified_newton', 'ncg_pr'}};

if strcmp(h_mode, 'diag')
    experiments = experiments(strcmp(experiments(:, 1), 'diag'), :);
end

%% Run all the experiments

results = struct([]);
failed = {};
t_start = tic;

for p = 1:size(experiments, 1)

    problem = feval(['config_', experiments{p, 1}]);
    methods = experiments{p, 2};

    % FD steps chosen for this problem (if the file exists)
    tuned_fd_file = ['tuned_fd_', problem.name];
    use_tuned = strcmp(h_mode, 'tuned');
    if use_tuned && exist(tuned_fd_file, 'file') ~= 2
        warning('run_fd:noTunedFD', ...
            '%s.m not found: all the FD steps are used for %s.', ...
            tuned_fd_file, problem.name);
        use_tuned = false;
    end

    for m = 1:numel(methods)

        method = methods{m};

        for n = n_values

            % Same parameters as point 3, and same starting point
            params = get_params(problem.name, method, n);
            x0 = problem.x0(n);

            % Does the method use the Hessian? The nonlinear CG uses it
            % only through the preconditioner 'hess_diag'; otherwise
            % 'fd_hess' would give the same results as the exact case.
            uses_hessian = ~strcmp(method, 'ncg_pr') || ...
                strcmp(params.precond, 'hess_diag');

            % List of the FD cases. Each row: derivative_type, h_grad, h_hess
            cases = {};

            if use_tuned

                if uses_hessian
                    [hg, hh] = feval(tuned_fd_file, method, n, 'fd_hess');
                    cases(end+1, :) = {'fd_hess', hg, hh};
                end
                [hg, hh] = feval(tuned_fd_file, method, n, 'fd_both');
                if ~uses_hessian
                    hh = NaN;      % Hessian not used
                end
                cases(end+1, :) = {'fd_both', hg, hh};

            else

                % Case a: exact gradient, FD Hessian
                if uses_hessian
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

            end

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

                % (result.converged_exact is computed by run_experiment)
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
if strcmp(h_mode, 'tuned')
    output_file = fullfile(project_root, 'results', 'fd_results.mat');
elseif strcmp(h_mode, 'diag')
    output_file = fullfile(project_root, 'results', ...
        'fd_diag_run_fd_results.mat');
else
    output_file = fullfile(project_root, 'results', 'fd_all_results.mat');
end
save(output_file, 'results', 'failed');

fprintf('\n%d runs completed, %d failed, total time %.1f s.\n', ...
    numel(results), size(failed, 1), toc(t_start));
fprintf('Saved to %s\n', output_file);
