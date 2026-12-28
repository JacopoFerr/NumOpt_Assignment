%% Modified Newton - Parameter tuning for A.2 (p = 0)
% Test 27 parameter combinations for each of the three dimensions.
% Use exact derivatives and the suggested starting point.
% Keep all other parameters at their common default values.
% Check numerical convergence, positive definiteness of the Hessian
% and absolute error with respect to the global minimum value.
% Select one valid configuration per dimension and save a single CSV.
% Assignment 1.1, point 3: find a suitable configuration, not necessarily
% the optimal one. The final parameters will be selected manually.
%
% Output: results/tuning_diag_newton.csv (replaced at each run).
%
% CSV column description:
% Type       : TEST, BEST or NO_VALID.
% n          : Dimension of the optimization problem.
% beta       : Parameter used in the Hessian modification.
% rho        : Reduction factor of the step length in backtracking.
% c1         : Parameter of the Armijo sufficient decrease condition.
% Iterations : Total number of Modified Newton iterations.
% Final_f    : Objective function value at the final point.
% Grad_norm  : Norm of the exact gradient at the final point.
% Min_eig    : Smallest eigenvalue of the exact Hessian at the final point.
% Total_BT   : Total number of backtracking steps, not the average.
% Time_s     : Execution time of the experiment in seconds.
% F_error    : Absolute difference between Final_f and the global minimum value.
% Converged  : 1 if the numerical convergence check is satisfied, 0 otherwise.
% Minimum    : 1 if all numerical minimum checks are satisfied, 0 otherwise.
%
% Row types:
% TEST       : Results of a single parameter combination.
% BEST       : Best valid configuration for the current dimension.
% NO_VALID   : No combination passed the numerical minimum check.
%
% Selection criterion:
% First minimize the number of iterations.
% For equal iterations, minimize the total number of backtracking steps.
% For equal costs, keep the first valid configuration.

clear;
setup_project();
problem = config_diag();
method = 'modified_newton';
n_values = [2, 1e3, 1e5];

%% Parameter grid
% Test the default configuration first.
% Laboratory Notes, Exercise 7.2: backtracking parameter rho.
% Beta and c1 grids are experimental choices around the defaults.
beta_values = [1e-3, 1e-5, 1e-1];
rho_values = [0.5, 0.25, 0.75];
c1_values = [1e-4, 1e-2, 1e-1];

% Absolute tolerance for the objective function value.
tol_f = 1e-8;

%% Formato CSV con virgola decimale (per Excel in italiano)
% Il separatore di colonna resta ';', i decimali usano ','.

% Passo 1: funzione che sostituisce il punto con la virgola.
dec = @(s) strrep(s, '.', ',');

% Passo 2: funzione che costruisce una riga completa del CSV.
% tag = 'TEST', 'BEST' o 'NO_VALID'
% r   = vettore di 13 elementi (colonne 1..13 come sopra)
% Restituisce una stringa che termina con un a capo.
fmt_row = @(tag, r) [ tag ';' ...
    sprintf('%d', r(1)) ';' ...                  % n
    dec(sprintf('%.0e', r(2))) ';' ...           % beta
    dec(sprintf('%.2f', r(3))) ';' ...           % rho
    dec(sprintf('%.0e', r(4))) ';' ...           % c1
    sprintf('%g', r(5)) ';' ...                  % Iterations
    dec(sprintf('%.16g', r(6))) ';' ...          % Final_f
    dec(sprintf('%.3e', r(7))) ';' ...           % Grad_norm
    dec(sprintf('%.6f', r(8))) ';' ...           % Min_eig
    sprintf('%g', r(9)) ';' ...                  % Total_BT
    dec(sprintf('%.6f', r(10))) ';' ...          % Time_s
    dec(sprintf('%.3e', r(11))) ';' ...          % F_error
    sprintf('%d', r(12)) ';' ...                 % Converged
    sprintf('%d', r(13)) sprintf('\n') ];        % Minimum

%% Prepare the output file
project_root = fileparts(which('setup_project'));
output_dir = fullfile(project_root, 'experiments', 'tuning_diag', 'tuning_diag_csv');

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

output_file = fullfile(output_dir, 'tuning_diag_newton.csv');

% Open the CSV file and overwrite previous results.
fid = fopen(output_file, 'w');
if fid == -1
    error('Cannot open the tuning CSV file.');
end

% Header: i nomi delle colonne non contengono numeri, quindi restano uguali.
fprintf(fid, 'Type;n;beta;rho;c1;Iterations;Final_f;Grad_norm;Min_eig;Total_BT;Time_s;F_error;Converged;Minimum\n');

% Store only scalar results for the best configuration of each dimension.
% Columns: 1=n, 2=beta, 3=rho, 4=c1, 5=iter, 6=f, 7=grad, 8=min_eig,
%          9=total_bt, 10=time, 11=f_error, 12=converged, 13=minimum
best_rows = NaN(length(n_values), 13);

%% Run the grid search
for j = 1:length(n_values)

    n = n_values(j);
    x0 = problem.x0(n);

    % Compute the theoretical global minimum value.
    i = (1:n-1)';
    f_star = sum(-4 ./ (i + sqrt(i.^2 + 4))) - (n-1)^2 / (n + sqrt(n^2 + (n-1)^2));

    % Configuration shared by all combinations in this dimension.
    config.method = method;
    config.n = n;
    config.derivative_type = 'exact';
    config.start_type = 'suggested';
    config.h_grad = NaN;
    config.h_hess = NaN;
    config.seed = NaN;
    config.store_xseq = false;

    % Initialize the best computational costs.
    best_iter = Inf;
    best_bt = Inf;

    fprintf('\nDimension n = %d\n', n);

    for beta = beta_values
        for rho = rho_values
            for c1 = c1_values

                % Default parameters, overridden by the current combination.
                params = default_params(method);
                params.beta = beta;
                params.rho = rho;
                params.c1 = c1;

                try
                    % Step 1: run the experiment.
                    r = run_experiment(problem, config, params, x0);

                    % Step 2: compute the numerical quantities.
                    d = problem.hess(r.xk);
                    min_eig = min(d);
                    total_bt = sum(r.btseq);
                    f_error = abs(r.fk - f_star);

                    % Step 3: numerical validation.
                    % Numerical check, not a proof of exact stationarity.
                    converged = r.converged && r.exact_gradnorm < params.tolgrad;
                    minimum = converged && isfinite(r.fk) && all(isfinite(d)) && min_eig > 0 && f_error <= tol_f;

                    % Step 4: build the result row (13 numeric values).
                    row = [n, beta, rho, c1, r.iterations, r.fk, r.exact_gradnorm, min_eig, total_bt, r.time, f_error, double(converged), double(minimum)];

                catch ME
                    fprintf('ERROR n=%d beta=%g rho=%g c1=%g: %s\n', n, beta, rho, c1, ME.message);

                    % Error case: metrics are NaN, flags are zero.
                    row = [n, beta, rho, c1, NaN(1,7), 0, 0];
                end

                % Step 5: write the row with decimal commas and print a short summary.
                fprintf(fid, '%s', fmt_row('TEST', row));
                fprintf('beta=%g rho=%.2f c1=%g k=%g grad=%.3e BT=%g f_error=%.3e minimum=%d\n', beta, rho, c1, row(5), row(7), row(9), row(11), row(13));

                % Step 6: keep the best valid configuration so far.
                % Prefer fewer iterations, then fewer backtracking steps.
                % For equal costs, keep the first valid configuration.
                if row(13) == 1
                    if row(5) < best_iter
                        best_iter = row(5);
                        best_bt = row(9);
                        best_rows(j,:) = row;
                    elseif row(5) == best_iter
                        if row(9) < best_bt
                            best_bt = row(9);
                            best_rows(j,:) = row;
                        end
                    end
                end

                clear r d;
            end
        end
    end

    % Riga vuota tra una dimensione e la successiva.
    fprintf(fid, '\n');
end

%% Append the best configurations
for j = 1:length(n_values)
    if isnan(best_rows(j,1))
        fprintf('No valid configuration for n=%d.\n', n_values(j));
        no_valid_row = [n_values(j), NaN(1,10), 0, 0];
        fprintf(fid, '%s', fmt_row('NO_VALID', no_valid_row));
    else
        fprintf(fid, '%s', fmt_row('BEST', best_rows(j,:)));
        fprintf('BEST n=%d: beta=%g rho=%g c1=%g\n', best_rows(j,1:4));
    end
end

fclose(fid);
fprintf('\nResults saved in %s\n', output_file);
