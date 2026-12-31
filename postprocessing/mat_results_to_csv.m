function T = mat_results_to_csv(mat_file, csv_file)
% Convert the results struct in a project MAT file to a summary CSV.
% The CSV is written to the project results/ folder.
%
% CSV columns:
%   problem         Problem name (diag or nondiag).
%   method          Optimization method used.
%   n               Number of variables.
%   derivative_type Derivatives used by the method (exact or finite differences).
%   start_type      Starting-point rule used in the experiment.
%   h_grad          Finite-difference step for the gradient (NaN if unused).
%   h_hess          Finite-difference step for the Hessian (NaN if unused).
%   fk              Objective value at the final iterate.
%   gradnorm        Final gradient norm reported by the optimization method.
%   exact_gradnorm  Norm of the exact gradient at the final iterate.
%   iterations      Number of iterations completed.
%   kmax            Maximum number of iterations allowed.
%   converged       Convergence flag reported by the optimization method.
%   time            Elapsed time reported for the experiment.
%   converged_exact Optional flag: exact_gradnorm < tolgrad.

project_root = fileparts(fileparts(mfilename('fullpath')));
results_dir = fullfile(project_root, 'results');

mat_file = char(mat_file);
if ~isfile(mat_file)
    mat_file = fullfile(results_dir, mat_file);
end
if ~isfile(mat_file)
    error('MAT file not found: %s', mat_file);
end

data = load(mat_file, 'results');
if ~isfield(data, 'results')
    error('MAT file does not contain a variable named results.');
end

T = generate_tables(data.results);
if ~isempty(data.results) && isfield(data.results, 'converged_exact')
    T.converged_exact = reshape([data.results.converged_exact], [], 1);
end

if nargin < 2 || isempty(csv_file)
    [~, name] = fileparts(mat_file);
    csv_file = [name, '.csv'];
end
csv_file = char(csv_file);
if ~isempty(fileparts(csv_file))
    error('Give only a CSV file name; output is written to results/.');
end

csv_path = fullfile(results_dir, csv_file);
writetable(T, csv_path);
fprintf('CSV saved to %s\n', csv_path);

end
