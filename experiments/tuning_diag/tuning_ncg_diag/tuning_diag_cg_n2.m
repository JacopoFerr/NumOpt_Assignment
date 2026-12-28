%% NCG Polak-Ribiere: parameter tuning (A.2, p = 0), n = 2
% Uses exact derivatives and the suggested starting point.
% Place this script in the experiments folder.

clear;

%% 1. Project paths and setup
% Go up two folders to reach the project root
project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(project_root);
setup_project();

%% 2. Problem size and default parameters
n = 2;
x0 = x0_diag(n);                 % suggested starting point
p = default_params('ncg_pr');
btmax   = p.btmax;
restart = p.restart;

%% 3. Parameter values to test
alpha0_values  = [1, 0.5, 0.25];
rho_values     = [0.5, 0.25, 0.75];
c1_values      = [1e-4, 1e-3, 1e-2];
kmax_values    = p.kmax;          % fixed to the default
tolgrad_values = p.tolgrad;       % fixed to the default

% Build all combinations with nested loops (easier to follow than ndgrid)
tests = [];
for a0 = alpha0_values
    for rh = rho_values
        for cc = c1_values
            for km = kmax_values
                for tg = tolgrad_values
                    tests = [tests; a0, rh, cc, km, tg]; %#ok<AGROW>
                end
            end
        end
    end
end

% First row: default configuration
baseline = [p.alpha0, p.rho, p.c1, p.kmax, p.tolgrad];
tests = [baseline; tests];
n_tests = size(tests, 1);

%% 4. Analytical minimum
i = (1:n)';
a = 2 * ones(n, 1);
a(end) = -(n - 1);
r = hypot(i, a);
xstar = atan2(-a, i);
fstar = -sum(a.^2 ./ (i + r));

%% 5. Output folder and CSV header
outdir = fullfile(project_root, 'tuning_diag_csv');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
outfile = fullfile(outdir, ['tuning_diag_cg_n' num2str(n) '.csv']);

% Delete the previous file with the same name, if it exists
if exist(outfile, 'file')
    delete(outfile);
end

% Column names: 8 input + 12 output = 20 columns
header_cols = {'n', 'alpha0', 'rho', 'c1', 'kmax', 'tolgrad', 'btmax', 'restart', ...
    'Iterations', 'Final_f', 'Grad_norm', 'f_error', 'Stable_gap', 'Min_eig', ...
    'Total_BT', 'Restarts', 'Time_s', 'Converged', 'PD', 'Minimum'};

% Create the new file and write the header
fid = fopen(outfile, 'w');
assert(fid ~= -1, 'Cannot open CSV file.');
fprintf(fid, '%s\n', strjoin(header_cols, ';'));
fclose(fid);

% Row format: 20 values separated by ';', newline at the end
n_cols = numel(header_cols);
row_format = [repmat('%.16g;', 1, n_cols - 1), '%.16g\n'];
%% 6. Main loop
for j = 1:n_tests
    alpha0  = tests(j, 1);
    rho     = tests(j, 2);
    c1      = tests(j, 3);
    kmax    = tests(j, 4);
    tolgrad = tests(j, 5);

    % Input values: 8 entries
    par = [n, alpha0, rho, c1, kmax, tolgrad, btmax, restart];

    fprintf('\nTest %d/%d: alpha0=%g rho=%g c1=%g kmax=%d tol=%g\n', ...
            j, n_tests, alpha0, rho, c1, kmax, tolgrad);

    try
        % Run the solver without storing the iterates
        [xk, fk, g, k, ~, btseq, info] = ncg_pr_bcktrck(x0, @f_diag, @grad_diag, alpha0, kmax, tolgrad, c1, rho, btmax, restart, false);

        % Convergence check and positive definiteness of the Hessian
        d = hess_diag(xk);
        converged = info.converged && isfinite(g) && g < tolgrad;
        pd = all(isfinite(d)) && all(d > 0);

        % Comparison with the analytical minimum
        f_error = abs(fk - fstar);
        gap = sum(2 * r .* sin((xk - xstar) / 2).^2);

        minimum = converged && pd && isfinite(f_error) && isfinite(gap);

        % Output values: 12 entries
        out_vals = [k, fk, g, f_error, gap, min(d), ...
                    sum(btseq), sum(info.restartseq), info.time, ...
                    converged, pd, minimum];

        fprintf('k=%d grad=%.3e gap=%.3e conv=%d PD=%d\n', k, g, gap, converged, pd);
        fprintf('%s\n', info.flag);

    catch ME
        fprintf('ERROR: %s\n', ME.message);
        % On error: NaN outputs and zero flags, same length as a normal row
        out_vals = [NaN(1, 9), 0, 0, 0];
    end

    % Full row: 8 input + 12 output = 20 values
    row = [par, out_vals];

    % Append immediately, with decimal commas
    fid = fopen(outfile, 'a');
    assert(fid ~= -1, 'Cannot open CSV file.');
    fprintf(fid, '%s', strrep(sprintf(row_format, row), '.', ','));
    fclose(fid);
end

fprintf('\nResults saved in %s\n', outfile);
