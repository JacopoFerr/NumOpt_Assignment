function params = get_params(problem_name, method, n)
% Return the parameters to use for a given problem, method and dimension.
%
% If the file tuned_params_<problem_name>.m exists on the path, the tuned
% parameters are used: params = tuned_params_<problem_name>(method, n).
% Otherwise the common starting configuration default_params(method) is
% used and a warning is printed. In this way the run scripts work even
% before the tuning is finished.
%
% INPUTS:
% problem_name = 'nondiag' or 'diag' (field problem.name of config_*);
% method = 'modified_newton', 'truncated_newton' or 'ncg_pr';
% n = dimension of the problem.
%
% OUTPUTS:
% params = struct with the parameters of the method.

    tuned_file = ['tuned_params_', problem_name];

    if exist(tuned_file, 'file') == 2
        params = feval(tuned_file, method, n);
    else
        warning('get_params:defaults', ...
            '%s.m not found: using default_params(''%s'').', ...
            tuned_file, method);
        params = default_params(method);
    end

end
