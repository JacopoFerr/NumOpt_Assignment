
function params = tuned_params_diag(method, n)
% Validated parameters for the diagonal Hessian problem.

switch method

    case 'modified_newton'

        % Use default parameters for n = 2, 1000, 100000.
        params = default_params(method);

    case 'ncg_pr'

        % Tuned parameters to be defined.
        %params = default_params(method);
        %

    otherwise

        error('Unknown optimization method.');

end

end
