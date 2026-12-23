function params = tuned_params_nondiag(method, n)
% Validated parameters for the non-diagonal Hessian problem.
%
% The default configuration successfully converges for both
% Modified Newton and Truncated Newton with exact derivatives
% and the suggested starting point, for n = 2, 1000, 100000.

params = default_params(method);

end