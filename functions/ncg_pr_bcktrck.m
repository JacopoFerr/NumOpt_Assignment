function [xk, fk, gradfk_norm, k, xseq, btseq, info] = ...
    ncg_pr_bcktrck(x0, f, gradf, alpha0, ...
    kmax, tolgrad, c1, rho, btmax, restart, store_xseq, precond)
%
% [xk, fk, gradfk_norm, k, xseq, btseq, info] = ...
%     ncg_pr_bcktrck(x0, f, gradf, alpha0, ...
%     kmax, tolgrad, c1, rho, btmax, restart, store_xseq, precond)
%
% OPTIONAL DIAGONAL PRECONDITIONING (input precond):
% precond = [] (or omitted): no preconditioning, the method is exactly
%     the PR-CG described below;
% precond = function handle m = precond(x) returning an n-by-1 vector
%     with POSITIVE entries, the diagonal of the preconditioner
%     M(x) = diag(m). The gradient is replaced by the preconditioned
%     gradient z = M^{-1} gradf = gradf ./ m:
%         p_0     = -z_0
%         beta    = gradf_{k+1}' (z_{k+1} - z_k) / (gradf_k' z_k)   (PR)
%         p_{k+1} = -z_{k+1} + beta_{k+1} p_k
%     and the restart direction is -z. With m = 1 (all ones) this is the
%     same as the non-preconditioned method. A good M rescales the
%     variables so that the Hessian becomes well conditioned.
%
% Nonlinear Conjugate Gradient method, Polak-Ribiere version (PR-CG),
% with backtracking (Armijo) line search.
%
% The method follows the lecture notes (Part 2, "Nonlinear Conjugate
% Gradient Method", Fletcher-Reeves algorithm with the Polak-Ribiere
% choice of beta):
%
%   1. Given x_0
%   2. p_0 = -gradf(x_0)
%   3. For k = 0, 1, ..., kmax
%      3.1 Compute alpha_k with backtracking + Armijo
%      3.2 x_{k+1} = x_k + alpha_k p_k
%      3.3 Compute -gradf(x_{k+1})
%      3.4 beta_{k+1} = gradf(x_{k+1})' (gradf(x_{k+1}) - gradf(x_k))
%                       / (gradf(x_k)' gradf(x_k))           (PR)
%      3.5 p_{k+1} = -gradf(x_{k+1}) + beta_{k+1} p_k
%      3.6 Stop if ||gradf(x_{k+1})|| < tolgrad
%
% SAFEGUARD (not in the notes): with a backtracking line search (Armijo
% only, no Wolfe conditions) p_{k+1} is not guaranteed to be a descent
% direction. Before each line search the method checks gradf' p < 0:
%   - restart = true : if the check fails, p is reset to -gradf
%                      (steepest descent restart) and the event is
%                      recorded in info.restartseq;
%   - restart = false: if the check fails, the method stops (as in the
%                      lab functions).
%
% INPUTS:
% x0 = n-dimensional column vector (starting point);
% f = function handle that describes a function R^n->R;
% gradf = function handle that describes the gradient of f;
% alpha0 = the starting value for the step length, before backtracking;
% kmax = maximum number of iterations permitted;
% tolgrad = value used as stopping criterion w.r.t. the norm of the
%     gradient;
% c1 = the factor of the Armijo condition that must be a scalar in (0,1);
% rho = fixed factor, lesser than 1, used for reducing alpha;
% btmax = maximum number of steps for updating alpha during the
%     backtracking strategy;
% restart = logical, behaviour when p_k is not a descent direction (see
%     SAFEGUARD above);
% store_xseq = logical; if true, all the iterates are stored in xseq
%     (useful for the plots with n = 2; set false for large n);
% precond = (optional) diagonal preconditioner, see above.
%
% OUTPUTS:
% xk = the last x computed by the function;
% fk = the value f(xk);
% gradfk_norm = value of the norm of gradf(xk);
% k = index of the last iteration performed;
% xseq = n-by-(k+1) matrix with the iterates x0, x1, ..., xk as columns
%     (empty if store_xseq is false);
% btseq = 1-by-k vector with the number of backtracking iterations at
%     each optimization step;
% info = struct with extra information:
%     info.betaseq      1-by-k, values beta_{k+1} computed at each step;
%     info.restartseq   1-by-k, logical, true if at step k the direction
%                       was reset to -gradf (safeguard);
%     info.fseq         1-by-(k+1), values f(x0), ..., f(xk);
%     info.gradnormseq  1-by-(k+1), values ||gradf(x0)||, ..., ||gradf(xk)||;
%     info.stepnormseq  1-by-k, values ||x_{j+1} - x_j|| (useful for the
%                       experimental order of convergence, Lab notes eq. 53);
%     info.converged    true if ||gradf(xk)|| < tolgrad;
%     info.flag         string describing why the method stopped;
%     info.time         elapsed time in seconds.

tstart = tic;

% Optional preconditioner: without it, M = I and z = gradf
if nargin < 12
    precond = [];
end
use_precond = ~isempty(precond);

% Function handle for the Armijo condition
farmijo = @(fk, alpha, c1_gradfk_pk) fk + alpha * c1_gradfk_pk;

n = length(x0);

% Initializations
if store_xseq
    xseq = zeros(n, kmax);
else
    xseq = [];
end
btseq = zeros(1, kmax);
betaseq = zeros(1, kmax);
restartseq = false(1, kmax);
fseq = zeros(1, kmax + 1);
gradnormseq = zeros(1, kmax + 1);
stepnormseq = zeros(1, kmax);

% 1.-2. Starting point and first direction p_0 = -gradf(x_0)
xk = x0;
fk = f(xk);
gradfk = gradf(xk);
gradfk_norm = norm(gradfk);
if use_precond
    zk = gradfk ./ precond(xk);    % preconditioned gradient M^{-1} gradf
else
    zk = gradfk;
end
pk = -zk;
k = 0;
fseq(1) = fk;
gradnormseq(1) = gradfk_norm;
flag = '';

% 3. Main loop
while k < kmax && gradfk_norm >= tolgrad

    % Safeguard: check that p_k is a descent direction
    gradfk_pk = gradfk' * pk;
    restarted = false;
    if gradfk_pk >= 0
        if restart
            % Restart along -M^{-1} gradf (= -gradf without precond.)
            pk = -zk;
            gradfk_pk = -(gradfk' * zk);
            restarted = true;
        else
            flag = sprintf(['Stopped at iteration %d: p_k is not a ' ...
                'descent direction.'], k);
            warning(flag);
            break
        end
    end

    % ---------------------------------------------------------------
    % 3.1 Backtracking (Armijo condition), starting from alpha0
    % ---------------------------------------------------------------
    alpha = alpha0;
    xnew = xk + alpha * pk;
    fnew = f(xnew);
    c1_gradfk_pk = c1 * gradfk_pk;
    bt = 0;
    while bt < btmax && fnew > farmijo(fk, alpha, c1_gradfk_pk)
        alpha = rho * alpha;
        xnew = xk + alpha * pk;
        fnew = f(xnew);
        bt = bt + 1;
    end
    if fnew > farmijo(fk, alpha, c1_gradfk_pk)
        flag = sprintf(['Stopped at iteration %d: Armijo condition not ' ...
            'satisfied after %d backtracking steps.'], k, btmax);
        warning(flag);
        break
    end

    % ---------------------------------------------------------------
    % 3.2 Update x_{k+1} = x_k + alpha_k p_k
    % 3.3 Compute the new gradient
    % ---------------------------------------------------------------
    stepnorm = norm(xnew - xk);
    xk = xnew;
    fk = fnew;
    gradfk_old = gradfk;
    zk_old = zk;
    gradfk = gradf(xk);
    gradfk_norm = norm(gradfk);
    if use_precond
        zk = gradfk ./ precond(xk);
    else
        zk = gradfk;
    end

    % ---------------------------------------------------------------
    % 3.4 Polak-Ribiere beta (preconditioned form; with z = gradf it
    %     is the formula of the notes)
    % 3.5 New direction p_{k+1} = -z_{k+1} + beta_{k+1} p_k
    % ---------------------------------------------------------------
    betak = (gradfk' * (zk - zk_old)) / (gradfk_old' * zk_old);
    pk = -zk + betak * pk;

    k = k + 1;

    % Store the information of the current step
    if store_xseq
        xseq(:, k) = xk;
    end
    btseq(k) = bt;
    betaseq(k) = betak;
    restartseq(k) = restarted;
    fseq(k + 1) = fk;
    gradnormseq(k + 1) = gradfk_norm;
    stepnormseq(k) = stepnorm;
end

% ---------------------------------------------------------------
% 3.6 Stopping criterion / final messages
% ---------------------------------------------------------------
converged = gradfk_norm < tolgrad;
if isempty(flag)
    if converged
        flag = sprintf(['Converged in %d iterations: ||gradf|| = %.3e < ' ...
            'tolgrad.'], k, gradfk_norm);
    else
        flag = sprintf(['Stopped: maximum number of iterations (%d) ' ...
            'reached, ||gradf|| = %.3e.'], kmax, gradfk_norm);
    end
end

% "Cut" the sequences to the correct size
if store_xseq
    xseq = [x0, xseq(:, 1:k)];
end
btseq = btseq(1:k);

info.betaseq = betaseq(1:k);
info.restartseq = restartseq(1:k);
info.fseq = fseq(1:k + 1);
info.gradnormseq = gradnormseq(1:k + 1);
info.stepnormseq = stepnormseq(1:k);
info.converged = converged;
info.flag = flag;
info.time = toc(tstart);

end
