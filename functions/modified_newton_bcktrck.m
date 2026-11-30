function [xk, fk, gradfk_norm, k, xseq, btseq, info] = ...
    modified_newton_bcktrck(x0, f, gradf, Hessf, ...
    kmax, tolgrad, c1, rho, btmax, beta, tau_maxit, store_xseq)
%
% [xk, fk, gradfk_norm, k, xseq, btseq, info] = ...
%     modified_newton_bcktrck(x0, f, gradf, Hessf, ...
%     kmax, tolgrad, c1, rho, btmax, beta, tau_maxit, store_xseq)
%
% Modified Newton method with backtracking (Armijo) line search.
%
% The method follows the lecture notes (Part 3, "Modified Newton method
% with linesearch" and "Practical algorithm for computing B_k", i.e.
% Alg. 3.3 in the 2nd ed. of Nocedal & Wright):
%
%   For k = 0, 1, ...
%     2.1 Build B_k = Hessf(x_k) + E_k, with E_k = tau_k * I, where tau_k
%         is the smallest value in the sequence
%             tau^(0) = 0                        if min_i [Hessf]_ii > 0
%             tau^(0) = beta - min_i [Hessf]_ii  otherwise
%             tau^(j+1) = max(2 tau^(j), beta)
%         such that the Cholesky factorization of Hessf(x_k) + tau^(j) I
%         succeeds (i.e. B_k is positive definite).
%     2.2 Solve B_k p = -gradf(x_k) using the Cholesky factor (direct
%         method).
%     2.3 x_{k+1} = x_k + alpha_k p_k, alpha_k from Armijo backtracking.
%     2.4 Stop when ||gradf(x_k)|| < tolgrad (or kmax is reached).
%
% INPUTS:
% x0 = n-dimensional column vector (starting point);
% f = function handle that describes a function R^n->R;
% gradf = function handle that describes the gradient of f;
% Hessf = function handle that describes the Hessian of f. Hessf(x) can
%     return:
%     - an n-by-n matrix, dense or SPARSE (sparse is strongly recommended
%       for large n): general case, Cholesky factorization;
%     - an n-by-1 VECTOR containing the diagonal of the Hessian, when the
%       Hessian is diagonal: the diagonal structure is exploited (no
%       matrices are built; Cholesky check and linear system solution
%       become componentwise operations, cost O(n));
% kmax = maximum number of iterations permitted;
% tolgrad = value used as stopping criterion w.r.t. the norm of the
%     gradient;
% c1 = the factor of the Armijo condition that must be a scalar in (0,1);
% rho = fixed factor, lesser than 1, used for reducing alpha;
% btmax = maximum number of steps for updating alpha during the
%     backtracking strategy;
% beta = parameter of the Hessian modification (lecture notes: typical
%     choice beta = 1e-3);
% tau_maxit = maximum number of Cholesky attempts (i.e. of increases of
%     tau) allowed at each iteration;
% store_xseq = logical; if true, all the iterates are stored in xseq
%     (useful for the plots with n = 2; set false for large n to save
%     memory).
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
%     info.tauseq       1-by-k, value tau_k used at each step
%                       (0 means: no modification, pure Newton step);
%     info.cholseq      1-by-k, number of Cholesky attempts at each step;
%     info.fseq         1-by-(k+1), values f(x0), ..., f(xk);
%     info.gradnormseq  1-by-(k+1), values ||gradf(x0)||, ..., ||gradf(xk)||;
%     info.stepnormseq  1-by-k, values ||x_{j+1} - x_j|| (useful for the
%                       experimental order of convergence, Lab notes eq. 53);
%     info.converged    true if ||gradf(xk)|| < tolgrad;
%     info.flag         string describing why the method stopped;
%     info.time         elapsed time in seconds.

tstart = tic;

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
tauseq = zeros(1, kmax);
cholseq = zeros(1, kmax);
fseq = zeros(1, kmax + 1);
gradnormseq = zeros(1, kmax + 1);
stepnormseq = zeros(1, kmax);

xk = x0;
fk = f(xk);
gradfk = gradf(xk);
gradfk_norm = norm(gradfk);
k = 0;
fseq(1) = fk;
gradnormseq(1) = gradfk_norm;
flag = '';

while k < kmax && gradfk_norm >= tolgrad

    % ---------------------------------------------------------------
    % 2.1 Build B_k = Hessf(x_k) + tau_k I (positive definite)
    % ---------------------------------------------------------------
    Hk = Hessf(xk);

    % Diagonal Hessian given as a vector (instead of an n-by-n matrix)?
    is_diag = (size(Hk, 1) ~= size(Hk, 2));
    if is_diag
        hk = Hk(:);            % diagonal entries of the Hessian
        min_diag = min(hk);
    else
        if issparse(Hk)
            Id = speye(n);
        else
            Id = eye(n);
        end
        min_diag = min(diag(Hk));
    end

    % Starting value of tau (lecture notes, Part 3)
    if min_diag > 0
        tauk = 0;
    else
        tauk = beta - min_diag;
    end

    % Try the Cholesky factorization of Hk + tau I, increasing tau until
    % it succeeds
    chol_ok = false;
    j = 0;
    while j < tau_maxit
        j = j + 1;
        if is_diag
            % DIAGONAL CASE: B_k = diag(hk + tau) and its Cholesky factor
            % is R = diag(sqrt(hk + tau)), which exists if and only if all
            % the diagonal entries are positive. Then the "factorization"
            % is just a componentwise check, cost O(n).
            % (In exact arithmetic it always succeeds at the first attempt,
            % since hk + tau^(0) >= beta > 0; the loop only protects
            % against rounding errors.)
            bk = hk + tauk;
            cholflag = ~all(bk > 0);
        elseif issparse(Hk)
            % Sparse Cholesky with fill-reducing permutation:
            % R' * R = P' * (Hk + tau I) * P
            [R, cholflag, P] = chol(Hk + tauk * Id);
        else
            % Dense Cholesky: R' * R = Hk + tau I
            [R, cholflag] = chol(Hk + tauk * Id);
            P = [];
        end
        if cholflag == 0
            % Factorization succeeded: B_k = Hk + tauk I is pos. def.
            chol_ok = true;
            break
        end
        % Factorization failed: tau not large enough
        tauk = max(2 * tauk, beta);
    end

    if ~chol_ok
        flag = sprintf(['Stopped at iteration %d: Cholesky failed after ' ...
            '%d attempts (tau = %g).'], k, tau_maxit, tauk);
        warning(flag);
        break
    end

    % ---------------------------------------------------------------
    % 2.2 Modified Newton direction: solve B_k p = -gradf(x_k) with the
    %     Cholesky factor (two triangular systems)
    % ---------------------------------------------------------------
    if is_diag
        % DIAGONAL CASE: B_k p = -gradf  <=>  p_i = -gradf_i / b_i
        pk = -gradfk ./ bk;
    elseif isempty(P)
        pk = -(R \ (R' \ gradfk));
    else
        pk = -(P * (R \ (R' \ (P' * gradfk))));
    end

    % Safety check (B_k pos. def. => p_k is a descent direction)
    gradfk_pk = gradfk' * pk;
    if gradfk_pk >= 0
        flag = sprintf(['Stopped at iteration %d: p_k is not a descent ' ...
            'direction.'], k);
        warning(flag);
        break
    end

    % ---------------------------------------------------------------
    % 2.3 Backtracking (Armijo condition), starting from alpha = 1
    % ---------------------------------------------------------------
    alpha = 1;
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

    % Update x_k, f_k, gradient
    stepnorm = norm(xnew - xk);
    xk = xnew;
    fk = fnew;
    gradfk = gradf(xk);
    gradfk_norm = norm(gradfk);

    k = k + 1;

    % Store the information of the current step
    if store_xseq
        xseq(:, k) = xk;
    end
    btseq(k) = bt;
    tauseq(k) = tauk;
    cholseq(k) = j;
    fseq(k + 1) = fk;
    gradnormseq(k + 1) = gradfk_norm;
    stepnormseq(k) = stepnorm;
end

% ---------------------------------------------------------------
% 2.4 Stopping criterion / final messages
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

info.tauseq = tauseq(1:k);
info.cholseq = cholseq(1:k);
info.fseq = fseq(1:k + 1);
info.gradnormseq = gradnormseq(1:k + 1);
info.stepnormseq = stepnormseq(1:k);
info.converged = converged;
info.flag = flag;
info.time = toc(tstart);

end
