function [xk, fk, gradfk_norm, k, xseq, btseq, info] = ...
    truncated_newton_bcktrck(x0, f, gradf, Hessf, ...
    kmax, tolgrad, c1, rho, btmax, fterms, cg_maxit, store_xseq)
%
% [xk, fk, gradfk_norm, k, xseq, btseq, info] = ...
%     truncated_newton_bcktrck(x0, f, gradf, Hessf, ...
%     kmax, tolgrad, c1, rho, btmax, fterms, cg_maxit, store_xseq)
%
% Truncated Newton method (a.k.a. line search Newton-CG method) with
% backtracking (Armijo) line search.
%
% The method follows the lecture notes (Part 3, "Truncated Newton
% Method - Full algorithm"). With B_k = Hessf(x_k) and c_k = -gradf(x_k):
%
%   For k = 0, 1, ...                                       (outer loop)
%     2.1 z = 0, r = c_k, d = c_k
%     2.2 For j = 0, 1, ...                                 (inner loop)
%         2.2.1 If d' B_k d > 0                  % proceed with CG
%                   alpha = r'r / d' B_k d
%                   z     = z + alpha d
%                   r     = r - alpha B_k d
%                   beta  = r_new' r_new / r_old' r_old
%                   d     = r + beta d
%               else                             % non-positive curvature
%                   if j = 0, STOP and return z = -gradf(x_k)
%                   else      STOP and return z (last computed iterate)
%         2.2.2 If ||B_k z - c_k|| <= eta_k ||c_k||, STOP
%     2.3 p_k = z
%     2.4 x_{k+1} = x_k + alpha_k p_k, alpha_k from Armijo backtracking.
%
% NOTE: in the handwritten notes the residual update is written as
% r = r + alpha B_k d; since r = c_k - B_k z, the correct update is
% r = r - alpha B_k d (as in the standard CG, see cg_linsys.m).
%
% INPUTS:
% x0 = n-dimensional column vector (starting point);
% f = function handle that describes a function R^n->R;
% gradf = function handle that describes the gradient of f;
% Hessf = function handle that describes the Hessian of f. Hessf(x) can
%     return either a (sparse) matrix or a function handle v -> Hessf(x)*v
%     (matrix-free Hessian-vector product, e.g. by finite differences);
% kmax = maximum number of (outer) iterations permitted;
% tolgrad = value used as stopping criterion w.r.t. the norm of the
%     gradient;
% c1 = the factor of the Armijo condition that must be a scalar in (0,1);
% rho = fixed factor, lesser than 1, used for reducing alpha;
% btmax = maximum number of steps for updating alpha during the
%     backtracking strategy;
% fterms = function handle taking as input arguments k and gradfk and
%     returning the forcing term eta_k, e.g.
%         @(k, gradfk) 0.5                              (linear)
%         @(k, gradfk) min(0.5, sqrt(norm(gradfk)))     (superlinear)
%         @(k, gradfk) min(0.5, norm(gradfk))           (quadratic);
% cg_maxit = maximum number of inner CG iterations at each outer step;
% store_xseq = logical; if true, all the iterates are stored in xseq.
%
% OUTPUTS:
% xk = the last x computed by the function;
% fk = the value f(xk);
% gradfk_norm = value of the norm of gradf(xk);
% k = index of the last iteration performed;
% xseq = n-by-(k+1) matrix with the iterates x0, ..., xk as columns
%     (empty if store_xseq is false);
% btseq = 1-by-k vector with the number of backtracking iterations at
%     each optimization step;
% info = struct with extra information:
%     info.cgiterseq    1-by-k, number of inner CG iterations at each step;
%     info.cgcaseseq    1-by-k, how the inner loop ended at each step:
%                         1 = inexact Newton criterion satisfied
%                             (case i of the notes),
%                         2 = non-positive curvature at j = 0, steepest
%                             descent direction used (case ii),
%                         3 = non-positive curvature at j > 0, last CG
%                             iterate used (case iii),
%                         4 = cg_maxit reached, last CG iterate used;
%     info.etaseq       1-by-k, forcing terms eta_k;
%     info.fseq, info.gradnormseq, info.stepnormseq, info.converged,
%     info.flag, info.time   as in modified_newton_bcktrck.m.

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
cgiterseq = zeros(1, kmax);
cgcaseseq = zeros(1, kmax);
etaseq = zeros(1, kmax);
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

    % Hessian-vector product v -> B_k v
    Hk = Hessf(xk);
    if isa(Hk, 'function_handle')
        Bk_times = Hk;
    else
        Bk_times = @(v) Hk * v;
    end

    % Forcing term eta_k
    etak = fterms(k, gradfk);

    % ---------------------------------------------------------------
    % 2.1-2.2 Try to solve B_k z = c_k with CG (inner loop)
    % ---------------------------------------------------------------
    ck = -gradfk;
    ck_norm = norm(ck);
    z = zeros(n, 1);
    r = ck;
    d = ck;
    rr = r' * r;
    cgcase = 4;        % default: cg_maxit reached
    j = 0;
    while j < cg_maxit
        Bd = Bk_times(d);
        dBd = d' * Bd;
        if dBd > 0
            % 2.2.1 (then) proceed with CG
            alpha_cg = rr / dBd;
            z = z + alpha_cg * d;
            r = r - alpha_cg * Bd;
            rr_new = r' * r;
            beta_cg = rr_new / rr;
            d = r + beta_cg * d;
            rr = rr_new;
            j = j + 1;
        else
            % 2.2.1 (else) non-positive curvature: B_k not pos. def.
            if j == 0
                z = ck;    % = -gradf(x_k): steepest descent direction
                cgcase = 2;
            else
                % z is the last computed CG iterate
                cgcase = 3;
            end
            break
        end
        % 2.2.2 Stopping criterion of the inexact Newton method
        % (r = c_k - B_k z, so ||r|| = ||B_k z - c_k||)
        if sqrt(rr) <= etak * ck_norm
            cgcase = 1;
            break
        end
    end

    % 2.3 Truncated Newton direction
    pk = z;

    % Safety check (in theory p_k is always a descent direction)
    gradfk_pk = gradfk' * pk;
    if gradfk_pk >= 0
        flag = sprintf(['Stopped at iteration %d: p_k is not a descent ' ...
            'direction.'], k);
        warning(flag);
        break
    end

    % ---------------------------------------------------------------
    % 2.4 Backtracking (Armijo condition), starting from alpha = 1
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
    cgiterseq(k) = j;
    cgcaseseq(k) = cgcase;
    etaseq(k) = etak;
    fseq(k + 1) = fk;
    gradnormseq(k + 1) = gradfk_norm;
    stepnormseq(k) = stepnorm;
end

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

info.cgiterseq = cgiterseq(1:k);
info.cgcaseseq = cgcaseseq(1:k);
info.etaseq = etaseq(1:k);
info.fseq = fseq(1:k + 1);
info.gradnormseq = gradnormseq(1:k + 1);
info.stepnormseq = stepnormseq(1:k);
info.converged = converged;
info.flag = flag;
info.time = toc(tstart);

end
