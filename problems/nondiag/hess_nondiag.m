function H = hess_nondiag(x)

    n = length(x);

    % Cyclic variables
    xp = circshift(x, -1);
    xm = circshift(x, 1);

    % Cyclic indices
    i  = (1:n)';
    ip = circshift(i, -1);
    im = circshift(i, 1);

    % Main diagonal
    d = 1 - xm / 5 + 3 * x.^2 / 50;

    % Cyclic upper diagonal
    u = -xp / 5;

    % Cyclic lower diagonal
    l = -x / 5;

    % Sparse Hessian assembly
    H = sparse([i; i; i], ...
               [i; ip; im], ...
               [d; u; l], n, n);

end