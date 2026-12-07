function H = hess_nondiag(x)

    n = length(x);

    xp = [x(2:end); x(1)];
    xm = [x(end); x(1:end-1)];

    i = (1:n)';
    ip = [2:n, 1]';
    im = [n, 1:n-1]';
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