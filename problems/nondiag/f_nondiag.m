function f = f_nondiag(x)

    % Cyclic successor
    xp = [x(2:end); x(1)];

    % Residual vector
    r = x - xp.^2 / 10;

    % Objective function
    f = 0.5 * (r' * r);

end