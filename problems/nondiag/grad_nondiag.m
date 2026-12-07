function g = grad_nondiag(x)

    % Cyclic successor and predecessor
    xp = [x(2:end); x(1)];
    xm = [x(end); x(1:end-1)];

    % Exact gradient
    g = x - xp.^2 / 10 ...
          - x .* xm / 5 ...
          + x.^3 / 50;

end