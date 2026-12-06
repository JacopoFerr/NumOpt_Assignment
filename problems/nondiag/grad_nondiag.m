function g = grad_nondiag(x)

    % Cyclic successor and predecessor
    xp = circshift(x, -1);
    xm = circshift(x, 1);

    % Exact gradient
    g = x - xp.^2 / 10 ...
          - x .* xm / 5 ...
          + x.^3 / 50;

end