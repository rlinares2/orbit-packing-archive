function [x, y] = diophantine(a, b, c)

%% Solves Linear Diophantine Equations: a*x + b*y = c

[g, x, y] = gcd(a, b);
if (gcd(g, c) < g)
    str = ['a=' num2str(a) ', b=' num2str(b) ', c=' num2str(c)];
    disp(['Diophantine equation has no solutions: ' str]);
    x = [];
    y = [];
    return
end

r = c/g;
x = x*r;
y = y*r;

return