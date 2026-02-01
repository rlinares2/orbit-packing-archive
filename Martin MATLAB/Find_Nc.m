function [Nd, Np, Nc] = Find_Nc(Ns, No)

if mod(Ns, No) > 0
    error('Error: mod(Ns, No) > 0');
else
    Nso = Ns/No;
end

mu = No + 1;

Nd = mu*Nso;
Np = Nd + 1;

[alpha, ~] = diophantine(mu, No, 1);

Nc = mod(Nso+alpha, No);
end