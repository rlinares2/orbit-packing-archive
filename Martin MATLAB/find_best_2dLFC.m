function [bestang, bestNo, bestNso, bestNc, bestincl] = find_best_2dLFC(Nsat)

%% computes everything

bestang =-pi;
%% Compute all the divisors of Ns
K = 1:Nsat; Divisors = K(rem(Nsat, K)==0);
for No = Divisors
    Nso = Nsat/No;
    [ang, Nc, incl] = find_best_Nc_incl(No, Nso);
    if (ang > bestang)
        bestang = ang;
        bestNo = No;
        bestNso = Nso;
        bestNc = Nc;
        bestincl = incl;
    end
end

