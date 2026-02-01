function [bestang, bestNc, bestincl] = find_best_Nc_incl(No, Nso)

inclmin = 20;
inclmax = 60;
N = round(inclmax - inclmin + 1);
INCL = linspace(inclmin, inclmax, N)*pi/180;

bestang =-pi;
for Nc = 0:No-1
    for incl = INCL
        ang = min_angle2(No, Nso, Nc, incl);
        if (ang > bestang)
            bestang = ang;
            bestNc = Nc;
            bestincl = incl;
        end
    end
end

end