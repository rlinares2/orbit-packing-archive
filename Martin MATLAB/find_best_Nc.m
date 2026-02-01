clear all; close all; clc;

No = 34;
Nso = 10;
incl = deg2rad(20);

bestang = -1;
for Nc = 0:No-1
    ang = min_angle2(No,Nso,Nc,incl);
    if (ang > bestang)
        bestang = ang;
        bestNc = Nc;
    end
end

bestang*180/pi
bestNc
