clear all; close all; clc;

%% provides the ???

h = 750;
R = EarthRadius + h;
T = twopi*sqrt(R^3/mu);

Nr = 1:15;
NP = 12:28;
str = ['(from N_p = ' num2str(NP(1)) ' to N_p = ' num2str(NP(end)) ')'];
for Np = NP
    Tr = Np*T./Nr;
    w = twopi*cw*3600./Tr - 15;
    plot(w, Nr,'k-',w, Nr,'r*'); hold on;
end
plot(w, Nr,'r-',w, Nr,'k*'); hold on;
xlabel('Rotating angular velocity (deg/hr)');
ylabel('N_r'); grid on;
title(['Altitude = ' num2str(h) ' km. ' str]);
