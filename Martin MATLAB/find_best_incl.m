clear all; close all; clc;

No = 20;
Nso = 17;

Nsteps = 1000;
incl = linspace(10, 60, Nsteps);
angl = zeros(1, Nsteps);

Nc = 18;

for k = 1:Nsteps
    angl(k) = min_angle2(No ,Nso, Nc, incl(k)*pi/180);
end

figure(1);
plot(incl, angl*180/pi, 'k-','LineWidth',3); grid on; hold on;
xlabel('Inclination (deg)'); ylabel('Minimum angle (deg)');

[vmax, imax] = max(angl);
plot(incl(imax)*[1,1], [0, vmax*180/pi], 'r-','LineWidth',3);
title(['Best inclination = ' num2str(incl(imax)) ' deg']);
