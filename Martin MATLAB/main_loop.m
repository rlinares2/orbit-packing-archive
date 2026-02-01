clear all; close all; clc;

minSat = 200;
maxSat = 250;
N = maxSat - minSat + 1;
NSAT = linspace(minSat, maxSat, N);

Ns  = zeros(1, N);
No  = zeros(1, N);
Nso = zeros(1, N);
Nc  = zeros(1, N);
ang = zeros(1, N);
incl= zeros(1, N);

size(No)
cw=1;
k=0;
disp(['Ns         No          Nso           Nc          Inc       Ang']);
for NS = NSAT
    if length(factor(NS)) > 1, % avoids prime numbers
        k = k + 1;
        Ns(k) = NS;
        [ang(k), No(k), Nso(k), Nc(k), incl(k)] = find_best_2dLFC(NS);
        disp(num2str([NS, No(k), Nso(k), Nc(k), incl(k)*cw ang(k)*cw]));
    end
end
Ns = Ns(1:k); No = No(1:k); Nso = Nso(1:k); Nc = Nc(1:k); 
ang = ang(1:k); incl = incl(1:k);

MS = 8;
figure(1);
subplot(1,3,1), plot(Ns, No, 'k*', Ns, No, 'kO', 'MarkerSize', MS); grid on;
xlabel('Number of satellites'); ylabel('Number of orbit planes (N_o)');
subplot(1,3,2), plot(Ns, Nso, 'k*', Ns, Nso, 'kO', 'MarkerSize', MS); grid on;
xlabel('Number of satellites'); ylabel('Number of satellites/orbit (N_{so})');
subplot(1,3,3), plot(Ns, Nc, 'k*', Ns, Nc, 'kO', 'MarkerSize', MS); grid on;
xlabel('Number of satellites'); ylabel('Condition number (N_c)');

figure(2);
subplot(1,2,1), plot(Ns, incl*cw, 'k*', Ns, incl*cw, 'kO', 'MarkerSize', MS); grid on;
xlabel('Number of satellites'); ylabel('Orbit inclination (deg)');
subplot(1,2,2), plot(Ns, ang*cw, 'k*', Ns, ang*cw, 'kO', 'MarkerSize', MS); grid on;
xlabel('Number of satellites'); ylabel('Minimum angle (deg)');
