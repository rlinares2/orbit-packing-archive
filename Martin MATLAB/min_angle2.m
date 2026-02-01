function BestSepAngle = min_angle2(No, Nso, Nc, incl)

%% Computes the minimum angle separation during the repetition period

BestCosSepAngle = cos(2*pi/Nso);

for k = 1:No-1
    delta = 2*pi*k/No;
    x = sin(incl)^2*sin(delta/2)^2 + cos(delta);
    y =-cos(incl)*sin(delta);
    
    l = (Nso*atan2(y,x) + Nc*delta)/(2*pi);
    l1 = ceil(l);
    l2 = floor(l);
    phi1 = (2*pi*l1-Nc*delta)/Nso;
    phi2 = (2*pi*l2-Nc*delta)/Nso;
    f1 = sin(incl)^2*sin(delta/2)^2 + x*cos(phi1) + y*sin(phi1);
    f2 = sin(incl)^2*sin(delta/2)^2 + x*cos(phi2) + y*sin(phi2);
    BestCosSepAngle = max([f1, f2, BestCosSepAngle]);
    
    l = (-Nso*atan2(y,x) + Nc*delta)/(2*pi);
    l1 = ceil(l);
    l2 = floor(l);
    phi1 = (2*pi*l1-Nc*delta)/Nso;
    phi2 = (2*pi*l2-Nc*delta)/Nso;
    f1 = sin(incl)^2*sin(delta/2)^2 + x*cos(phi1) + y*sin(phi1);
    f2 = sin(incl)^2*sin(delta/2)^2 + x*cos(phi2) + y*sin(phi2);
    BestCosSepAngle = max([f1, f2, BestCosSepAngle]);
end

BestSepAngle = acos(BestCosSepAngle);

end
