function vnext = int_step(xin, v, prm)
% One clock cycle of a switched-capacitor integrator:
%   finite DC gain (leak + gain error), single-pole settling with slew limit, output clipping.
% xin : integrator input, already multiplied by g (the gain block in front, e.g. 0.4*(u-v))
% v   : integrator output before this cycle (from the Unit Delay)
% prm = [A g cp Ntau c Vmax]
%   A    opamp DC gain (V/V)                 g  = Cs/Ci         cp = Cp/Ci
%   Ntau integration-phase length / tau      c  = SR*tau/Vref   Vmax = swing limit (x Vref)
A = prm(1);  g = prm(2);  cp = prm(3);  Ntau = prm(4);  c = prm(5);  Vmax = prm(6);

den = 1 + (1+g+cp)/A;
p   = (1 + (1+cp)/A)/den;        % leak
e   = 1/den;                     % gain error
D   = (p-1)*v + e*xin;           % step the output should make this cycle (fully settled)
a   = abs(D);
S   = c*Ntau;                    % largest step slewing alone can make in one phase (x Vref)

if isinf(Ntau)                   % infinitely fast opamp
    reach = min(a, S);
else
    if a <= c                    % small step: linear settling only
        reach = a*(1 - exp(-Ntau));
    else                         % slew until the slope falls to SR, then settle exponentially
        t0 = a/S - 1/Ntau;       % slewing time (fraction of the phase)
        if t0 < 1
            reach = a - c*exp(-(1 - t0)*Ntau);
        else
            reach = S;           % slewing for the whole phase
        end
    end
end
vnext = v + sign(D)*reach;
vnext = min(max(vnext, -Vmax), Vmax);
end