%% step0_params.m  -  Step 0: ideal baseline, normalized units (Vref = 1, DAC = +/-1)
mdl   = 'dsm_behavioral';        % copy of dsm_behavioral made by step0_setup_model.m

fs    = 10e3;   Ts = 1/fs;
OSR   = 512;
FS    = 1;                  % full scale = DAC level (+/-1)

Nfft  = 2^19;               % modulator samples analysed (52.4 s)
k     = 157;                % odd integer -> coherent input
fin   = k*fs/Nfft;          % 2.9945 Hz
Ain   = 0.707;              % -3 dBFS
Ntr   = 2^14;               % startup samples discarded
Tstop = (Nfft + Ntr - 1)*Ts;

R = OSR;  M = 1;  Ncic = 3; % CIC decimator (matches the model)

%% Integrator parameters (used from step 1 on; these defaults = ideal integrators)
% Discrete Filter blocks implement a switched-capacitor integrator with finite opamp DC gain A:
%   H(z) = e*z^-1/(1 - p*z^-1),  p = (1+(1+cp)/A)/(1+(1+g+cp)/A),  e = 1/(1+(1+g+cp)/A)
% g = Cs/Ci (the gain block in front of the integrator), cp = Cp/Ci (opamp input parasitic).
A1 = inf;   g1 = 0.4;    cp1 = 0.1;    % integrator 1 (input and DAC share Cs = 0.4*Ci)
A2 = inf;   g2 = 0.25;   cp2 = 0.1;    % integrator 2

%% Settling parameters (used from step 2 on; these defaults = ideal settling, no clipping)
% Ntau = (integration-phase length) / tau      -> how many time constants the opamp gets
% c    = SR*tau / Vref                          -> OTA linear range referred to its output:
%        steps larger than c slew first. Class-A diff pair in weak inversion: c ~ 2nUT/(beta*Vref)
% Vmax = output swing limit (units of Vref)
Ntau1 = inf;  c1 = inf;  Vmax1 = inf;          % integrator 1
Ntau2 = inf;  c2 = inf;  Vmax2 = inf;          % integrator 2
