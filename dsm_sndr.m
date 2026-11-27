function r = dsm_sndr(v, fs, OSR, fin, FS, doPlot)
%DSM_SNDR  In-band SNDR / SNR / THD of a delta-sigma modulator output (coherent FFT).
%   v      : modulator output at fs, startup transient already removed.
%            The last N = 2^floor(log2(length(v))) samples are used.
%   fin    : input frequency, should be coherent: fin = k*fs/N with integer (odd) k
%   FS     : full-scale amplitude, used for dBFS (default 1)
%   doPlot : true -> plot the output spectrum in dBFS
if nargin < 5 || isempty(FS), FS = 1; end
if nargin < 6, doPlot = false; end

N = 2^floor(log2(numel(v)));
v = double(v(end-N+1:end));  v = v(:) - mean(v);
w = hann(N, 'periodic');
X = fft(v .* w);
P = abs(X(1:N/2+1)).^2;                    % 0-based bin b is P(b+1)

kf = fin/fs*N;  k = round(kf);
if abs(kf - k) > 1e-6
    warning('dsm_sndr:coherence', 'fin*N/fs = %.4f is not an integer; leakage will inflate the noise.', kf);
end
fb   = floor(N/(2*OSR));                   % last in-band bin
nb   = 3;                                  % +/- bins taken per tone (Hann main lobe is +/-1)
tone = @(b) (max(b-nb, 3):min(b+nb, N/2)) + 1;

inb  = (3:fb) + 1;                         % in-band bins, skipping DC leakage (bins 0..2)
Ptot = sum(P(inb));
Psig = sum(P(tone(k)));
Phd  = zeros(1, 9);
for h = 2:9
    if h*k <= fb, Phd(h) = sum(P(tone(h*k))); end
end
Pnd = Ptot - Psig;                         % noise + distortion
Pn  = Pnd - sum(Phd);                      % noise only

r.SNDR  = 10*log10(Psig/Pnd);
r.SNR   = 10*log10(Psig/Pn);
r.THD   = 10*log10(sum(Phd)/Psig);
r.HD2   = 10*log10(Phd(2)/Psig);
r.HD3   = 10*log10(Phd(3)/Psig);
r.ENOB  = (r.SNDR - 1.76)/6.02;
r.Amp   = 2*sqrt(Psig/(N*sum(w.^2)));      % recovered input amplitude
r.AdBFS = 20*log10(r.Amp/FS);
r.N = N;  r.k = k;  r.fb = fb;

if doPlot
    f   = (0:N/2)'*fs/N;
    PdB = 10*log10(P/(FS*sum(w)/2)^2 + 1e-30);   % coherent full-scale sine peaks at 0 dBFS
    semilogx(f(2:end), PdB(2:end));  grid on;  hold on
    xline(fs/(2*OSR), '--');
    xlabel('Frequency (Hz)');  ylabel('dBFS  (NBW = 1.5 f_s/N)');
    title(sprintf('Modulator output: SNDR %.1f dB, SNR %.1f dB, HD3 %.1f dBc', ...
                  r.SNDR, r.SNR, r.HD3));
    hold off
end
end
