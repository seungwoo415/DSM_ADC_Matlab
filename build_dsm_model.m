function build_dsm_model(ABCD, mdl, N, ftest, amp)
% BUILD_DSM_MODEL  Build an ideal discrete-time delta-sigma modulator in
% Simulink from a Schreier Delta-Sigma Toolbox ABCD matrix (1-bit quantizer).
%
%   ABCD  : (order+1) x (order+2) matrix, e.g. ABCDs from scaleABCD
%   mdl   : model name (default 'dsm_ideal')
%   N     : number of samples to simulate
%   ftest : input tone, in FFT bins (cycles per N samples)
%   amp   : input amplitude (full scale = 1)
%
% Loop, matching simulateDSM:
%   y(n)   = C*x(n) + D1*u(n)
%   v(n)   = +1 if y(n) >= 0, else -1
%   x(n+1) = A*x(n) + B1*u(n) + B2*v(n)
%
% The State-Space block is given D = 0 so it has no direct feedthrough
% (this avoids an algebraic loop). D1*u is added separately with a Gain.
% Outputs logged to the workspace: v_sl (bitstream) and y_sl (quantizer input).

if nargin < 2 || isempty(mdl),   mdl = 'dsm_ideal'; end
if nargin < 3 || isempty(N),     N = 16384;         end
if nargin < 4 || isempty(ftest), ftest = 8;         end
if nargin < 5 || isempty(amp),   amp = 0.5;         end

order = size(ABCD,1) - 1;
assert(size(ABCD,2) == order + 2, 'ABCD must be (order+1) x (order+2).');

A  = ABCD(1:order, 1:order);
B  = ABCD(1:order, order+1:order+2);   % [B1 B2]
C  = ABCD(order+1, 1:order);
D1 = ABCD(order+1, order+1);
D2 = ABCD(order+1, order+2);
assert(D2 == 0, 'D2 must be 0 (delay-free loop otherwise). Not supported here.');

% start from a clean model
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl);
open_system(mdl);

% ---- blocks ----
add_block('simulink/Sources/Sine Wave', [mdl '/u'], ...
    'SineType', 'Time based', ...
    'Amplitude', num2str(amp, 17), ...
    'Frequency', num2str(2*pi*ftest/N, 17), ...   % rad/sample (Ts = 1)
    'Phase', '0', 'Bias', '0', 'SampleTime', '1', ...
    'Position', [30 60 80 90]);

add_block('simulink/Signal Routing/Mux', [mdl '/Mux'], ...
    'Inputs', '2', 'Position', [140 70 145 130]);

add_block('simulink/Discrete/Discrete State-Space', [mdl '/Loop'], ...
    'A',  mat2str(A, 17), ...
    'B',  mat2str(B, 17), ...
    'C',  mat2str(C, 17), ...
    'D',  mat2str(zeros(1,2)), ...
    'X0', mat2str(zeros(order,1)), ...
    'SampleTime', '1', ...
    'Position', [190 70 270 130]);

add_block('simulink/Math Operations/Gain', [mdl '/D1'], ...
    'Gain', num2str(D1, 17), ...
    'Position', [190 170 240 200]);

add_block('simulink/Math Operations/Sum', [mdl '/Sum'], ...
    'Inputs', '++', 'IconShape', 'round', ...
    'Position', [320 100 340 130]);

add_block('simulink/Sources/Constant', [mdl '/Plus1'],  ...
    'Value', '1',  'Position', [390 40 420 60]);
add_block('simulink/Sources/Constant', [mdl '/Minus1'], ...
    'Value', '-1', 'Position', [390 160 420 180]);

% 1-bit quantizer: pass input 1 (+1) when control >= 0, else input 3 (-1)
add_block('simulink/Signal Routing/Switch', [mdl '/Quant'], ...
    'Criteria', 'u2 >= Threshold', 'Threshold', '0', ...
    'Position', [460 85 510 145]);

add_block('simulink/Sinks/To Workspace', [mdl '/v_out'], ...
    'VariableName', 'v_sl', 'SaveFormat', 'Array', ...
    'MaxDataPoints', 'inf', 'SampleTime', '1', ...
    'Position', [570 95 640 125]);
add_block('simulink/Sinks/To Workspace', [mdl '/y_out'], ...
    'VariableName', 'y_sl', 'SaveFormat', 'Array', ...
    'MaxDataPoints', 'inf', 'SampleTime', '1', ...
    'Position', [380 215 450 245]);

% ---- wiring ----
add_line(mdl, 'u/1',     'Mux/1',   'autorouting', 'on');
add_line(mdl, 'u/1',     'D1/1',    'autorouting', 'on');
add_line(mdl, 'Mux/1',   'Loop/1',  'autorouting', 'on');
add_line(mdl, 'Loop/1',  'Sum/1',   'autorouting', 'on');
add_line(mdl, 'D1/1',    'Sum/2',   'autorouting', 'on');
add_line(mdl, 'Sum/1',   'Quant/2', 'autorouting', 'on');
add_line(mdl, 'Plus1/1', 'Quant/1', 'autorouting', 'on');
add_line(mdl, 'Minus1/1','Quant/3', 'autorouting', 'on');
add_line(mdl, 'Quant/1', 'Mux/2',   'autorouting', 'on');   % feedback v
add_line(mdl, 'Quant/1', 'v_out/1', 'autorouting', 'on');
add_line(mdl, 'Sum/1',   'y_out/1', 'autorouting', 'on');

% ---- solver ----
set_param(mdl, ...
    'SolverType', 'Fixed-step', ...
    'Solver', 'FixedStepDiscrete', ...
    'FixedStep', '1', ...
    'StopTime', num2str(N-1), ...
    'ReturnWorkspaceOutputs', 'on');

save_system(mdl);
fprintf('Built and saved Simulink model "%s" (order %d, %d samples).\n', mdl, order, N);
end