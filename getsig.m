function [x, t] = getsig(out, name)
%GETSIG  Read a To Workspace signal from a SimulationOutput in any save format.
s = out.get(name);
if isa(s, 'timeseries')
    x = s.Data;  t = s.Time;
elseif isstruct(s)                  % Structure With Time
    x = s.signals.values;  t = s.time;
else                                % Array
    x = s;  t = [];
end
x = double(squeeze(x));  x = x(:);
t = double(t(:));
end
