%% PowerConverterSimulation.m
% AC-to-DC rectifier + DC-to-DC buck converter -- switching simulation.
%
% Circuit: 12 V RMS 60 Hz AC (16.97 V peak), source resistance 0.5 ohm
%   -> full-wave bridge rectifier (1N4007, modelled as 0.7 V drop/diode)
%   -> 2200 uF smoothing capacitor (DC bus, ~15 V)
%   -> PWM buck converter (20 kHz, 34% nominal duty, controlled switch
%      Ron = 0.05 ohm, Schottky freewheel diode Vf = 0.4 V,
%      1 mH inductor, 470 uF output capacitor)
%   -> ~5 V DC into a 10 ohm load (~0.5 A)
%
% Method: state variables Vbus, IL, Vout; classical RK4 at dt = 1 us.
% The bridge charges the bus whenever |Vac| - 2*0.7 > Vbus, with
% current (|Vac| - 1.4 - Vbus)/Rs. Buck switch node is Vbus - IL*Ron
% while on and -Vf while off; IL is clamped at zero (the freewheel
% diode blocks reverse current, so discontinuous conduction works).
% No toolboxes required. Low-voltage educational simulation only.
%
% Outputs (../Results/): complete_system_data.csv (every 10 us),
% graphs, and printed steady-state metrics (150-200 ms window).
% A Python mirror of this exact model generated the verified results
% shipped in Results/ (see README); running this script in MATLAB
% reproduces them.

clear; clc; close all;

%% Parameters
Vac_pk = 12*sqrt(2);    % 16.97 V peak (12 V RMS)
f_line = 60;            % Hz
Rs     = 0.5;           % ohm, source resistance
Vd     = 0.7;           % V, bridge diode drop (1N4007)
Cbus   = 2200e-6;       % F, smoothing capacitor
duty   = 0.34;          % nominal duty cycle (17 us / 50 us)
fsw    = 20e3;          % Hz, switching frequency
Ron    = 0.05;          % ohm, switch on-resistance
Vf     = 0.4;           % V, Schottky freewheel diode drop
L      = 1e-3;         % H, buck inductor
Cout   = 470e-6;        % F, output capacitor
Rload  = 10;            % ohm
dt     = 1e-6;          % s, timestep
T      = 0.200;         % s, total simulation time

n = round(T/dt) + 1;
t = (0:n-1)' * dt;
vac = Vac_pk * sin(2*pi*f_line*t);
vbus = zeros(n,1); il = zeros(n,1); vout = zeros(n,1);
iac = zeros(n,1);  vsw = zeros(n,1); pwm = zeros(n,1);

% Derivative function: y = [Vbus; IL; Vout]
deriv = @(tt, y) converterDeriv(tt, y, Vac_pk, f_line, Rs, Vd, Cbus, ...
                                duty, fsw, Ron, Vf, L, Cout, Rload);

y = [0; 0; 0];
for k = 1:n
    on = mod(t(k)*fsw, 1) < duty;
    pwm(k) = 5 * on;
    head = abs(vac(k)) - 2*Vd - y(1);
    irect = max(head, 0) / Rs;
    iac(k) = sign(vac(k)) * irect;
    if on
        vsw(k) = y(1) - y(2)*Ron;
    elseif y(2) > 0
        vsw(k) = -Vf;
    else
        vsw(k) = y(3);
    end
    vbus(k) = y(1); il(k) = y(2); vout(k) = y(3);
    if k == n, break; end
    k1 = deriv(t(k), y);
    k2 = deriv(t(k)+dt/2, y + dt/2*k1);
    k3 = deriv(t(k)+dt/2, y + dt/2*k2);
    k4 = deriv(t(k)+dt,   y + dt*k3);
    y = y + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
    if y(2) < 0, y(2) = 0; end   % diode blocks reverse inductor current
end

%% Steady-state metrics (150-200 ms = 6 full 120 Hz ripple cycles)
m = (t >= 0.150) & (t <= 0.200);
Pout = mean(vout(m).^2 / Rload);
Pin  = mean(vac(m) .* iac(m));
fprintf('DC bus average        : %.3f V\n', mean(vbus(m)));
fprintf('DC bus ripple (pp)    : %.3f V\n', max(vbus(m)) - min(vbus(m)));
fprintf('Output voltage average: %.3f V\n', mean(vout(m)));
fprintf('Output ripple total pp: %.1f mV (120 Hz feedthrough, open loop)\n', ...
        1e3*(max(vout(m)) - min(vout(m))));
fprintf('Inductor current avg  : %.3f A\n', mean(il(m)));
fprintf('Inductor ripple total : %.3f A pp (incl. 120 Hz envelope)\n', ...
        max(il(m)) - min(il(m)));
fprintf('Pout = %.3f W, Pin = %.3f W, efficiency = %.2f %%\n', ...
        Pout, Pin, 100*Pout/Pin);

%% Export data (downsampled to every 10 us)
resultsDir = fullfile(fileparts(mfilename('fullpath')), '..', 'Results');
if ~exist(resultsDir, 'dir'), mkdir(resultsDir); end
idx = 1:10:n;
data = [t(idx), vac(idx), iac(idx), vbus(idx), pwm(idx), vsw(idx), ...
        il(idx), vout(idx)];
header = 'time_s,vac_V,iac_A,vbus_V,pwm_V,vsw_V,il_A,vout_V';
fid = fopen(fullfile(resultsDir, 'complete_system_data.csv'), 'w');
fprintf(fid, '%s\n', header); fclose(fid);
writematrix(data, fullfile(resultsDir, 'complete_system_data.csv'), ...
            'WriteMode', 'append');

%% Graphs
figure; hold on;
plot(t(m)*1e3, vac(m), 'DisplayName', 'AC input (12 V RMS)');
plot(t(m)*1e3, abs(vac(m)), '--', 'DisplayName', '|AC| rectified (ideal)');
plot(t(m)*1e3, vbus(m), 'LineWidth', 1.5, 'DisplayName', 'DC bus (2200 uF)');
xlabel('Time (ms)'); ylabel('Voltage (V)'); grid on; legend('Location','southwest');
title('AC input, rectified waveform and smoothed DC bus');
saveas(gcf, fullfile(resultsDir, 'matlab_fig1_ac_rectified_bus.png'));

figure;
subplot(2,1,1); plot(t*1e3, vout); grid on;
xlabel('Time (ms)'); ylabel('Vout (V)');
title('Output voltage: startup to steady state');
mz = (t >= 0.180) & (t <= 0.18025);
subplot(2,1,2); plot(t(mz)*1e6, il(mz)); grid on;
xlabel('Time (us)'); ylabel('Inductor current (A)');
title('Inductor current ripple (steady state)');
saveas(gcf, fullfile(resultsDir, 'matlab_fig2_output_and_inductor.png'));

function dydt = converterDeriv(tt, y, Vac_pk, f_line, Rs, Vd, Cbus, ...
                              duty, fsw, Ron, Vf, L, Cout, Rload)
    vac_ = Vac_pk * sin(2*pi*f_line*tt);
    on = mod(tt*fsw, 1) < duty;
    head = abs(vac_) - 2*Vd - y(1);
    irect = max(head, 0) / Rs;
    if on
        vs = y(1) - y(2)*Ron;  iFromBus = y(2);
    else
        if y(2) > 0, vs = -Vf; else, vs = y(3); end
        iFromBus = 0;
    end
    dydt = [ (irect - iFromBus)/Cbus;
             (vs - y(3))/L;
             (y(2) - y(3)/Rload)/Cout ];
end
