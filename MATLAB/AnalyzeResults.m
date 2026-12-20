%% AnalyzeResults.m
% Analyse exported converter data (Results/complete_system_data.csv,
% produced by PowerConverterSimulation.m or its Python mirror).
% Computes steady-state averages, ripple, power and efficiency over
% the 150-200 ms window and saves summary graphs. No toolboxes.

clear; clc; close all;

resultsDir = fullfile(fileparts(mfilename('fullpath')), '..', 'Results');
% Prefer the real LTspice export (same column format); fall back to
% the MATLAB/Python-model export.
ltFile = fullfile(resultsDir, 'ltspice_complete_system_data.csv');
if exist(ltFile, 'file')
    data = readmatrix(ltFile);
    fprintf('Analysing LTspice export: %s\n', ltFile);
else
    data = readmatrix(fullfile(resultsDir, 'complete_system_data.csv'));
end
% Columns: time_s, vac_V, iac_A, vbus_V, pwm_V, vsw_V, il_A, vout_V
t = data(:,1); vac = data(:,2); iac = data(:,3); vbus = data(:,4);
il = data(:,7); vout = data(:,8);
Rload = 10;   % ohm

m = (t >= 0.150) & (t <= 0.200);   % 6 full 120 Hz ripple cycles
Pout = mean(vout(m).^2 / Rload);   % mean(Vout^2 / R)
Pin  = mean(vac(m) .* iac(m));     % mean(Vac * Iac), sign included

fprintf('--- Steady state (150-200 ms) ---\n');
fprintf('DC bus:  avg %.3f V, ripple %.3f V pp (min %.3f, max %.3f)\n', ...
        mean(vbus(m)), max(vbus(m))-min(vbus(m)), min(vbus(m)), max(vbus(m)));
fprintf('Vout:    avg %.3f V, total ripple %.1f mV pp\n', ...
        mean(vout(m)), 1e3*(max(vout(m))-min(vout(m))));
fprintf('IL:      avg %.3f A, total ripple %.3f A pp\n', ...
        mean(il(m)), max(il(m))-min(il(m)));
fprintf('Iout avg %.3f A\n', mean(vout(m))/Rload);
fprintf('Pout %.3f W, Pin %.3f W, losses %.3f W, efficiency %.2f %%\n', ...
        Pout, Pin, Pin-Pout, 100*Pout/Pin);

% Note: total output ripple is dominated by 120 Hz bus feedthrough
% through the open-loop buck; the 20 kHz switching ripple component
% is only ~8.5 mV pp (see Results/results_summary.txt). The exported
% 10 us sampling cannot resolve switching ripple -- use the full-rate
% simulation or LTspice waveform for that.

figure;
subplot(2,1,1); hold on;
plot(t(m)*1e3, vac(m), 'DisplayName', 'AC input');
plot(t(m)*1e3, vbus(m), 'LineWidth', 1.5, 'DisplayName', 'DC bus');
xlabel('Time (ms)'); ylabel('Voltage (V)'); grid on; legend;
title('Steady state: AC input and DC bus');
subplot(2,1,2);
plot(t(m)*1e3, vout(m)); grid on;
xlabel('Time (ms)'); ylabel('Vout (V)');
title('Steady state: output voltage (120 Hz ripple visible)');
saveas(gcf, fullfile(resultsDir, 'matlab_analysis_steady_state.png'));

% Experiment table, if present
expFile = fullfile(resultsDir, 'experiments.csv');
if exist(expFile, 'file')
    fprintf('\nExperiment sweep results are in Results/experiments.csv\n');
    fprintf('(duty / load / frequency / smoothing-capacitor sweeps).\n');
end
