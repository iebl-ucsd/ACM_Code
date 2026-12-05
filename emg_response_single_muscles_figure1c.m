%% Plot EMG Responses Muscle by Muscle
clear; close all; addpath(pwd);

% Stim Parameters: 
% C1: 150uA, 968Hz, 500us
% C2: 200uA, 1kHz, 500us
load("6.mat")

%%  Base Waveform
fs = sampling_rate;
f1 = 1000;        % Square-wave frequency (Hz)
T = 1.3;          % Duration (s)

t_sine = 0:1/fs:T-1/fs;
x_sq1 = square(2*pi*f1*t_sine);

f2 = 1 / 1.033e-3;       % 968.05 Hz
Trep = 1.033e-3;         % repetition period
Tpulse = 500e-6;         % pulse width

x_sq2 = double(mod(t_sine, Trep) < Tpulse) * 2 - 1;

interf = x_sq1 + x_sq2;
%% ACM Waveform
fig = figure('Units', 'inches', 'Position', [1 1 24 2],  'Color', 'w');
plot(t_sine, interf, 'Color', 'k', 'LineWidth', 4)
xlim([0.05 0.11])
ylim([-2.5 2.5])
axis off
exportgraphics(gcf, "Response Waveform.jpg", "Resolution", 1200)
close all

%% 968Hz
fig = figure('Units', 'inches', 'Position', [1 1 24 1],  'Color', 'w');
color_sq2 = [51, 51, 153]./255;
plot(t_sine, x_sq2, 'Color', color_sq2, 'LineWidth', 4)
xlim([0.05 0.11])
ylim([-1.25 1.25])
axis off
exportgraphics(gcf, "968Hz Waveform.jpg", "Resolution", 1200)
close all

%% 1kHz
fig = figure('Units', 'inches', 'Position', [1 1 24 1],  'Color', 'w');
color_sq1 = [0, 158, 115]./255;
plot(t_sine, x_sq1, 'Color', color_sq1, 'LineWidth', 4)
xlim([0.05 0.11])
ylim([-1.25 1.25])
axis off
exportgraphics(gcf, "1kHz Waveform.jpg", "Resolution", 1200)
close all
%% Plot Muscles: Tibialis Right
% Muscle Info
%{
1: Left Tibialis
2: Left Bicep
3: Left Vastus
4: Left Semi
5: Left Glutes
6: Left External Oblique
7: Right Gastro
8: Right Tibialis
9: Left Gastro
10: Right Bicep
11: Right Vastus
12: Right Semitendinosus
13: Right Glutes
14: Right External Oblique
%}
stim_points = find(diff(dig(1,:)) == 1);
t_start = t_chunk(stim_points(1));

fs = sampling_rate;          % Sampling frequency
fc = [10 500];      % Passband

[b, a] = butter(4, fc/(fs/2), 'bandpass');
y = filtfilt(b, a, raw')';

fig = figure('Units', 'inches', 'Position', [1 1 24 2],  'Color', 'w');
plot(t_chunk - t_start, y(8,:), 'LineWidth', 3, 'Color', [119, 172, 14]./255)
xlim([0.05 0.11])
ylim([-25 75])
axis off
exportgraphics(gcf, "Tibialis Interference Response.jpg", "Resolution", 1200)
% close all

%% Plot Muscles: Tibialis Right
fig = figure('Units', 'inches', 'Position', [1 1 6 2],  'Color', 'w');

plot(t_chunk - t_start, y(2,:), 'LineWidth', 3, 'Color', [230, 159, 0]./255)
xlim([0.05 0.11])
ylim([-20 20])
axis off
exportgraphics(gcf, "Left Biceps Interference Response.jpg", "Resolution", 1200)
close all

%% Charge per Phase of Interference Waveform

% Stimulation parameters
I_1kHz  = 200;          % uA
I_968Hz = 250;          % uA
PW = 500e-6;            % s

% Convert the normalized waveforms to current (uA)
current_1kHz  = I_1kHz  * x_sq1;
current_968Hz = I_968Hz * x_sq2;

% Total interference current
current_interf = current_1kHz + current_968Hz;

% Keep ONLY the negative phase, converted to positive magnitude
negative_current = max(-current_interf, 0);

% Time step
dt = 1/fs;

% Find negative-phase start/end indices
start_idx = [];
end_idx = [];

for k = 2:length(negative_current)

    if negative_current(k) > 0 && negative_current(k-1) == 0
        start_idx(end+1) = k;
    end

    if negative_current(k) == 0 && negative_current(k-1) > 0
        end_idx(end+1) = k - 1;
    end

end

% Match complete phases only
nPulses = min(length(start_idx), length(end_idx));

% Integrate each negative phase
charge_nC = zeros(1,nPulses);

for k = 1:nPulses
    charge_nC(k) = sum(negative_current(start_idx(k):end_idx(k))) ...
                   * dt * 1e3;   % uA*s -> nC
end

%% Plot charge per negative phase

% Plot charge per phase
fig = figure('Units','inches', 'Position',[1 1 24 2], 'Color','w');

scatter(t_sine(start_idx(1:nPulses)), charge_nC, 50, 'filled', 'MarkerFaceColor','k');

xlim([0.05 0.11])
ylim([0 max(charge_nC)*1.15])

axis off
exportgraphics(fig, 'Response Charge per Phase.jpg', 'Resolution',1200);

% close(fig)
