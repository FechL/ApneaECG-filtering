%% Clear and Add Path
clc; close all;
addpath '/home/aliy/Documents/matlab/mcode';
addpath '/home/aliy/Documents/PhysioNetData/ApneaECG';

%% Parameter
RECORD = './rec/b01';
DUR = 10; % seconds
fs = 250; % sampling rate
% BANDSTOP
F0 = 100; % frekuensi gangguan (dalam Hz)
NOTCHWIDTH = 0.2; % lebar notch (0..1) - semakin besar, notch makin lebar
% FIR
ORDER = 150; % order filter
CUTOFF = 0.64; % cutoff frekuensi untuk FIR (0..1, 1 = Nyquist)
% FIR BANDSTOP
STOP_HZ = [80 124]; % frekuensi yang ingin di-notch (dalam Hz)

%% Load ECG-ID record
[sig, Fs, tm] = rdsamp(RECORD);
idx = tm <= DUR; % 10 detik pertama

y = sig(idx, 1); % raw ECG (10 detik), channel hanya 1 karena tidak ada data yang sudah clean
t = tm(idx);

%% 1) BAND-STOP
fn = fs / 2; % Nyquist frequency
freqRatio = F0 / fn; % ratio notch freq to Nyquist (0..1)

% Compute zeros (di unit circle pada frekuensi gangguan)
notchZeros = [exp(1j * pi * freqRatio), exp(-1j * pi * freqRatio)];

% Compute poles (sedikit masuk ke dalam unit circle agar stabil)
notchPoles = (1 - NOTCHWIDTH) * notchZeros;

bBS = poly(notchZeros); % koef numerator (zeros)
aBS = poly(notchPoles); % koef denominator (poles)

% Filter sinyal (band-stop)
y_bs = filter(bBS, aBS, y);

%% 2) FIR
bFIR = fir1(ORDER, CUTOFF, hann(ORDER + 1));
y_fir = filtfilt(bFIR, 1, y);

%% 3) FIR BAND-STOP
bNotchFIR = fir1(ORDER, STOP_HZ / (fs / 2), 'stop');
y_fir_stop = filtfilt(bNotchFIR, 1, y);

%% Hitung SNR
snr_bs = 10 * log10(mean(y_bs.^2) / (mean((y - y_bs).^2) + eps));
snr_fir = 10 * log10(mean(y_fir.^2) / (mean((y - y_fir).^2) + eps));
snr_fir_stop = 10 * log10(mean(y_fir_stop.^2) / (mean((y - y_fir_stop).^2) + eps));

fprintf('\n==================== HASIL SNR ================\n');
fprintf('SNR Band-Stop IIR : %.2f dB\n', snr_bs);
fprintf('SNR FIR : %.2f dB\n', snr_fir);
fprintf('SNR FIR Band-stop : %.2f dB\n', snr_fir_stop);
fprintf('===============================================\n');

%% Plot

% Plot 1: Spike freqkuensi gangguan
fft_y = abs(fft(y));
f = linspace(0, fs, length(fft_y));
plot(f, fft_y);
xlim([0 124]);

figure('Color', 'black');
tiledlayout(4, 1, 'Padding', 'compact', 'TileSpacing', 'compact');

% Plot 2a: Reference
nexttile
plot(t, y, 'b', 'LineWidth', 1.5); grid on
title('Reference (Raw ECG)', 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'white')
xlabel('Time (s)', 'Color', 'white'); ylabel('ECG (mV)', 'Color', 'white')
set(gca, 'Color', 'black', 'XColor', 'white', 'YColor', 'white', 'GridColor', 'white', 'GridAlpha', 0.3)

% Plot 2b: Band-stop dengan Reference
nexttile
plot(t, y, 'b', 'LineWidth', 1, 'DisplayName', 'Reference'); hold on
plot(t, y_bs, 'g', 'LineWidth', 1.5, 'DisplayName', 'Band-stop');
grid on; legend('Location', 'best', 'FontSize', 10, 'TextColor', 'white', 'EdgeColor', 'white')
title(sprintf('Band-stop Filter (f0=%.0f Hz, width=%.1f) - SNR: %.2f dB', F0, NOTCHWIDTH, snr_bs), 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'white')
xlabel('Time (s)', 'Color', 'white'); ylabel('ECG (mV)', 'Color', 'white')
set(gca, 'Color', 'black', 'XColor', 'white', 'YColor', 'white', 'GridColor', 'white', 'GridAlpha', 0.3)

% Plot 2c: FIR dengan Reference
nexttile
plot(t, y, 'b', 'LineWidth', 1, 'DisplayName', 'Reference'); hold on
plot(t, y_fir, 'g', 'LineWidth', 1.5, 'DisplayName', 'FIR');
grid on; legend('Location', 'best', 'FontSize', 10, 'TextColor', 'white', 'EdgeColor', 'white')
title(sprintf('FIR Filter (order=%d, cutoff=%.1f) - SNR: %.2f dB', ORDER, CUTOFF, snr_fir), 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'white')
xlabel('Time (s)', 'Color', 'white'); ylabel('ECG (mV)', 'Color', 'white')
set(gca, 'Color', 'black', 'XColor', 'white', 'YColor', 'white', 'GridColor', 'white', 'GridAlpha', 0.3)

% Plot 2d: FIR Band-stop dengan Reference
nexttile
plot(t, y, 'b', 'LineWidth', 1, 'DisplayName', 'Reference'); hold on
plot(t, y_fir_stop, 'g', 'LineWidth', 1.5, 'DisplayName', 'FIR Band-stop');
grid on; legend('Location', 'best', 'FontSize', 10, 'TextColor', 'white', 'EdgeColor', 'white')
title(sprintf('FIR Band-stop Filter (%.0f-%.0f Hz) - SNR: %.2f dB', STOP_HZ(1), STOP_HZ(2), snr_fir_stop), 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'white')
xlabel('Time (s)', 'Color', 'white'); ylabel('ECG (mV)', 'Color', 'white')
set(gca, 'Color', 'black', 'XColor', 'white', 'YColor', 'white', 'GridColor', 'white', 'GridAlpha', 0.3)