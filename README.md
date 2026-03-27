---
Author: Fawwas Aliy / 235150300111009
tags:
- biomedic-signal-processing
---
## LK03. Akuisisi dan Pre-Processing ECG Signal

Dari data yang saya dapatkan dari https://physionet.org/, terdapat data sinyal Apnea-ECG dari pasien mengidap penyakit Sleep Apnea yang memiliki frekuensi sampling 100 Hz dan setiap record hanya memiliki 1 channel. Untuk record yang saya uji adalah record 'a01'.

<img
src="img/8897151680dc13a22c5beb67b0c58bbc66d4eeaa.png"
class="wikilink" alt="Pastedimage20260327181930.png" />
<img
src="img/6fb49e1190b7ab2cfea14709c818bb72feb73a97.png"
class="wikilink" alt="Pastedimage20260327181844.png" />

### Script MatLab
``` matlab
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
```
<img
src="img/imggg.png"
class="wikilink" alt="Pastedimage20260327182903.png" />

Supaya frekuensi sampling menjadi 250 Hz, assign parameter fs = menjadi 250 Hz.

Sinyal spike pada 0-124 Hz:
<img
src="img/ac6a184737cfd13cdfd7cab2afbb2d02273e6d89.png"
class="wikilink" alt="Pastedimage20260327182903.png" />
Dari gambar diatas menandakan bahwa sinyal penting berada pada frekuensi 1- (\~80) Hz.

Nilai parameter tiap filter:

1. **Band-stop Filter**
	- karena frekuensi noise berada di atas 80 maka frekuensi noise yang dihilangkan (f0) = 100 Hz dengan,
	- kontrol kedalaman notch = 0.2 (tidak terlalu lebar)

2. **FIR Filter**
	- koefisien filter (order) = 150, cukup untuk transisi halus (tidak terlalu steep/ripple)
	- jika nilai batas atas dari sinyal adalah 80 Hz maka nilai cutoff = 0.64 (0.64 \* 125 = 80 Hz), sehingga Low-pass filter -\> mempertahankan freq ECG (\< 80 Hz)

3. **FIR Band-stop Filter**
	- karena 90-124 Hz diluar band maka range frekuensi yang dihilangkan = 90-124= ±17 Hz dari 107 Hz
	- order sama seperti FIR filter karena kombinasi

### Hasil dan Analisis Eksekusi Script
<img
src="img/c9443b2f0fa04b777f49d77fb90b87dd23aa1599.png"
class="wikilink" alt="Pastedimage20260327183037.png" />
<img
src="img/cabfa9e61a3e110a91043db0dcc511c10fac1efe.png"
class="wikilink" alt="Pastedimage20260327183136.png" />
<img
src="img/863219a09770b5a3074da6b21733ed29dd4c689f.png"
class="wikilink" alt="Pastedimage20260327183248.png" />

Dari hasil gambar diatas menunjukkan hasil dari sinyal ECG dan perbandingan antara filter Band-stop, FIR, dan FIR Band-stop.

1. **Band-Stop (SNR: 12.87 dB)** 
	- Band-stop filter hanya menargetkan satu frekuensi gangguan (100 Hz) dengan lebar notch tidak begitu lebar
	- Desain dengan pole-zero sederhana tidak cukup efektif menghilangkan noise
	- Masih banyak gangguan yang tersisa di sinyal

2.  **FIR Filter (SNR: 18.21 dB)**
    - Menggunakan windowed sinc dengan window Hann
    - Order 150 cukup untuk smoothing
    - Low-pass filter (cutoff di 80 Hz) menjaga sinyal dibawah 80 Hz dan menghilangkan di atasnya

3.  **FIR Band-Stop (SNR: 18.22 dB)**
    - Tidak ada perubahan spesifik ketika digabungkan dengan band-stop

Karena record ini hanya memiliki 1 channel dimana tidak ada anotasi bahwa data telah melalui filter maka SNR hanya membandingkan antara sinyal referensi (raw) dengan sinyal yang sudah difilter oleh script Matlab. Oleh karena itu nilai yang diperoleh lebih tepat disebut SNR improvement.

Dari ketiga jenis filter yang digunakan, nilai SNR menunjukkan bahwa semuanya mampu melakukan proses filtering. Namun, peningkatan SNR yang paling signifikan terlihat ketika filter FIR turut diterapkan dan tidak ada pengaruh signifikan ketika dikombinasikan dengan band-stop.

### Hasil Record Lain
a02
<img
src="img/b4fff25c01e78551e30cb1508cf368bc838a6519.png"
class="wikilink" alt="Pastedimage20260327190132.png" />
a03
<img
src="img/015c87069ddd3729f03bdce8781a31c9bd154586.png"
class="wikilink" alt="Pastedimage20260327190231.png" />
b01
<img
src="img/749e41ffcb83cab58a1d509333358e921fe26a37.png"
class="wikilink" alt="Pastedimage20260327190310.png" />

### Source Code
https://github.com/FechL/ApneaECG-filtering 