[sig, Fs, tm] = rdsamp('a01');
idx = tm <= 10; % 10 detik pertama
plot(tm(idx), sig(idx,:)); grid on
xlabel('Time (s)'); ylabel('ECG')
title('Apnea-ECG: a01 (first 10 seconds)')

