clc; clear;

% === 基本參數 ===
Ts = 200e-12;          % sample period
SD = 0.03 * Ts;        % 隨機相位誤差的標準差
phi_m = 0.02 * Ts;     % PD量化
phi = 0.02 * Ts;       % 平均相位差
u = ((2*SD^2 - phi_m^2)/(sqrt(2*pi)*SD^3)) * phi;  % 領先和落後的機率密度加總
KPD = 3/(4*u);         % 考慮detector density(3/4)
KPI = Ts/64;            % PI gain
D = 1.1*Ts;               % loop delay
Wc = 2 * pi * 4.8e6;  % 4.8 MHz
PM_deg = 72;            % 72 degrees
tan_PM = tand(PM_deg);

% === Loop Gain 計算 ===
Ki = (Ts * Wc^2) / (KPD * KPI * tan_PM);
Kp = sqrt((tan_PM * Ki) / (KPD * KPI * Ts)) + Ki * D;


fprintf('Kp = %.3e\n', Kp);
fprintf('Ki  = %.3e\n', Ki);
fprintf('Kp/ki  = %.3e\n', Kp/Ki);
fprintf('KPD = %.4f\n', KPD);

% === 開迴路傳遞函數 G(s) ===
s = tf('s');
OLG = KPD * KPI * ((s*(Kp - Ki*D) + (Ki/Ts)) / s^2);

% === Bode Plot ===
figure;
margin(OLG);
grid on;
title('PI-Base Open-Loop Bode Plot');

% 
% % === 頻率點設定 ===
f = logspace(5, 11, 1000);    % 10^5 Hz ~ 10^11 Hz
w = 2 * pi * f;
% 
% % === 開迴路頻率響應 LG(jw) ===
[mag_LG, phase_LG] = bode(OLG, w);
mag_LG = squeeze(mag_LG);
phase_LG = squeeze(phase_LG);
LG_complex = mag_LG .* exp(1j * deg2rad(phase_LG));

% === JTRAN 計算 ===
H_tran = LG_complex ./ (1 + LG_complex);
JTRAN_mag = abs(H_tran);
JTRAN_dB = 20 * log10(JTRAN_mag);

% === 找出 -3dB 頻寬點（等效 0dB 的轉換點）===
idx_bw = find(JTRAN_dB <= -3, 1, 'first');  % 最早低於0 dB的index
bw_freq_Hz = f(idx_bw);                    % 頻寬點 (Hz)
bw_freq_MHz = bw_freq_Hz / 1e6;            % 轉成 MHz

% === 畫圖 ===
figure;
semilogx(f/1e6, JTRAN_dB, 'b', 'LineWidth', 2); hold on;  % 改為 MHz
xline(bw_freq_Hz/1e6, '--k', 'LineWidth', 1.5);           % 加垂直線
text(bw_freq_Hz/1e6, -10, ...
    sprintf('Jitter-Tracking BW = %.2f MHz', bw_freq_MHz), ...
    'Color', 'k', 'FontSize', 10, 'HorizontalAlignment', 'left');

% === 格式設定 ===
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB)');
title('Bode Diagram');
legend('JTRAN');
grid on;
ylim([-80 5]);



% === JTOL 計算 ===
JTOL_complex = 0.5*(1 + LG_complex);
JTOL_UI = abs(JTOL_complex);

figure;
semilogx(f/1e6, JTOL_UI, 'r', 'LineWidth', 2); hold on;

% === 加入 JTOL Mask ===
f_mask = [30e3, 3e6, 625e6];       % 頻率點 [Hz]
JTOL_mask_UI = [5, 0.05, 0.05];    % 對應 UI 容忍度

f_dense = logspace(log10(f_mask(1)), log10(f_mask(end)), 1000);
JTOL_mask_interp = interp1(log10(f_mask), log10(JTOL_mask_UI), log10(f_dense), 'linear');
JTOL_mask_interp = 10.^JTOL_mask_interp;

semilogx(f_dense/1e6, JTOL_mask_interp, '--k', 'LineWidth', 2); 
legend('Proposed', 'CEI-56G-VSR-PAM4 JTOL Mask');

% === 軸標籤與格式 ===
xlabel('Jitter Frequency (MHz)');
ylabel('Tolerance (UI)');
title('Jitter Tolerance');
grid on;

set(gca, 'YScale', 'log');  % Y 軸為 log scale
yticks([1e-2 1e-1 1e0 1e1]);
yticklabels({'10^{-2}', '10^{-1}', '10^0', '10^1'});
ylim([1e-2 10]);
