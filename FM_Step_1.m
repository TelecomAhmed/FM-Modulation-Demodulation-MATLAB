clear; clc; close all;

Am = 1;
Ac = 1;
fm = 1000;
fc = 20000;
kf = 6000;
Fs = 1000000;
T = 0.01;

t = 0:1/Fs:T-1/Fs;

delta_f = kf*Am;
beta = delta_f/fm;
BW = 2*(delta_f+fm);

m = Am*cos(2*pi*fm*t);
c = Ac*cos(2*pi*fc*t);
sFM = Ac*cos(2*pi*fc*t + beta*sin(2*pi*fm*t));

fi = fc + kf*m;

disp(beta)
disp(delta_f)
disp(BW)

figure;

subplot(4,1,1);
plot(t*1000,m);
title('Message Signal');
ylabel('Amplitude (V)');
xlim([0 2]);
grid on;

subplot(4,1,2);
plot(t*1000,c);
title('Carrier Signal');
ylabel('Amplitude (V)');
xlim([0 2]);
grid on;

subplot(4,1,3);
plot(t*1000,sFM);
title('FM Modulated Signal');
ylabel('Amplitude (V)');
xlim([0 2]);
grid on;

subplot(4,1,4);
plot(t*1000,fi/1000);
title('Instantaneous Frequency');
ylabel('Frequency (kHz)');
xlabel('Time (ms)');
xlim([0 2]);
grid on;

%% FM Demodulation

dFM = (circshift(sFM,[0,-1]) - ...
       circshift(sFM,[0,1]))*Fs/2;

N = length(dFM);
H = zeros(1,N);
H(1) = 1;

if mod(N,2) == 0
    H(2:N/2) = 2;
    H(N/2+1) = 1;
else
    H(2:(N+1)/2) = 2;
end

env = abs(ifft(fft(dFM).*H));

m_rec = (env-mean(env))/(2*pi*Ac*kf);

err = m-m_rec;
RMSE = sqrt(mean(err.^2));

fprintf('Demodulation RMSE = %.6f V\n',RMSE);

figure;

subplot(3,1,1);
plot(t*1000,env/(2*pi*Ac*1000));
title('Envelope-Based Frequency Estimate');
ylabel('Frequency (kHz)');
xlim([0 2]);
grid on;

subplot(3,1,2);
plot(t*1000,m,'b','LineWidth',1.5);
hold on;
plot(t*1000,m_rec,'r--','LineWidth',1.2);
legend('Original Message','Recovered Message');
title('Original vs Recovered Message');
ylabel('Amplitude (V)');
xlim([0 2]);
grid on;

subplot(3,1,3);
plot(t*1000,err,'k');
title('Recovery Error');
xlabel('Time (ms)');
ylabel('Error (V)');
xlim([0 2]);
grid on;

%% Frequency Spectrum Analysis

N = length(t);
f_spec = (-floor(N/2):ceil(N/2)-1)*Fs/N;

M_spec = abs(fftshift(fft(m)))/N;
C_spec = abs(fftshift(fft(c)))/N;
FM_spec = abs(fftshift(fft(sFM)))/N;

iM = M_spec > 0.001;
iC = C_spec > 0.001;
iFM = FM_spec > 0.001;

figure;

subplot(3,1,1);
stem(f_spec(iM)/1000,M_spec(iM),'filled');
title('Message Signal Spectrum');
ylabel('|M(f)| (V)');
xlim([-4 4]);
grid on;

subplot(3,1,2);
stem(f_spec(iC)/1000,C_spec(iC),'filled');
title('Carrier Signal Spectrum');
ylabel('|C(f)| (V)');
xlim([-35 35]);
grid on;

subplot(3,1,3);
stem(f_spec(iFM)/1000,FM_spec(iFM),'filled');
title('FM Signal Spectrum');
xlabel('Frequency (kHz)');
ylabel('|S_{FM}(f)| (V)');
xlim([-35 35]);
grid on;

[~,iFc] = min(abs(f_spec-fc));

fprintf('FM carrier line (FFT) = %.6f V\n',FM_spec(iFc));
fprintf('FM carrier line (theory) = %.6f V\n',Ac*abs(besselj(0,beta))/2);

positive = f_spec > 0;
inside = positive & (abs(f_spec-fc) <= BW/2);

P_carson = 100*sum(FM_spec(inside).^2)/sum(FM_spec(positive).^2);

fprintf('Power within Carson bandwidth = %.2f%%\n',P_carson);

%% NBFM vs WBFM Comparison

kf_NB = 250;
df_NB = kf_NB*Am;
beta_NB = df_NB/fm;
BW_NB = 2*(df_NB+fm);

sNB = Ac*cos(2*pi*fc*t+beta_NB*sin(2*pi*fm*t));

NB_spec = abs(fftshift(fft(sNB)))/N;

dNB = (circshift(sNB,[0,-1])- ...
       circshift(sNB,[0,1]))*Fs/2;

env_NB = abs(ifft(fft(dNB).*H));

m_rec_NB = (env_NB-mean(env_NB))/(2*pi*Ac*kf_NB);

RMSE_NB = sqrt(mean((m-m_rec_NB).^2));

inside_NB = positive & (abs(f_spec-fc)<=BW_NB/2);

P_carson_NB = 100*sum(NB_spec(inside_NB).^2)/sum(NB_spec(positive).^2);

fprintf('\n--- NBFM vs WBFM ---\n');

fprintf('NBFM: beta = %.2f, deviation = %.0f Hz\n',beta_NB,df_NB);
fprintf('WBFM: beta = %.2f, deviation = %.0f Hz\n',beta,delta_f);

fprintf('Carson bandwidth: NBFM = %.0f Hz, WBFM = %.0f Hz\n',BW_NB,BW);

fprintf('Power within Carson: NBFM = %.2f%%, WBFM = %.2f%%\n',P_carson_NB,P_carson);

fprintf('RMSE: NBFM = %.6f V, WBFM = %.6f V\n',RMSE_NB,RMSE);

fprintf('Average power (1 ohm): NBFM = %.3f W, WBFM = %.3f W\n',mean(sNB.^2),mean(sFM.^2));

iNBpos = positive & (NB_spec>0.001);
iWBpos = positive & (FM_spec>0.001);

figure;

subplot(2,2,1);
plot(t*1000,sNB,'b');
title('NBFM: beta = 0.25');
xlabel('Time (ms)');
ylabel('Amplitude (V)');
xlim([0 2]);
ylim([-1.1 1.1]);
grid on;

subplot(2,2,2);
plot(t*1000,sFM,'r');
title('WBFM: beta = 6');
xlabel('Time (ms)');
ylabel('Amplitude (V)');
xlim([0 2]);
ylim([-1.1 1.1]);
grid on;

subplot(2,2,3);
stem(f_spec(iNBpos)/1000,NB_spec(iNBpos),'b','filled');
title('NBFM Spectrum');
xlabel('Frequency (kHz)');
ylabel('Magnitude (V)');
xlim([8 32]);
ylim([0 0.55]);
grid on;

subplot(2,2,4);
stem(f_spec(iWBpos)/1000,FM_spec(iWBpos),'r','filled');
title('WBFM Spectrum');
xlabel('Frequency (kHz)');
ylabel('Magnitude (V)');
xlim([8 32]);
ylim([0 0.55]);
grid on;