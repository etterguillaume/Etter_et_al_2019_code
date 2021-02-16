function [ out ] = ge_wavelet_spectrogram( in )
%GE_WSPECTROGRAM Summary of this function goes here
% Coucou c'est guigui. Note: Use Matlab integrated 'findpeaks' function
% instead of the Chronux one. Thanks you.

%% Getting user information
channel=input('Please enter the channel to be analyzed: ');

disp('Length of the current experiment: ');
disp(in.Spread(2));

start = input('Please indicate the starting time of the spectrogram (in s): ');    
if start == 0
   start=in.Spread(1);
end

if isempty(start)
   start=in.Spread(1);
end

stop = input('Please indicate the ending time of the spectrogram (in s). Leave empty if you want to display until the end of the recording: ');   
if stop == 0
   stop=in.Spread(2);
end

if isempty(stop)
   stop=in.Spread(2);
end

%% Parameters
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;
dt_start = round(start * Fs);
dt_stop = round(stop * Fs);
wav_name = 'cmor1-1.5';
scales = logspace(log10(1),log10(2048), 512);
frequencies = scal2frq(scales, wav_name, dt);

% Filter parameters
theta_band = [4 12];
slow_gamma_band = [30 59];
fast_gamma_band = [61 120];

f_n = (1/dt)/2;             % nyquist frequency

theta_band = theta_band./f_n;
slow_gamma_band = slow_gamma_band./f_n;
fast_gamma_band = fast_gamma_band./f_n;

[theta_B] = fir1(100,theta_band);
[slow_gamma_B] = fir1(100,slow_gamma_band);
[fast_gamma_B] = fir1(100,fast_gamma_band);

%% Extracting input data from the structure
span = dt_start:dt_stop;
SPAN = start:dt:stop;

    data = in.LFP.Data(span,channel);
    
theta = filtfilt(theta_B,1,data);
sgamma = filtfilt(slow_gamma_B,1,data);
fgamma = filtfilt(fast_gamma_B,1,data);

theta_phase = angle(hilbert(theta))*360/(2.0*pi);

theta_phase_belluscio = ge_get_theta_phase(data,Fs)
theta_phase_belluscio = theta_phase_belluscio - 180;

%% Extracting wavelet coeficients
coefs = cwt(data,scales,wav_name);
total_absolute_energy = abs(coefs).^2;

%% Ploting the results
figure
subplot(6,1,1)
plot(SPAN,data,'color','k')
plt1=gca;
subplot(6,1,2)
plot(SPAN,theta_phase,'color',[0 0 0])
plt2=gca;
subplot(6,1,3)
plot(SPAN,theta_phase_belluscio,'color',[0 0 0])
plt3=gca;
subplot(6,1,4)
plot(SPAN,theta,'color',[0.8 0 0])
plt4=gca;
subplot(6,1,5)
plot(SPAN,sgamma,'color',[0 0.8 0])
plt5=gca;
subplot(6,1,6)
plot(SPAN,fgamma,'color',[0 0 0.8])
plt6=gca;
linkaxes([plt1 plt2 plt3 plt4 plt5 plt6], 'x')

figure
plot(theta_phase_belluscio-theta_phase)
set(gca,'XLim',[-180 180])

figure
pcolor(SPAN, frequencies, total_absolute_energy);
pbaspect([2 1 1]);
shading flat
colormap viridis;
ax2=gca;
ax2.FontSize = 18;
ax2.YDir = 'Normal';
%ax2.YLim = [frequencies(end) 120];
ax2.YLim = [15 120];

xlabel 'Time (s)';
ylabel 'Frequency (Hz)';

figure
pcolor(SPAN, frequencies, total_absolute_energy);
pbaspect([2 1 1]);
shading flat
colormap viridis;
ax3=gca;
ax3.FontSize = 18;
ax3.YDir = 'Normal';
%ax2.YLim = [frequencies(end) 120];
ax3.YLim = [1 15];

xlabel 'Time (s)';
ylabel 'Frequency (Hz)';

end

