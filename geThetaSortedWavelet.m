function [ out ] = ge_speed_wavelet( in )
%GE_SPEED_WAVELET Summary of this function goes here
%   Detailed explanation goes here
% Selecting time segment
channel=input('Please enter the channel to be analyzed (eg: 4): ');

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

%% Pre-processing
disp('Processing parameters...');
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;
dt_start = round(start * Fs);
dt_stop = round(stop * Fs);
span = dt_start:dt_stop;

% Hilbert parameters
theta_band = [4 12];
N = 1024; % order
f_n = (1/dt)/2; % Nyquist frequency
theta_band = theta_band./f_n;
[theta_B] = fir1(N,theta_band);

% Wavelet parameters
wav_name = 'cmor1-1.5'; % default: 'cmor1-1.5'
scales = logspace(log10(4),log10(2048), 100); % default 100 steps; 4 - 2048
frequencies = scal2frq(scales, wav_name, dt);

%% Extracting data
disp('Extracting data...'); 

data = in.LFP.Data(span,channel);
%artefacts = zscore(data)>2 | zscore(data)<-2;

%% Filtering
disp('Filtering...'); 
theta = filtfilt(theta_B,1,data);
theta_power = abs(hilbert(theta));
z_theta = theta_power./std(theta_power);

%% Wavelet transform
disp('Wavelet transform...'); 
coefs = cwt(data,scales,wav_name);

total_absolute_energy = abs(coefs).^2; % Total absolute power

%1/f frequency scaling
total_absolute_energy = bsxfun(@times,total_absolute_energy,1./(scales'));
%total_absolute_energy = zscore(total_absolute_energy,0,2);

%% Binning speed and finding associated time indices
disp('Binning theta power and finding associated time indices...');
theta_scale = linspace(0,4,40);
theta_bin_size = theta_scale(2)-theta_scale(1);

for theta_scale_i = 1:length(theta_scale);  
    theta_scale_idx = find(z_theta >= theta_scale(theta_scale_i) & z_theta < theta_scale(theta_scale_i)+theta_bin_size);  
  
    wavpower(:,theta_scale_i) = mean(total_absolute_energy(:,theta_scale_idx),2,'omitnan');
end


%% Plot the results
figure;
set(gcf,'Renderer','zbuffer')
pcolor(theta_scale, frequencies, wavpower);
pbaspect([2 1 1]);
shading interp;
colormap jet;
ax1=gca;
ax1.FontSize = 18;
ax1.YLim = [15 120];
ax1.XTick = [0 1 2 3];
ax1.YTick = [30 60 90 120];
ax1.XLim = [theta_scale(1) theta_scale(end)];
%ax.CLim = [0 1];
ax1.YDir = 'normal';
ax1.YScale = 'linear';
xlabel 'Theta power (z)';
ylabel 'Frequency (Hz)';

figure;
set(gcf,'Renderer','zbuffer')
pcolor(theta_scale, frequencies, wavpower);
pbaspect([2 1 1]);
shading interp;
colormap jet;
ax2=gca;
ax2.FontSize = 18;
ax2.YLim = [1 15];
%ax.XTick = [0 10 20 30];
ax2.XLim = [theta_scale(1) theta_scale(end)];
%ax.CLim = [0 1];
ax2.YDir = 'normal';
ax2.YScale = 'linear';
xlabel 'Theta power (z)';
ylabel 'Frequency (Hz)';

end

