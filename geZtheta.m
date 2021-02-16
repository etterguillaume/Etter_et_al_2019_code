function [ out ] = geZtheta( in )
%GE_SPEED_WAVELET Summary of this function goes here
%   Detailed explanation goes here
% Selecting time segment
channel=input('Please enter the channel to be analyzed (eg: 4): ');

%% Pre-processing
disp('Processing parameters...');
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;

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

data = in.LFP.Data(:,channel);
%artefacts = zscore(data)>2 | zscore(data)<-2;

%% Filtering
disp('Filtering...'); 
theta = filtfilt(theta_B,1,data);
theta_power = abs(hilbert(theta));
z_theta = theta_power./std(theta_power);
theta_scale = linspace(0,8,400);
theta_bin_size = theta_scale(2)-theta_scale(1);
theta_bin_centers = theta_scale+theta_bin_size;
theta_bin_centers(end)=[];

[binned_z_theta,edges] = histcounts(z_theta,theta_scale);

cum_sum_theta = cumsum(binned_z_theta);

Ztheta = binned_z_theta./max(binned_z_theta);
out.Ztheta = Ztheta';
norm_cum_theta = cum_sum_theta./max(cum_sum_theta);
out.norm_cum_theta = norm_cum_theta';
out.theta_bin_centers = theta_bin_centers';

%% Plot the results

figure;
plot(theta_bin_centers,cum_sum_theta);

figure
plot(theta_bin_centers,Ztheta);

end

