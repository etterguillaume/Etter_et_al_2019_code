function [ out ] = ge_stim_spectra( in, varargin )
%GE_STIM_SPECTRA Summary of this function goes here
%   Detailed explanation goes here

channel=input('Please enter the channel to be analyzed (eg: 2 for channel 2): ');
stim_freq = input('Please indicate the stimulation frequency (in Hz): ');

if isempty(varargin);
N_stims = input('Please enter the number of stimulations: ');
    for i = 1:N_stims;
    BL_msg = strcat('Please enter the times (in s) of baseline', num2str(i), ':');
    stim_msg = strcat('Please enter the times (in s) of stimulation', num2str(i), ':');
    BL_segments_times(i,:) = input(BL_msg);
    stim_segments_times(i,:) = input(stim_msg);
    end
else
BL_segments_times = varargin{1};    
stim_segments_times = varargin{2};
N_stims = size(BL_segments_times,1);
end

%% Extracting values from data structure
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;
dt_BL_segments_times = BL_segments_times * Fs;
dt_stim_segments_times = stim_segments_times * Fs;

%% Chronux parameters
params.Fs = Fs;            % sampling frequency
params.tapers = [1 1];    % taper parameter TODO double check p 12!!! TW K default[1 1]
params.pad = 4;           %
params.fpass = [0.1 120];  % frequency range ; default [3 55]
params.err = 0;           % 0 for no error calculated
params.trialave = 0;      % when true average the trials

% Extracting data segments
for i = 1:N_stims;
    BL_span = dt_BL_segments_times(i,1):dt_BL_segments_times(i,2);
    stim_span = dt_stim_segments_times(i,1):dt_stim_segments_times(i,2);
    for j = 1:length(BL_span);
        BL_data(j,i) = in.LFP.Data(BL_span(j),channel);
    end
    for j = 1:length(stim_span);
        stim_data(j,i) = in.LFP.Data(stim_span(j),channel);
    end
end

%% Calculating the spectrogram
% chronux function for the spectrogram for continuous data

for i = 1:N_stims;
[S_BL(i,:),f]= mtspectrumc(BL_data(:,i),params);
[S_stim(i,:),f]= mtspectrumc(stim_data(:,i),params);
end

%% Extracting information from the spectrum
S_BL_mean = mean(S_BL);
S_BL_SEM = std(S_BL)./sqrt(N_stims);
S_stim_mean = mean(S_stim);
S_stim_SEM = std(S_stim)./sqrt(N_stims);

S_stim_ratio = (S_stim_mean./S_BL_mean).*100;

[stim_ratio_max, stim_ratio_max_i] = max(S_stim_ratio);
driven_freq = f(stim_ratio_max_i);

%% Computing power ratio and entrainment fidelity
stim_l = stim_freq - 0.5;
stim_h = stim_freq + 0.5;
stim_peak_idx = find(f >= stim_l & f <= stim_h);
theta_idx = find(f >= 4 & f <= 12);

% Stim ratio
    for i = 1:N_stims;
    stim_ratio(i) = sum(S_stim(i,stim_peak_idx))/sum(S_BL(i,stim_peak_idx))*100;
    end

% Entrainment fidelity
    for i = 1:N_stims;
    fidelity_BL(i) = sum(S_BL(i,stim_peak_idx))/sum(S_BL(i,theta_idx))*100;
    fidelity_stims(i) = sum(S_stim(i,stim_peak_idx))/sum(S_stim(i,theta_idx))*100;
    end

%% Plotting the results
figure
subplot(2,1,1);
plot(f,S_BL_mean, 'color', 'black', 'LineWidth', 2); hold on;
plot(f,S_BL_mean+S_BL_SEM, 'color', 'black', 'LineStyle', '--');
plot(f,S_BL_mean-S_BL_SEM, 'color', 'black', 'LineStyle', '--');
plot(f,S_stim_mean, 'color', 'red', 'LineWidth', 2); hold on;
plot(f,S_stim_mean+S_stim_SEM, 'color', 'red', 'LineStyle', '--');
plot(f,S_stim_mean-S_stim_SEM, 'color', 'red', 'LineStyle', '--');
line([4 4], ylim, 'LineStyle', '--');
line([12 12], ylim, 'LineStyle', '--');
ax=gca;
ax.XLim = [1 120];
ax.XScale = 'log';
ax.YScale = 'linear';
ax.XTick = [1 2 3 4 5 6 7 8 9 10 12 14 16 18 20 25 30 40 50 60 70 80 90 100];
ax.FontSize = 18;
title 'Power spectral density';
xlabel 'Frequency (Hz)';
ylabel 'Power (mV2.Hz-1)'; hold off;

subplot(2,1,2);
plot(f,S_stim_ratio, 'color', 'blue', 'LineWidth', 2); hold on;
line(xlim,[100 100], 'color', 'black', 'LineStyle', '--');
line([4 4], ylim, 'LineStyle', '--');
line([12 12], ylim, 'LineStyle', '--');
ax2=gca;
ax2.XLim = [1 120];
ax2.XScale = 'log';
ax2.FontSize = 18;
ax2.XTick = [1 2 3 4 5 6 7 8 9 10 12 14 16 18 20 25 30 40 50 60 70 80 90 100]; hold off


%% Formating the output
out.Location = in.Location;
out.Channel = in.LFP.ChannelNames(channel);
out.Parameters = params;
out.Spread = in.Spread;
out.SamplingRate = in.LFP.SamplingRate;
out.dt = in.LFP.dt;

out.FrequencyVector = f;
out.BL_spectrum = S_BL;
out.stim_spectrum = S_stim;
out.stim_ratio = S_stim_ratio;
out.Fidelity_baseline = fidelity_BL;
out.Fidelity_stims = fidelity_stims;
out.Stim_ratio_at_peak = stim_ratio;
out.Stim_ratio_max = stim_ratio_max;
out.Driven_frequency = driven_freq;

end

