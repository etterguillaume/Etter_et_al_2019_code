function [out] = geSiliconProbesStimFreqBandPower(in)
%GESILICONPROBESSTIMFREQBANDPOWER Summary of this function goes here
%   Detailed explanation goes here

stim_duration = input('Please indicate the duration of stimulations (eg 2s): ');
stim_frequency = input('Please indicate the stimulation frequency in Hz (eg 10): ');

start=in.Spread(1);
stop=in.Spread(2);

%% Parameters
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;

stim_duration = round(stim_duration * Fs);

channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];
channel_order = fliplr(channel_order);
d = 50; %Distance between sites in um

dt_start = start * Fs;
dt_stop = stop * Fs;
span = dt_start:dt_stop;

%% Chronux parameters
params.Fs = Fs;            % sampling frequency
params.tapers = [1 1];    % taper parameter TODO double check p 12!!! TW K default[1 1]
params.pad = 4;           %
params.fpass = [1 120];  % frequency range ; default [3 55]
params.err = 0;           % 0 for no error calculated
params.trialave = 0;      % when true average the trials

% Filter parameters
broad_band = [2 250];

f_n = (1/dt)/2;             % nyquist frequency

broad_band = broad_band./f_n;

[broad_B] = fir1(1000,broad_band);

%% Extracting data
display('Extracting and filtering data.....');

%% Step 1: Filtering
for i = 1:16
    raw_data(:,i) = filtfilt(broad_B,1,in.LFP.Data(:,i));
end

%% Step 2: Order the data
raw_data = raw_data(span,channel_order);

%% Step 3: Compute CSD over the whole session
% Formula used
%CSD(x,t)= (?(2(x,t)-(x+d,t)-(x-d,t))/((d)2)

j=1;
for i=2:size(raw_data,2)-1;
    CSD(:,j)=(2*raw_data(:,i))-(raw_data(:,i+1))-(raw_data(:,i-1))./(d^2);
    j=j+1;
end

% Calculate depth
depth = [1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16];
depth = depth * d;

depth(end)=[];
depth(1)=[];

%% Extracting event times
display('Detecting TTLs.....');
events=in.Events.TimeStamps{1};
events_int=diff(events);
events_freq=1./events_int;

stims(1)= round(events(1) * Fs);

%% Detecting stim start time
for i=1:length(events_freq)-1;
    if events_freq(i) < 1 && events_freq(i+1)>=1.75; % Detection algorithm: detects sudden increases in TTL frequency ie putatively stimulated epochs
        stims(end+1) = round(events(i+1) * Fs);
    end
end

%% Removing stims that overlap with recording segment edges
if stims(end)+ stim_duration >= round(stop * Fs)
    stims(end)=[];
end

if stims(1)- stim_duration <= round(start * Fs)
    stims(1)=[];
end

%% Processing stimulations
for i = 1:length(stims)
    BL_span = stims(i)-stim_duration:stims(i);
    stim_span = stims(i):stims(i)+stim_duration;
    
    for j = 1:length(depth)
        [BL_spectrum{i}(:,j),f] = mtspectrumc(CSD(BL_span,j),params);
        [stim_spectrum{i}(:,j),f] = mtspectrumc(CSD(stim_span,j),params);        
    end
end

for i = 1:length(stims)
   if i == 1
   BL_spectrum_mean =  BL_spectrum{i};
   stim_spectrum_mean =  stim_spectrum{i};
   else
   BL_spectrum_mean =  BL_spectrum_mean + BL_spectrum{i};
   stim_spectrum_mean =  stim_spectrum_mean + stim_spectrum{i};
   end
end

out.BL_spectrum_mean = BL_spectrum_mean'./length(stims);
out.stim_spectrum_mean = stim_spectrum_mean'./length(stims);

%% Computing power ratio and entrainment fidelity
    stim_l = stim_frequency - 0.5;
    stim_h = stim_frequency + 0.5;
    stim_peak_idx = find(f >= stim_l & f <= stim_h);
    theta_idx = find(f >= 4 & f <= 12);
    slow_gamma_idx = find(f >= 30 & f <= 60);
    fast_gamma_idx = find(f >= 60 & f <= 120);

for i = 1:length(stims)
    for j = 1:length(depth)
        if stim_frequency < 12 & stim_frequency > 4
        fidelity(i,j) = sum(stim_spectrum{i}(stim_peak_idx,j))/sum(stim_spectrum{i}(theta_idx,j))*100;
        end
        percent_baseline_power(i,j) = sum(stim_spectrum{i}(stim_peak_idx,j))/sum(BL_spectrum{i}(stim_peak_idx,j))*100;
        stim_power(i,j) = mean(stim_spectrum{i}(stim_peak_idx,j));
        BL_theta_power(i,j) =  mean(BL_spectrum{i}(theta_idx,j));
        BL_slow_gamma_power(i,j) = mean(BL_spectrum{i}(slow_gamma_idx,j));
        BL_fast_gamma_power(i,j) = mean(BL_spectrum{i}(fast_gamma_idx,j));
        stim_theta_power(i,j) =  mean(stim_spectrum{i}(theta_idx,j));
        stim_slow_gamma_power(i,j) = mean(stim_spectrum{i}(slow_gamma_idx,j));
        stim_fast_gamma_power(i,j) = mean(stim_spectrum{i}(fast_gamma_idx,j));
        percent_theta_power(i,j) = sum(stim_spectrum{i}(theta_idx,j))./sum(BL_spectrum{i}(theta_idx,j))*100;
        percent_slow_gamma_power(i,j) = sum(stim_spectrum{i}(slow_gamma_idx,j))./sum(BL_spectrum{i}(slow_gamma_idx,j))*100;
        percent_fast_gamma_power(i,j) = sum(stim_spectrum{i}(fast_gamma_idx,j))./sum(BL_spectrum{i}(fast_gamma_idx,j))*100;
        baseline_power_at_freq(i,j) = mean(BL_spectrum{i}(stim_peak_idx,j));
    end
end

out.BL_power_at_freq = baseline_power_at_freq;
out.stim_power_at_freq = stim_power;
out.mean_stim_power_at_freq = mean(stim_power,1);
out.SEM_stim_power_at_freq = std(stim_power,[],1)./sqrt(length(stims));

out.mean_BL_power_at_freq = mean(baseline_power_at_freq,1);
out.SEM_BL_power_at_freq = std(baseline_power_at_freq,[],1)./sqrt(length(stims));

if stim_frequency < 12 & stim_frequency > 4
out.mean_fidelity = mean(fidelity,1);
out.SEM_fidelity = std(fidelity,[],1)./sqrt(length(stims));
end

out.theta.mean_BL_theta_power = mean(BL_theta_power,1);
out.theta.SEM_BL_theta_power = std(BL_theta_power,[],1)./sqrt(length(stims));
out.slow_gamma.mean_BL_slow_gamma_power = mean(BL_slow_gamma_power,1);
out.slow_gamma.SEM_BL_slow_gamma_power = std(BL_slow_gamma_power,[],1)./sqrt(length(stims));
out.fast_gamma.mean_BL_fast_gamma_power = mean(BL_fast_gamma_power,1);
out.fast_gamma.SEM_BL_fast_gamma_power = std(BL_fast_gamma_power,[],1)./sqrt(length(stims));

out.theta.mean_stim_theta_power = mean(stim_theta_power,1);
out.theta.SEM_stim_theta_power = std(stim_theta_power,[],1)./sqrt(length(stims));
out.slow_gamma.mean_stim_slow_gamma_power = mean(stim_slow_gamma_power,1);
out.slow_gamma.SEM_stim_slow_gamma_power = std(stim_slow_gamma_power,[],1)./sqrt(length(stims));
out.fast_gamma.mean_stim_fast_gamma_power = mean(stim_fast_gamma_power,1);
out.fast_gamma.SEM_stim_fast_gamma_power = std(stim_fast_gamma_power,[],1)./sqrt(length(stims));

out.theta.mean_percent_theta_power = mean(percent_theta_power,1);
out.theta.SEM_percent_theta_power = std(percent_theta_power,[],1)./sqrt(length(stims));
out.slow_gamma.mean_percent_slow_gamma_power = mean(percent_slow_gamma_power,1);
out.slow_gamma.SEM_percent_slow_gamma_power = std(percent_slow_gamma_power,[],1)./sqrt(length(stims));
out.fast_gamma.mean_percent_fast_gamma_power = mean(percent_fast_gamma_power,1);
out.fast_gamma.SEM_percent_fast_gamma_power = std(percent_fast_gamma_power,[],1)./sqrt(length(stims));
out.mean_percent_baseline_power = mean(percent_baseline_power,1);
out.SEM_percent_baseline_power = std(percent_baseline_power,[],1)./sqrt(length(stims));
out.N = length(stims);
out.depth = depth;
out.frequency = f;


%% Plot stuff
figure
pcolor(f,depth,out.BL_spectrum_mean);
shading flat
ax1=gca;
ax1.XLim = [1 120];
ax1.XScale = 'log';
ax1.YScale = 'linear';
ax1.YDir = 'reverse';
ax1.XTick = [1 2 3 4 5 6 7 8 9 10 12 14 16 18 20 25 30 40 50 60 70 80 90 100];
ax1.FontSize = 18;

figure
pcolor(f,depth,out.stim_spectrum_mean);
shading flat
ax2=gca;
ax2.XLim = [1 120];
ax2.XScale = 'log';
ax2.YScale = 'linear';
ax2.YDir = 'reverse';
ax2.XTick = [1 2 3 4 5 6 7 8 9 10 12 14 16 18 20 25 30 40 50 60 70 80 90 100];
ax2.FontSize = 18;

end

