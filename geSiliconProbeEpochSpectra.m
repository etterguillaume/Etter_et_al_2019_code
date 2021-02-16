function [out] = geSiliconProbeEpochSpectra(in)
%GESILICONPROBE Summary of this function goes here
%   Detailed explanation goes here

% M is the matrix sorted make sure its in data x chs orientation
% d is the distance between channels

start = input('Start time:');
stop = input('Stop time:');

%% Parameters
Fs = in.LFP.SamplingRate;
dt=1/Fs;
dt_start = round(start * Fs);
dt_stop = round(stop * Fs);

theta_threshold = 2; % in sd units
ref_channel = 12; % Channel used to control for theta power (pyramidal cell layer)
channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];
channel_order = fliplr(channel_order);

params.Fs = Fs;                   % Sampling rate
params.tapers = [1 1];            % Tapers. Default: [1 1] (no tapers)
params.pad = 4;                   % Default: 4
params.fpass = [1 120];          % Bandpass frequency. Default: [0.1 20]
params.err = [0];                 % 0 for no error calculated
params.trialave = 0;              % When true (1), average the trials
params.movingwin = [2 0.01];       % [TimeWindow Step]. Default [2 0.1]

d = 50; %Distance between sites in um

%% Step 1: Filtering
span = dt_start:dt_stop;

    raw_data = in.LFP.Data(span,channel_order);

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

%% Step 4: compute power spectra on CSD
spectra = [];        
stim_freq = 10;
stim_l = stim_freq - 0.5;
stim_h = stim_freq + 0.5;



    %% Computing the spectrum
    for ch_i = 1:size(CSD,2)
    [spectra(:,ch_i),f] = mtspectrumc(CSD(:,ch_i),params);
    
    stim_peak_idx = find(f >= stim_l & f <= stim_h);
    theta_idx = find(f >= 4 & f <= 12);
    
    fidelity(ch_i) = sum(spectra(stim_peak_idx,ch_i))/sum(spectra(theta_idx,ch_i))*100;
    end

%% Plot the results
figure
pcolor(f,depth, spectra');
shading interp
ax=gca;
ax.FontSize = 18;
colorbar;
ax.XDir = 'normal';
ax.YDir = 'reverse';

title = 'CSD';
%daspect([1 1 1]);

figure
plot(fidelity);


%% Format the output
out.CSD = CSD;
out.Frequency = f;
out.Fs = Fs;
out.Depth = depth;
out.Fidelity = fidelity;
out.Spectra = spectra;


end

