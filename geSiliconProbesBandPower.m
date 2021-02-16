function [out] = geSiliconProbesBandPower(in)
%GESILICONPROBESSTIMFREQBANDPOWER Summary of this function goes here
%   Detailed explanation goes here

%% Getting information from user
disp('Length of the current experiment: ');
disp(in.Spread(2));

start = input('Please indicate the starting time of the spectrogram (in s): ');
if start == 0;
    start=in.Spread(1);
end

if isempty(start);
    start=in.Spread(1);
end

stop = input('Please indicate the ending time of the spectrogram (in s). Leave empty if you want to display until the end of the recording: ');
if stop == 0;
    stop=in.Spread(2);
end
if isempty(stop);
    stop=in.Spread(2);
end


%% Parameters
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;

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
    %CSD(:,j)=(2*raw_data(:,i))-(raw_data(:,i+1))-(raw_data(:,i-1))./(d^2);
    CSD(:,j)=zscore((2*raw_data(:,i))-(raw_data(:,i+1))-(raw_data(:,i-1))./(d^2));
    j=j+1;
end

% Calculate depth
depth = [1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16];
depth = depth * d;

depth(end)=[];
depth(1)=[];


%% Compute power spectrum for each layer
    for j = 1:length(depth)
        [spectrum(:,j),f] = mtspectrumc(CSD(:,j),params);    
    end

theta_idx = find(f > 4 & f < 12);
sgamma_idx = find(f > 30 & f < 59);
fgamma_idx = find(f > 61 & f < 120);

for j = 1:length(depth)
   theta_power(j) = mean(spectrum(theta_idx,j));
   sgamma_power(j) = mean(spectrum(sgamma_idx,j));
   fgamma_power(j) = mean(spectrum(fgamma_idx,j));
end


out.depth = depth;
out.frequency = f;
out.theta_power = theta_power;
out.sgamma_power = sgamma_power;
out.fgamma_power = fgamma_power;

end

