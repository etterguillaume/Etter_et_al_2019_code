function [out] = geSiliconProbeWaveletSpectrum(in)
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

channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];
channel_order = flipud(channel_order);

wav_name = 'cmor1-1.5';
scales = logspace(log10(4),log10(2048), 512);
frequencies = scal2frq(scales, wav_name, dt);

d = 50; %Distance between sites in um

f_band = [2 300]; %[2 300];
    N = 1000;                   % order
    f_n = (1/dt)/2;             % nyquist frequency
    f_band = f_band./f_n;       % convert band pass to 0 to 1 value where 1 = f_n
    
    [B] = fir1(N,f_band);

%% Step 1: Filtering
span = dt_start:dt_stop;
raw_data = in.LFP.Data(span,channel_order);

for ch_i = 1:16
    raw_data(:,ch_i) = filtfilt(B,1,raw_data(:,ch_i));
end

%% Step 2: Compute CSD over the whole session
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

%% Step 3: compute power spectra on CSD
    for ch_i = 1:size(CSD,2)
    coefs = cwt(CSD(:,ch_i),scales,wav_name);
    power = abs(coefs).^2;        
    spectra(:,ch_i) = sum(power,2);
    end

%% Plot the results
figure
pcolor(frequencies,depth, spectra');
shading interp
ax=gca;
ax.FontSize = 18;
colorbar;
ax.XDir = 'normal';
ax.XLim = [2 120];
ax.YDir = 'reverse';
title = 'Wavelet power CSD';
%daspect([1 1 1]);

%% Format the output
out.CSD = CSD;
out.Frequency = f;
out.Fs = Fs;
out.Depth = depth;
out.Fidelity = fidelity;
out.Spectra = spectra;


end

