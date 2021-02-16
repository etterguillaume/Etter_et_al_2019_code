function [ out ] = ge_probe_CC( in )
%GE_PROBE_CC Summary of this function goes here
%   Detailed explanation goes here

%% Get user input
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

ref_ch = input('Which channel should be used as reference? Channel 1 by default. ');
if isempty(ref_ch);
    ref_ch = 1;
end

%% Parameters
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;
dt_start = start * Fs;
dt_stop = stop * Fs;
maxlag = 0.5*Fs;

% Filter parameters
f_n = (1/dt)/2; % Nyquist frequency
band = [150 250];

band = band./f_n;

[theta_B] = fir1(1024,band);

%% Extracting input data from the structure
span = dt_start:dt_stop;
SPAN = start:dt:stop;
ch_N = size(in.LFP.Data,2);

channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];
channel_order = fliplr(channel_order);


%% Extracting data from structure

for ch_i=1:ch_N;
    
    for i= 1:length(span);
    data(i,ch_i) = in.LFP.Data(span(i),ch_i);
    end
end

data = data(:,channel_order);

%% Filtering frequency bands
disp('Filtering...');

%for ch_i=1:ch_N;
%    data(:,ch_i) = filtfilt(theta_B,1,data(:,ch_i));
%end

%% Computing cross correlation using the first channel for reference

for ch_i=1:ch_N;
        [CC(:,ch_i),lags] = xcorr(data(:,ref_ch),data(:,ch_i),maxlag, 'none');
end

lags = lags';

[max_CC, loc_CC]=max(CC);

peak_lags_CC = CC(loc_CC);

%% Plot the results
depth = [1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16];
depth = depth * 50;

figure
set(gcf,'Renderer','zbuffer')
pcolor(lags,depth,CC');
shading interp

ax=gca;
ax.FontSize = 18;
ax.YDir = 'reverse';
ax.YScale = 'linear';
xlabel 'Time (ms)';
ylabel 'Depth (um)';
daspect([1 1 1]);

figure
plot(depth',peak_lags_CC'); hold on;
line(xlim, [0 0], 'color', 'r'); hold off

figure
min_CC = min(min(CC,[],1));
max_CC = max(max(CC,[],1));
amp_CC = abs(max_CC - min_CC);

for ch_i=1:ch_i;
    %plot(lags,CC(:,ch_i) - amp_CC*ch_i, 'color', [1/ch_i 0 1-1/ch_i]); hold on;
    figure
    plot(lags,CC(:,ch_i), 'color', [1/ch_i 0 1-1/ch_i]);
end



end

