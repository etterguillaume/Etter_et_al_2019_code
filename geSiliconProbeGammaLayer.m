function [out]=geSiliconProbeGammaLayer(in)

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
dt=1/Fs;
dt_start = start * Fs;
dt_stop = stop * Fs;
d = 50; %Distance between sites in um

%% Filtering
    f_band = [30 60];
    N = 1000;                   % order
    f_n = (1/dt)/2;             % nyquist frequency
    f_band = f_band./f_n;       % convert band pass to 0 to 1 value where 1 = f_n
    
    [B] = fir1(N,f_band);
    
    for i = 1:16
        in.LFP.Data(:,i) = filtfilt(B,1,in.LFP.Data(:,i));
        in.LFP.Data(:,i) = abs(hilbert(in.LFP.Data(:,i)));
    end

channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];
channel_order = fliplr(channel_order);

span = dt_start:dt_stop;

data = in.LFP.Data(span,channel_order);

%CSD(x,t)= (?(2(x,t)-(x+d,t)-(x-d,t))/((d)2)

j=1;
for i=2:size(data,2)-1
    CSD(j,:)=(2*data(:,i))-(data(:,i+1))-(data(:,i-1))./(d^2);
    j=j+1;
end


depth = [1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16];
depth = depth * d;
depth(end)=[];
depth(1)=[];

%% Plot the results
figure
pcolor(span,depth, CSD);
shading interp
ax=gca;
ax.FontSize = 18;
colorbar;
ax.XDir = 'normal';
ax.YDir = 'normal';
title = 'CSD';
%pbaspect([1 1 1]);


figure;
CSDamp= max(CSD(1,:))-min(CSD(1,:));
for i=1:14;
    if i == 1;
        plot(CSD(i,:),'color', 'k'); hold on;
    else
        plot(CSD(i,:)+i*CSDamp,'color', 'k');
    end
end
title = 'CSD traces';

%% Format the output
out.CSD = CSD;
out.Fs = Fs;
out.d = d;
