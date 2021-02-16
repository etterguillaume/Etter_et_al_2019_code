function [out] = geSiliconProbeEpoch(in)
%GESILICONPROBE Summary of this function goes here
%   Detailed explanation goes here

% M is the matrix sorted make sure its in data x chs orientation
% d is the distance between channels

zscore_gamma = true;

start = input('Start time:');
stop = input('Stop time:');

%% Parameters
%theta_threshold = 2; % in sd units
%ref_channel = 12; % Channel used to control for theta power (pyramidal cell layer)
channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];
channel_order = fliplr(channel_order);

Fs = in.LFP.SamplingRate;
dt=1/Fs;
dt_start = start * Fs;
dt_stop = stop * Fs;
d = 50; %Distance between sites in um

window_size = 2; % in s

deg_bin = 9;
deg_vec = -180:deg_bin:180-deg_bin;
bin_center = deg_bin/2;
deg_vec_plot = deg_vec + bin_center;
nbin = length(deg_vec);

% Frequency bands
broad_band = [2 250];
theta_band = [4 12];
sgamma_band = [30 59];
fgamma_band = [61 120];

N = 1000;                   % order
f_n = (1/dt)/2;             % nyquist frequency
broad_band = broad_band./f_n;       % convert band pass to 0 to 1 value where 1 = f_n

theta_band = theta_band./f_n;
sgamma_band = sgamma_band./f_n;       % convert band pass to 0 to 1 value where 1 = f_n
fgamma_band = fgamma_band./f_n;

[broad_B] = fir1(N,broad_band);
[theta_B] = fir1(N,theta_band);
[sgamma_B] = fir1(N,sgamma_band);
[fgamma_B] = fir1(N,fgamma_band);

%% Step 1: Filtering
span = dt_start:dt_stop;
SPAN = round(span./Fs);

for i = 1:16;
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

%% Step 4: Filtering CSD in other frequency bands
    for i=1:size(CSD,2)
        theta(:,i) = filtfilt(theta_B,1,CSD(:,i));
        theta_phase(:,i) = angle(hilbert(theta(:,i)));
        theta_phase(:,i) = theta_phase(:,i)*360/(2.0*pi); % Convert to degrees
        %theta_phase(:,i) = ge_get_theta_phase(CSD(:,i),1000);
        %theta_phase(:,i) = theta_phase(:,i) - 180;
        sgamma(:,i) = filtfilt(sgamma_B,1,CSD(:,i));
        fgamma(:,i) = filtfilt(fgamma_B,1,CSD(:,i));
        
        theta_power(:,i) = abs(hilbert(theta(:,i)));
        sgamma_power(:,i) = abs(hilbert(sgamma(:,i)));
        fgamma_power(:,i) = abs(hilbert(fgamma(:,i)));
        
        theta_power(:,i) = theta_power(:,i)./std(theta_power(:,i));
        if zscore_gamma
            sgamma_power(:,i) = zscore(sgamma_power(:,i));
            fgamma_power(:,i) = zscore(fgamma_power(:,i));
        end
    end

%% Step 5: compute gamma power over theta phases
MI_sgamma = [];
MI_fgamma = [];
% Pre-allocate and erase previous data
amp_theta = [];
PAC_slow_gamma = [];
PAC_fast_gamma = [];

%% Binning the phase angles
    for ch_i = 1:size(CSD,2)
        for deg_i = 1:length(deg_vec);
            phase_idx = find(theta_phase(:,ch_i) >= deg_vec(deg_i) & theta_phase(:,ch_i) < deg_vec(deg_i)+deg_bin);
            
            amp_theta(deg_i,ch_i) = mean(theta(phase_idx,ch_i),'omitnan');
            PAC_slow_gamma(deg_i,ch_i) = mean(sgamma_power(phase_idx,ch_i),'omitnan');
            PAC_fast_gamma(deg_i,ch_i) = mean(fgamma_power(phase_idx,ch_i),'omitnan');
        end
    end

%% Plot the results
% figure
% pcolor(span,depth, CSD');
% shading interp
% ax1=gca;
% ax1.FontSize = 18;
% colorbar;
% ax1.XDir = 'normal';
% ax1.YDir = 'reverse';
% title = 'CSD';
% daspect([1 1 1]);

figure
pcolor(deg_vec_plot,depth,amp_theta');
shading interp
ax2=gca;
ax2.FontSize = 18;
colorbar;
ax2.XDir = 'normal';
ax2.YDir = 'reverse';
title = 'Theta';
daspect([1 1 1]);

figure
pcolor(deg_vec_plot,depth,PAC_slow_gamma');
shading interp
ax3=gca;
ax3.FontSize = 18;
colorbar;
ax3.XDir = 'normal';
ax3.YDir = 'reverse';
title = 'Slow gamma power';
daspect([1 1 1]);

figure
pcolor(deg_vec_plot,depth,PAC_fast_gamma');
shading interp
ax4=gca;
ax4.FontSize = 18;
colorbar;
ax4.XDir = 'normal';
ax4.YDir = 'reverse';
title = 'Fast gamma power';
daspect([1 1 1]);


%% Format the output
out.CSD = CSD;
out.Fs = Fs;
out.d = d;


end

