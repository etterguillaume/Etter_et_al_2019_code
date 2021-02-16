function [out] = geSiliconProbe(in)
%GESILICONPROBE Summary of this function goes here
%   Detailed explanation goes here

% M is the matrix sorted make sure its in data x chs orientation
% d is the distance between channels



%% Parameters
theta_threshold = 2; % in sd units
ref_channel = 12; % Channel used to control for theta power (pyramidal cell layer)
channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];

Fs = in.LFP.SamplingRate;
dt=1/Fs;
dt_start = in.Spread(1) * Fs;
dt_stop = in.Spread(2) * Fs;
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

N = 500;                   % order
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

for i = 1:16;
    raw_data(:,i) = filtfilt(broad_B,1,in.LFP.Data(:,i));
end

span = dt_start:dt_stop;
SPAN = round(span./Fs);

%% Step 2: Order the data
raw_data = raw_data(:,channel_order);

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
    sgamma(:,i) = filtfilt(sgamma_B,1,CSD(:,i));
    fgamma(:,i) = filtfilt(fgamma_B,1,CSD(:,i));
    
    theta_power(:,i) = abs(hilbert(theta(:,i)));
    sgamma_power(:,i) = abs(hilbert(sgamma(:,i)));
    fgamma_power(:,i) = abs(hilbert(fgamma(:,i)));
    
    theta_power(:,i) = theta_power(:,i)./std(theta_power(:,i));
    sgamma_power(:,i) = zscore(sgamma_power(:,i));
    fgamma_power(:,i) = zscore(fgamma_power(:,i));
end

%% Step 5: compute gamma power over theta phases
N = size(CSD,1);
Nwin=round(Fs*window_size); % number of samples in window
Nstep=round(window_size*Fs); % number of samples to step through
winstart=1:Nstep:N-Nwin+1;
nw=length(winstart);

% Pre-allocate memory
theta_amp_time = [];
theta_power_time = [];
PAC_slow_gamma_time = [];
PAC_fast_gamma_time = [];
sgamma_power_time = [];
fgamma_power_time = [];
MI_sgamma = [];
MI_fgamma = [];

for nw_i = 1:nw;
    window_index=winstart(nw_i):winstart(nw_i)+Nwin-1;
    
    theta_win = theta(window_index,:);
    theta_phase_win = theta_phase(window_index,:);
    theta_power_win = theta_power(window_index,:);
    sgamma_power_win = sgamma_power(window_index,:);
    fgamma_power_win = fgamma_power(window_index,:);
    
    % Pre-allocate and erase previous data
    amp_theta = [];
    PAC_slow_gamma = [];
    PAC_fast_gamma = [];
    
    % Determining if this is a theta state
    if mean(theta_power_win(:,ref_channel),'omitnan') > theta_threshold; % Only consider theta states
        
        %% Binning the phase angles
        for ch_i = 1:size(CSD,2)
            for deg_i = 1:length(deg_vec);
                phase_idx = find(theta_phase_win(:,ch_i) >= deg_vec(deg_i) & theta_phase_win(:,ch_i) < deg_vec(deg_i)+deg_bin);
                
                amp_theta(deg_i,ch_i) = mean(theta_win(phase_idx,ch_i),'omitnan');
                PAC_slow_gamma(deg_i,ch_i) = mean(sgamma_power_win(phase_idx,ch_i),'omitnan');
                PAC_fast_gamma(deg_i,ch_i) = mean(fgamma_power_win(phase_idx,ch_i),'omitnan');
            end
            
            MI_sgamma(end+1,ch_i)=(log(nbin)-(-sum((PAC_slow_gamma(:,ch_i)/sum(PAC_slow_gamma(:,ch_i))).*log((PAC_slow_gamma(:,ch_i)+eps/sum(PAC_slow_gamma(:,ch_i)))))))/log(nbin);
            MI_fgamma(end+1,ch_i)=(log(nbin)-(-sum((PAC_fast_gamma(:,ch_i)/sum(PAC_fast_gamma(:,ch_i))).*log((PAC_fast_gamma(:,ch_i)+eps/sum(PAC_fast_gamma(:,ch_i)))))))/log(nbin);
            
            %theta_power_time(end+1) = mean(theta_power_win, 'omitnan');
            %sgamma_power_time(end+1) = sum(sgamma_power_win, 'omitnan');
            %fgamma_power_time(end+1) = sum(fgamma_power_win, 'omitnan');
            %theta_amp_time(:,end+1) = amp_theta;
            %PAC_slow_gamma_time(:,end+1) = PAC_slow_gamma;
            %PAC_fast_gamma_time(:,end+1) = PAC_fast_gamma;
        end
    end
end



%% Plot the results
figure


%% Format the output
out.CSD = CSD;
out.Fs = Fs;
out.d = d;


end

