function [ out] = geHighThetaPhaseCoupling( in )
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

channel=input('Please enter the channel to be analyzed: ');

beluscio_method = 0; % Use beluscio's method to determine theta phase

%% Parameters
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;

theta_threshold = 2; % in sd units
window_size = 2; % in s

deg_bin = 9;
deg_vec = -180:deg_bin:180-deg_bin;
bin_center = deg_bin/2;
deg_vec_plot = deg_vec + bin_center;
nbin = length(deg_vec);

%% Parameters
params.Fs = Fs;            % sampling frequency
params.tapers = [1 1];    % taper parameter TODO double check p 12!!! TW K default[1 1]
params.pad = 4;           %
params.fpass = [4 12];  % frequency range ;
params.err = 0;           % 0 for no error calculated
params.trialave = 0;      % when true average the trials

%% Z-theta scale
theta_scale = linspace(0,4,40);
theta_bin_size = theta_scale(2)-theta_scale(1);
theta_bin_centers = theta_scale+theta_bin_size;
theta_bin_centers(end)=[];

% Frequency bands
theta_band = [4 12];
sgamma_band = [30 59];
fgamma_band = [61 120];

N = 1024; % order
f_n = (1/dt)/2; % Nyquist frequency

theta_band = theta_band./f_n;
sgamma_band = sgamma_band./f_n;       % convert band pass to 0 to 1 value where 1 = f_n
fgamma_band = fgamma_band./f_n;

[theta_B] = fir1(N,theta_band);
[sgamma_B] = fir1(N,sgamma_band);
[fgamma_B] = fir1(N,fgamma_band);

%% Extracting data
data = zscore(in.LFP.Data(:,channel));

%% Filtering
theta = filtfilt(theta_B,1,data);
sgamma = filtfilt(sgamma_B,1,data);
fgamma = filtfilt(fgamma_B,1,data);

if beluscio_method == 1
theta_phase=ge_get_theta_phase(data, Fs);
theta_phase=theta_phase-180;
else
theta_phase=angle(hilbert(theta));
theta_phase = theta_phase*360/(2.0*pi); % Convert to degrees
end
%% Computing power
theta_power = abs(hilbert(theta));
sgamma_power = abs(hilbert(sgamma));
fgamma_power = abs(hilbert(fgamma));

z_theta = theta_power./std(theta_power);
sgamma_power = zscore(sgamma_power);
fgamma_power = zscore(fgamma_power);

%% Compute z-theta histogram distribution
[binned_z_theta,edges] = histcounts(z_theta,theta_scale);

cum_sum_theta = cumsum(binned_z_theta);

Ztheta = binned_z_theta./max(binned_z_theta);
out.Ztheta = Ztheta';
norm_cum_theta = cum_sum_theta./max(cum_sum_theta);
out.norm_cum_theta = norm_cum_theta';
out.theta_bin_centers = theta_bin_centers';

instantaneous_frequency = Fs/(2*pi)*diff(unwrap(angle(hilbert(theta))));
instantaneous_frequency(instantaneous_frequency<4) = NaN;
instantaneous_frequency(instantaneous_frequency>12) = NaN;
instantaneous_frequency(end+1) = NaN;

%% Compute z-theta sorted gamma power
for theta_scale_i = 1:length(theta_scale);  
    theta_scale_idx = find(z_theta >= theta_scale(theta_scale_i) & z_theta < theta_scale(theta_scale_i)+theta_bin_size);  

    mean_sgamma(theta_scale_i) = mean(sgamma_power(theta_scale_idx));  
    mean_fgamma(theta_scale_i) = mean(fgamma_power(theta_scale_idx));
    
    theta_freq(theta_scale_i) = mean(instantaneous_frequency(theta_scale_idx),'omitnan');
end

out.theta_frequency = theta_freq';

mean_sgamma = mean_sgamma - min(mean_sgamma);
mean_fgamma = mean_fgamma - min(mean_fgamma);

    out.sgamma_increase = mean_sgamma';
    out.fgamma_increase = mean_fgamma';

mean_sgamma = cumsum(mean_sgamma)./max(cumsum(mean_sgamma));
mean_fgamma = cumsum(mean_fgamma)./max(cumsum(mean_fgamma));

    out.zsorted_sgamma = mean_sgamma';
    out.zsorted_fgamma = mean_fgamma';
    

%% Windowed analysis
    N = length(data);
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
        power_spectrum = [];
    out.num_phase_epochs = [];
    for nw_i = 1:nw;
        window_index=winstart(nw_i):winstart(nw_i)+Nwin-1;
        
        data_win = data(window_index);
        theta_win = theta(window_index);
        theta_phase_win = theta_phase(window_index);
        theta_power_win = theta_power(window_index);
        z_theta_win = z_theta(window_index);
        sgamma_power_win = sgamma_power(window_index);
        fgamma_power_win = fgamma_power(window_index);
        
        % Pre-allocate and erase previous data
        amp_theta = [];
        PAC_slow_gamma = [];
        PAC_fast_gamma = [];
        
        %% Compute power spectrum
        [power_spectrum(:,end+1),frequency]= mtspectrumc(data_win,params);
        
        if mean(z_theta_win,'omitnan') > theta_threshold; % Only consider theta states
            
            %% Binning the phase angles
            for deg_i = 1:length(deg_vec);
                phase_idx = find(theta_phase_win >= deg_vec(deg_i) & theta_phase_win < deg_vec(deg_i)+deg_bin);
                
                temp_num_phase_epochs(deg_i) = length(phase_idx);
                amp_theta(deg_i) = mean(theta_win(phase_idx),'omitnan');
                PAC_slow_gamma(deg_i) = mean(sgamma_power_win(phase_idx),'omitnan');
                PAC_fast_gamma(deg_i) = mean(fgamma_power_win(phase_idx),'omitnan');
            end
            out.num_phase_epochs(:,end+1) = temp_num_phase_epochs;
            PAC_slow_gamma = PAC_slow_gamma-min(PAC_slow_gamma);
            PAC_slow_gamma = PAC_slow_gamma./sum(PAC_slow_gamma);
            PAC_fast_gamma = PAC_fast_gamma-min(PAC_fast_gamma);
            PAC_fast_gamma = PAC_fast_gamma./sum(PAC_fast_gamma);
            
            MI_sgamma(end+1)=(log(nbin)-(-sum((PAC_slow_gamma/sum(PAC_slow_gamma)).*log((PAC_slow_gamma+eps/sum(PAC_slow_gamma))))))/log(nbin);
            MI_fgamma(end+1)=(log(nbin)-(-sum((PAC_fast_gamma/sum(PAC_fast_gamma)).*log((PAC_fast_gamma+eps/sum(PAC_fast_gamma))))))/log(nbin);
            
            theta_power_time(end+1) = mean(theta_power_win, 'omitnan');
            sgamma_power_time(end+1) = mean(sgamma_power_win, 'omitnan');
            fgamma_power_time(end+1) = mean(fgamma_power_win, 'omitnan');
            theta_amp_time(:,end+1) = amp_theta;
            PAC_slow_gamma_time(:,end+1) = PAC_slow_gamma;
            PAC_fast_gamma_time(:,end+1) = PAC_fast_gamma;
  
        end
    end

    out.num_phase_epochs = mean(out.num_phase_epochs,2);
    out.num_phase_epochs = out.num_phase_epochs./sum(out.num_phase_epochs);
    
    
%% Sort data according to theta power
[theta_power_time,sorting_index] = sort(theta_power_time);
sorting_index(isnan(theta_power_time)) = [];
theta_amp_time = theta_amp_time(:,sorting_index);
PAC_slow_gamma_time = PAC_slow_gamma_time(:,sorting_index);
PAC_fast_gamma_time = PAC_fast_gamma_time(:,sorting_index);

out.mean_MI_sgamma = mean(MI_sgamma,'omitnan');
out.mean_MI_fgamma = mean(MI_fgamma,'omitnan');

out.amp_theta = mean(theta_amp_time,2, 'omitnan');
out.PAC_slow_gamma = mean(PAC_slow_gamma_time,2,'omitnan');
out.PAC_fast_gamma = mean(PAC_fast_gamma_time,2,'omitnan');
out.sgamma_power = mean(sgamma_power_time);
out.fgamma_power = mean(fgamma_power_time);

out.Spectrum = mean(power_spectrum,2,'omitnan');
out.Frequency = frequency';
[Y,I] = max(out.Spectrum);
out.PeakFrequency = out.Frequency(I);

out.Channel = channel;
out.Phases = deg_vec';

%% Plotting the results
figure;
subplot(3,3,1)
plot(out.amp_theta)
title 'Theta amp'

subplot(3,3,2)
plot(out.PAC_slow_gamma)
title 'Slow gamma coupling'

subplot(3,3,3)
plot(out.PAC_fast_gamma)
title 'Fast gamma coupling'

subplot(3,3,4)
plot(out.Frequency,out.Spectrum)
title 'Power spectrum'

subplot(3,3,5)
plot(out.theta_bin_centers,out.Ztheta)
title 'Z theta histogram distribution'

subplot(3,3,6)
plot(out.theta_bin_centers,out.norm_cum_theta)
title 'Z theta cumulative distribution'

subplot(3,3,7)
plot(theta_scale,out.zsorted_sgamma)
title 'Z theta sorted slow gamma'

subplot(3,3,8)
plot(theta_scale,out.zsorted_fgamma)
title 'Z theta sorted fast gamma'
end