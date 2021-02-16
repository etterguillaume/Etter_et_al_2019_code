function [ out] = geHighThetaPhaseCoupling( in, stim_flag)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

channel=input('Please enter the channel to be analyzed: ');

%% Dealing with stimulations
if stim_flag;
    stim_duration = input('Please indicate the duration of stimulations (eg 2s): ');
    
    display('Detecting TTLs.....');
    events=in.Events.TimeStamps{1};
    events_int=diff(events);
    events_freq=1./events_int;
    
    stims(1)= round(events(1) * Fs);
    
    % Detecting stim start time
    for i=1:length(events)-1;
        if events_freq(i) < 1 && events_freq(i+1)>=1.75; % Detection algorithm: detects sudden increases in TTL frequency ie putatively stimulated epochs
            stims(end+1) =round(events(i+1) * Fs);
        end
    end
    
    % Removing stims that overlap with recording segment edges
    if stims(end)+ stim_duration >= round(stop * Fs)
        stims(end)=[];
    end
    
    if stims(1)- stim_duration <= round(start * Fs)
        stims(1)=[];
    end
    
end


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

%% Analysing RUN periods
data = zscore(in.LFP.Data(:,channel));

theta = filtfilt(theta_B,1,data);
sgamma = filtfilt(sgamma_B,1,data);
fgamma = filtfilt(fgamma_B,1,data);

theta_phase=angle(hilbert(theta));
theta_phase = theta_phase*360/(2.0*pi); % Convert to degrees

theta_power = abs(hilbert(theta));
sgamma_power = abs(hilbert(sgamma));
fgamma_power = abs(hilbert(fgamma));

theta_power = theta_power./std(theta_power);
sgamma_power = zscore(sgamma_power);
fgamma_power = zscore(fgamma_power);

if stim_flag == false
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
    
    for nw_i = 1:nw;
        window_index=winstart(nw_i):winstart(nw_i)+Nwin-1;
        
        theta_win = theta(window_index);
        theta_phase_win = theta_phase(window_index);
        theta_power_win = theta_power(window_index);
        sgamma_power_win = sgamma_power(window_index);
        fgamma_power_win = fgamma_power(window_index);
        
        % Pre-allocate and erase previous data
        amp_theta = [];
        PAC_slow_gamma = [];
        PAC_fast_gamma = [];
        
        if mean(theta_power_win,'omitnan') > theta_threshold; % Only consider theta states
            
            %% Binning the phase angles
            for deg_i = 1:length(deg_vec);
                phase_idx = find(theta_phase_win >= deg_vec(deg_i) & theta_phase_win < deg_vec(deg_i)+deg_bin);
                
                amp_theta(deg_i) = mean(theta_win(phase_idx),'omitnan');
                PAC_slow_gamma(deg_i) = mean(sgamma_power_win(phase_idx),'omitnan');
                PAC_fast_gamma(deg_i) = mean(fgamma_power_win(phase_idx),'omitnan');
            end
            
            MI_sgamma(end+1)=(log(nbin)-(-sum((PAC_slow_gamma/sum(PAC_slow_gamma)).*log((PAC_slow_gamma+eps/sum(PAC_slow_gamma))))))/log(nbin);
            MI_fgamma(end+1)=(log(nbin)-(-sum((PAC_fast_gamma/sum(PAC_fast_gamma)).*log((PAC_fast_gamma+eps/sum(PAC_fast_gamma))))))/log(nbin);
            
            theta_power_time(end+1) = mean(theta_power_win, 'omitnan');
            sgamma_power_time(end+1) = sum(sgamma_power_win, 'omitnan');
            fgamma_power_time(end+1) = sum(fgamma_power_win, 'omitnan');
            theta_amp_time(:,end+1) = amp_theta;
            PAC_slow_gamma_time(:,end+1) = PAC_slow_gamma;
            PAC_fast_gamma_time(:,end+1) = PAC_fast_gamma;
            
        end
    end
end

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

out.Channel = channel;
out.Phases = deg_vec';

%% Plotting the results
figure;plot(out.amp_theta)
figure;plot(out.PAC_slow_gamma)
figure;plot(out.PAC_fast_gamma)
end