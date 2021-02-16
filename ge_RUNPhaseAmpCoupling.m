function [ out] = ge_RUNPhaseAmpCoupling( in )
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

channel=input('Please enter the channel to be analyzed: ');

start = in.Motion.Time_vector(1);
stop = in.Motion.Time_vector(end);

%% Parameters
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;
dt_start = round(start * Fs);
dt_stop = round(stop * Fs); 
span = dt_start:dt_stop;

min_speed = 10;
max_speed = 30; %eg 35

velocity = in.Motion.Velocity/10; % Converting mm/s to cm/s
time_vector = in.Motion.Time_vector;

time_vector_q = time_vector(1):dt:time_vector(end);
velocity_q = interp1(time_vector,velocity,time_vector_q,'spline');

%% Velocity smoothing
velocity_q = smooth(velocity_q,200);

velocity_q(velocity_q>max_speed)=NaN; % Getting rid of artefactual speed values
velocity_q(velocity_q<min_speed)=NaN;

non_RUN_idx = isnan(velocity_q);

% Frequency bands
theta_band = [4 12];
sgamma_band = [30 59];
fgamma_band = [61 120];
epsilon_band = [120 250];

N = 1024; % order
f_n = (1/dt)/2; % Nyquist frequency

theta_band = theta_band./f_n;  
sgamma_band = sgamma_band./f_n;       % convert band pass to 0 to 1 value where 1 = f_n                
fgamma_band = fgamma_band./f_n;
epsilon_band = epsilon_band./f_n;

[theta_B] = fir1(N,theta_band);
[sgamma_B] = fir1(N,sgamma_band);
[fgamma_B] = fir1(N,fgamma_band);
[epsilon_B] = fir1(N,epsilon_band);

%% Analysing RUN periods
data = in.LFP.Data(span,channel);

theta = filtfilt(theta_B,1,data);
sgamma = filtfilt(sgamma_B,1,data);
fgamma = filtfilt(fgamma_B,1,data);
epsilon = filtfilt(epsilon_B,1,data);

theta_phase=angle(hilbert(theta)); 
theta_phase_deg = theta_phase*360/(2.0*pi);

sgamma_power = zscore(abs(hilbert(sgamma)));
fgamma_power = zscore(abs(hilbert(fgamma)));
epsilon_power = zscore(abs(hilbert(epsilon)));
theta=zscore(theta);

theta(non_RUN_idx) = NaN;
sgamma_power(non_RUN_idx) = NaN;
fgamma_power(non_RUN_idx) = NaN;
epsilon_power(non_RUN_idx) = NaN;

deg_bin = 9;
deg_vec = -180:deg_bin:180-deg_bin;
bin_center = deg_bin/2;
deg_vec_plot = deg_vec + bin_center;

%% Binning the phase angles
for deg_i = 1:length(deg_vec);
    phase_idx = find(theta_phase_deg >= deg_vec(deg_i) & theta_phase_deg < deg_vec(deg_i)+deg_bin);
    out.amp_theta(deg_i) = mean(theta(phase_idx),'omitnan');
    out.PAC_slow_gamma(deg_i) = mean(sgamma_power(phase_idx),'omitnan');
    out.PAC_fast_gamma(deg_i) = mean(fgamma_power(phase_idx),'omitnan');
    out.PAC_epsilon(deg_i) = mean(epsilon_power(phase_idx),'omitnan');
end


out.Channel = channel;
out.Phases = deg_vec;



end