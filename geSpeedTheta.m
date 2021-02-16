function [ out ] = ge_speed_hilbert( in )
%GE_SPEED_SPECTRUM Summary of this function goes here
%   Detailed explanation goes here
channel=input('Please enter the channel to be analyzed (eg: 4): ');

start = in.Motion.Time_vector(1);
stop = in.Motion.Time_vector(end);

%% Parameters
disp('Extracting parameters...');
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;
dt_start = round(start * Fs);
dt_stop = round(stop * Fs); 
span = dt_start:dt_stop;
SPAN = start:dt:stop;

% Binning parameters
bin_size = 0.03;
max_speed = 20;

% Filter parameters
N = 1024; % order
f_n = (1/dt)/2; % Nyquist frequency
theta_band = [4 12];

theta_band = theta_band./f_n;

[theta_B] = fir1(N,theta_band);

%% Extracting data
disp('Extracting data...');

    data = zscore(in.LFP.Data(span,channel));

% Interpolating speed/time vectors to fit LFP sampling rate
velocity = in.Motion.Velocity/10; % Converting mm/s to cm/s
time_vector = in.Motion.Time_vector;

% Lag correction
 %if ~isempty(in.Motion.lag);
 %    time_vector = time_vector + in.Motion.lag; 
 %end

speed_time_vector_q = time_vector(1):dt:time_vector(end);
velocity_q = interp1(time_vector,velocity,speed_time_vector_q,'spline');
velocity = velocity_q;

velocity_q(velocity_q>max_speed)=max_speed; % Getting rid of artefactual speed values
velocity_q(velocity_q<0)=0;

%% Filtering frequency bands
% Z score to normalize the data
disp('Filtering...');
theta = filtfilt(theta_B,1,data);

%% Hilbert transforms
disp('Hilbert transform...');
theta_power = abs(hilbert(theta));

%% Binning speed and finding associated time indices
disp('Binning speed and finding associated time indices...');
speed_bins = 0:bin_size:max_speed;
bin_center = bin_size/2;
speed_bins = speed_bins + bin_center;


for speed_i = 1:length(speed_bins);  
    speed_idx = find(velocity_q >= speed_bins(speed_i) & velocity_q < speed_bins(speed_i)+bin_size);  
    
    mean_theta_speed(speed_i) = mean(theta_power(speed_idx));
end

[fitting_curve,GOF] = fit(speed_bins',mean_theta_speed','poly1');

%% Plot the results
disp('Plotting the results...');
figure
%scatter(speed_bins,mean_theta_speed,100,'.','MarkerFaceColor', [0.5 0.5 0.5]); hold on
plot(fitting_curve,speed_bins,mean_theta_speed);
title 'Theta';
xlabel 'cm/s';
ylabel 'Power (z)';

%% Formatting the output
disp('Formatting the output...');

out.Bin_size = bin_size;
out.Max_speed = max_speed;
out.Speed_bins = speed_bins';
out.RSquared = GOF.rsquare;

out.Theta = mean_theta_speed;

end

