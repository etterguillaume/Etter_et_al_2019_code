function [ out ] = ge_speed_wavelet( in )
%GE_SPEED_WAVELET Summary of this function goes here
%   Detailed explanation goes here
% Selecting time segment
channel=input('Please enter the channel to be analyzed (eg: 4): ');

start = in.Motion.Time_vector(1);
stop = in.Motion.Time_vector(end);

%% Pre-processing
disp('Processing parameters...');
Fs = in.LFP.SamplingRate;
dt = in.LFP.dt;
dt_start = round(start * Fs);
dt_stop = round(stop * Fs); 
span = dt_start:dt_stop;

% Wavelet parameters
wav_name = 'cmor1-1.5'; % default: 'cmor1-1.5'
scales = logspace(log10(4),log10(2048), 100); % default 200 steps; 4 - 2048
frequencies = scal2frq(scales, wav_name, dt);

% Binning parameters
bin_size = 3; % default 0.3
max_speed = 30; %eg 35

%% Extracting data
disp('Extracting data...'); 
span_l=length(span);
for i= 1:span_l;
    data(i,:) = in.LFP.Data(span(i),channel);
end

velocity = in.Motion.Velocity/10; % Converting mm/s to cm/s
time_vector = in.Motion.Time_vector;

% Lag correction
% if ~isempty(in.Motion.lag);
%     time_vector = time_vector + in.Motion.lag; 
% end

time_vector_q = time_vector(1):dt:time_vector(end);
velocity_q = interp1(time_vector,velocity,time_vector_q,'spline');

velocity_q(velocity_q>max_speed)=NaN; % Getting rid of artefactual speed values
velocity_q(velocity_q<0)=NaN;

%% Wavelet transform
disp('Wavelet transform...'); 
coefs = cwt(data,scales,wav_name);

total_absolute_energy = abs(coefs).^2; % Total absolute power

%1/f frequency scaling
total_absolute_energy = bsxfun(@times,total_absolute_energy,1./(scales'));
%total_absolute_energy = zscore(total_absolute_energy,0,2);

%% Binning speed and finding associated time indices
disp('Binning speed and finding associated time indices...');
speed_bins = 0:bin_size:max_speed-bin_size;
bin_center = bin_size/2;
speed_bins = speed_bins + bin_center;
scales_l=length(scales);
speed_bins_l = length(speed_bins);

for scales_i = 1:scales_l;
    for speed_i = 1:speed_bins_l;
    speed_idx = find(velocity_q >= speed_bins(speed_i) & velocity_q < speed_bins(speed_i)+bin_size);
           
    wavspeed_scale_i(speed_i) = mean(total_absolute_energy(scales_i,speed_idx));
    end
    wavspeed(scales_i,:) = wavspeed_scale_i;
end


%% Plot the results
figure;
set(gcf,'Renderer','zbuffer')
pcolor(speed_bins, frequencies, wavspeed);
pbaspect([2 1 1]);
shading interp;
colormap jet;
ax1=gca;
ax1.FontSize = 18;
ax1.YLim = [30 120];
%ax.XTick = [0 10 20 30];
ax1.XLim = [speed_bins(1) speed_bins(end)];
%ax.CLim = [0 1];
ax1.YDir = 'normal';
ax1.YScale = 'linear';
xlabel 'Speed (cm/s)';
ylabel 'Frequency (Hz)';

figure;
set(gcf,'Renderer','zbuffer')
pcolor(speed_bins, frequencies, wavspeed);
pbaspect([2 1 1]);
shading interp;
colormap jet;
ax2=gca;
ax2.FontSize = 18;
ax2.YLim = [1 30];
%ax.XTick = [0 10 20 30];
ax2.XLim = [speed_bins(1) speed_bins(end)];
%ax.CLim = [0 1];
ax2.YDir = 'normal';
ax2.YScale = 'linear';
xlabel 'Speed (cm/s)';
ylabel 'Frequency (Hz)';

end

