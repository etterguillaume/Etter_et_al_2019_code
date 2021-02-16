function [ out ] = ge_SpatialGamma( data, behav_res );
%GE_SPATIALGAMMA Summary of this function goes here
%   Detailed explanation goes here

%% Selecting channel
channel=input('Please enter the channel to be analyzed (eg: 4): ');

%% Parameters
display('Extracting data.....');
spatial_bin_size = 5; % in mm
min_speed = 2;
max_speed = inf;

Fs = data.LFP.SamplingRate;
dt = 1/Fs;

% Filter parameters
N = 1000; % order
f_n = (1/dt)/2; % Nyquist frequency
theta_band = [4 12];
sgamma_band = [30 59];
fgamma_band = [61 120];
epsilon_band = [120 250];

theta_band = theta_band./f_n;
sgamma_band = sgamma_band./f_n;       % convert band pass to 0 to 1 value where 1 = f_n                
fgamma_band = fgamma_band./f_n;
epsilon_band = epsilon_band./f_n;

[theta_B] = fir1(N,theta_band);
[sgamma_B] = fir1(N,sgamma_band);
[fgamma_B] = fir1(N,fgamma_band);
[epsilon_B] = fir1(N,epsilon_band);

LFP_trace = data.LFP.Data(:,channel);
LFP_time = (1:length(LFP_trace))*dt;

position = behav_res.pD.final_nose_positions; % Use nose positions
behav_time = behav_res.frame_times;
speed = behav_res.smoothed_speed;

X_bin_vector = min(position(:,1)):spatial_bin_size:max(position(:,1));
Y_bin_vector = min(position(:,2)):spatial_bin_size:max(position(:,2));

shuffle_data = 1000;
alpha = 0.05;
alpha = alpha/numel(length(X_bin_vector)*length(Y_bin_vector)); % Bonferroni correction
p2z=icdf('normal',1-alpha,0,1);

display('Processing position data.....');
% Interpolate NaNs
     nan_vector = isnan(position(:,1));
     vec_length = 1:size(position,1);
     
     position(nan_vector,1) = interp1(vec_length(~nan_vector), position(~nan_vector,1), vec_length(nan_vector));
     position(nan_vector,2) = interp1(vec_length(~nan_vector), position(~nan_vector,2), vec_length(nan_vector));
     
     % Same for speed vector
     nan_vector = isnan(speed);
     vec_length = 1:size(speed,1);
     
     speed(nan_vector,1) = interp1(vec_length(~nan_vector), speed(~nan_vector,1), vec_length(nan_vector));
     
%% Filtering frequency bands
display('Filtering and extracting power values.....');
theta = filtfilt(theta_B,1,LFP_trace);
sgamma = filtfilt(sgamma_B,1,LFP_trace);
fgamma = filtfilt(fgamma_B,1,LFP_trace);
epsilon = filtfilt(epsilon_B,1,LFP_trace);

%% Hilbert transforms
theta_power = abs(hilbert(theta));
sgamma_power = abs(hilbert(sgamma));
fgamma_power = abs(hilbert(fgamma));
epsilon_power = abs(hilbert(epsilon));
% 
% theta_freq = Fs/(2*pi)*diff(unwrap(angle(hilbert(theta))));
% theta_freq(end+1) = theta_freq(end);
% theta_freq = smooth(theta_freq, 1000);

%% Interpolate mouse position to LFP sampling rate
display('Interpolating data.....');
interpolated_X=interp1(behav_time,position(:,1),LFP_time);
interpolated_Y=interp1(behav_time,position(:,2),LFP_time);
interpolated_speed=interp1(behav_time,speed,LFP_time);

theta_spatial_matrix = zeros(length(Y_bin_vector),length(X_bin_vector));
sgamma_spatial_matrix = zeros(length(Y_bin_vector),length(X_bin_vector));
fgamma_spatial_matrix = zeros(length(Y_bin_vector),length(X_bin_vector));
epsilon_spatial_matrix = zeros(length(Y_bin_vector),length(X_bin_vector));

%% Binning space and finding associated power values
display('Binning space and finding associated power values.....');
for j = 1:length(Y_bin_vector);
    display(num2str(j/length(Y_bin_vector)*100));
    for i = 1:length(X_bin_vector);
    position_idx = find(interpolated_X>X_bin_vector(i)-spatial_bin_size & interpolated_X < X_bin_vector(i)+spatial_bin_size & interpolated_Y>Y_bin_vector(j)-spatial_bin_size & interpolated_Y < Y_bin_vector(j)+spatial_bin_size);
        if ~isempty(position_idx);
        position_idx(interpolated_speed(position_idx)<min_speed)=[];
        position_idx(interpolated_speed(position_idx)>max_speed)=[];
        occupancy(j,i) = length(position_idx)./length(LFP_time);
        theta_spatial_matrix(j,i) = mean(theta_power(position_idx),'omitnan');  
        sgamma_spatial_matrix(j,i) = mean(sgamma_power(position_idx),'omitnan');
        fgamma_spatial_matrix(j,i) = mean(fgamma_power(position_idx),'omitnan');
        epsilon_spatial_matrix(j,i) = mean(epsilon_power(position_idx),'omitnan');
         if shuffle_data;
             for perm_i = 1:shuffle_data;
             shuffled_position_idx=abs(position_idx-floor(rand*length(LFP_time)));
             shuffled_position_idx(shuffled_position_idx==0) = 1; % To make sure no index is zero
             shuffled_theta_spatial_matrix{perm_i}(j,i) = mean(theta_power(shuffled_position_idx),'omitnan');
             shuffled_sgamma_spatial_matrix{perm_i}(j,i) = mean(sgamma_power(shuffled_position_idx),'omitnan');
             shuffled_fgamma_spatial_matrix{perm_i}(j,i) = mean(fgamma_power(shuffled_position_idx),'omitnan');
             shuffled_epsilon_spatial_matrix{perm_i}(j,i) = mean(epsilon_power(shuffled_position_idx),'omitnan');
             end
             
         end
        else
            occupancy(j,i) = 0;
            theta_spatial_matrix(j,i) = NaN;
            sgamma_spatial_matrix(j,i) = NaN;
            fgamma_spatial_matrix(j,i) = NaN;
            epsilon_spatial_matrix(j,i) = NaN;
        end
    end
end

%% Computing MI values
nbin = length(X_bin_vector)*length(Y_bin_vector);

MI_theta=(log(nbin)-(-sum((theta_spatial_matrix(:)/sum(theta_spatial_matrix(:),'omitnan')).*log((theta_spatial_matrix(:)/sum(theta_spatial_matrix(:),'omitnan'))),'omitnan')))/log(nbin);
MI_sgamma=(log(nbin)-(-sum((sgamma_spatial_matrix(:)/sum(sgamma_spatial_matrix(:),'omitnan')).*log((sgamma_spatial_matrix(:)/sum(sgamma_spatial_matrix(:),'omitnan'))),'omitnan')))/log(nbin);
MI_fgamma=(log(nbin)-(-sum((fgamma_spatial_matrix(:)/sum(fgamma_spatial_matrix(:),'omitnan')).*log((fgamma_spatial_matrix(:)/sum(fgamma_spatial_matrix(:),'omitnan'))),'omitnan')))/log(nbin);
MI_epsilon=(log(nbin)-(-sum((epsilon_spatial_matrix(:)/sum(epsilon_spatial_matrix(:),'omitnan')).*log((epsilon_spatial_matrix(:)/sum(epsilon_spatial_matrix(:),'omitnan'))),'omitnan')))/log(nbin);

if shuffle_data;
   for perm_i = 1:shuffle_data;
   shuffled_MI_theta(perm_i)=(log(nbin)-(-sum((shuffled_theta_spatial_matrix{perm_i}(:)/sum(shuffled_theta_spatial_matrix{perm_i}(:),'omitnan')).*log((shuffled_theta_spatial_matrix{perm_i}(:)/sum(shuffled_theta_spatial_matrix{perm_i}(:),'omitnan'))),'omitnan')))/log(nbin);
   shuffled_MI_sgamma(perm_i)=(log(nbin)-(-sum((shuffled_sgamma_spatial_matrix{perm_i}(:)/sum(shuffled_sgamma_spatial_matrix{perm_i}(:),'omitnan')).*log((shuffled_sgamma_spatial_matrix{perm_i}(:)/sum(shuffled_sgamma_spatial_matrix{perm_i}(:),'omitnan'))),'omitnan')))/log(nbin);
   shuffled_MI_fgamma(perm_i)=(log(nbin)-(-sum((shuffled_fgamma_spatial_matrix{perm_i}(:)/sum(shuffled_fgamma_spatial_matrix{perm_i}(:),'omitnan')).*log((shuffled_fgamma_spatial_matrix{perm_i}(:)/sum(shuffled_fgamma_spatial_matrix{perm_i}(:),'omitnan'))),'omitnan')))/log(nbin);
   shuffled_MI_epsilon(perm_i)=(log(nbin)-(-sum((shuffled_epsilon_spatial_matrix{perm_i}(:)/sum(shuffled_epsilon_spatial_matrix{perm_i}(:),'omitnan')).*log((shuffled_epsilon_spatial_matrix{perm_i}(:)/sum(shuffled_epsilon_spatial_matrix{perm_i}(:),'omitnan'))),'omitnan')))/log(nbin);
   end
end

out.z_MI_theta = (MI_theta-mean(shuffled_MI_theta))./std(shuffled_MI_theta);
out.z_MI_sgamma = (MI_sgamma-mean(shuffled_MI_sgamma))./std(shuffled_MI_sgamma);
out.z_MI_fgamma = (MI_sgamma-mean(shuffled_MI_fgamma))./std(shuffled_MI_fgamma);
out.z_MI_epsilon = (MI_sgamma-mean(shuffled_MI_epsilon))./std(shuffled_MI_epsilon);

if isfield(behav_res,'zone_names');
   zone_names = behav_res.zone_names;
   out.zone_names = zone_names; % Output to name later during analysis
   nose_in_zone = behav_res.allZPnose;
   
   out.theta_power(1) = mean(theta_power(nose_in_zone(1,:)),'omitnan'); % power in zone 1
   out.theta_power(2) = mean(theta_power(nose_in_zone(2,:)),'omitnan'); % power in zone 2
   out.theta_power(3) = mean(theta_power(~nose_in_zone(1,:) & ~nose_in_zone(2,:)),'omitnan'); % power outside zones
   
   out.sgamma_power(1) = mean(sgamma_power(nose_in_zone(1,:)),'omitnan'); % power in zone 1
   out.sgamma_power(2) = mean(sgamma_power(nose_in_zone(2,:)),'omitnan'); % power in zone 2
   out.sgamma_power(3) = mean(sgamma_power(~nose_in_zone(1,:) & ~nose_in_zone(2,:)),'omitnan'); % power outside zones  
   
   out.fgamma_power(1) = mean(fgamma_power(nose_in_zone(1,:)),'omitnan'); % power in zone 1
   out.fgamma_power(2) = mean(fgamma_power(nose_in_zone(2,:)),'omitnan'); % power in zone 2
   out.fgamma_power(3) = mean(fgamma_power(~nose_in_zone(1,:) & ~nose_in_zone(2,:)),'omitnan'); % power outside zones
   
   out.epsilon_power(1) = mean(epsilon_power(nose_in_zone(1,:)),'omitnan'); % power in zone 1
   out.epsilon_power(2) = mean(epsilon_power(nose_in_zone(2,:)),'omitnan'); % power in zone 2
   out.epsilon_power(3) = mean(epsilon_power(~nose_in_zone(1,:) & ~nose_in_zone(2,:)),'omitnan'); % power outside zones
   
   out.norm_theta_power(1) = out.theta_power(1)./out.theta_power(3);
   out.norm_theta_power(2) = out.theta_power(2)./out.theta_power(3);
   out.norm_sgamma_power(1) = out.sgamma_power(1)./out.sgamma_power(3);
   out.norm_sgamma_power(2) = out.sgamma_power(2)./out.sgamma_power(3);
   out.norm_fgamma_power(1) = out.fgamma_power(1)./out.fgamma_power(3);
   out.norm_fgamma_power(2) = out.fgamma_power(2)./out.fgamma_power(3);   
   out.norm_epsilon_power(1) = out.epsilon_power(1)./out.epsilon_power(3);
   out.norm_epsilon_power(2) = out.epsilon_power(2)./out.epsilon_power(3);
end

%% Plot the results
figure;
% subplot(2,3,1);
% mouse_path = plot(interpolated_X,interpolated_Y, 'color', [0 0.1 0.3]);
% title 'Mouse path'
%     set (gca,'DataAspectRatio',[1 1 1],'YDir','Reverse',...
%     'XTick',[],...
%     'YTick',[]);
% ax=gca;
% ax.XLim = [min(position(:,1)) max(position(:,1))];
% ax.YLim = [min(position(:,2)) max(position(:,2))];


subplot(2,3,4);
occupancy = imagesc(occupancy);
    colormap 'jet';
    set (gca,'DataAspectRatio',[1 1 1],'YDir','Reverse',...
    'XTick',[],...
    'YTick',[]);
title 'Occupancy'

subplot(2,3,2);
    spatial_theta = imagesc(theta_spatial_matrix);
    colormap 'jet';
    set (gca,'DataAspectRatio',[1 1 1],'YDir','Reverse',...
    'XTick',[],...
    'YTick',[]);
title 'Theta'

subplot(2,3,3);
    spatial_epsilon = imagesc(epsilon_spatial_matrix);
    colormap 'jet';
    set (gca,'DataAspectRatio',[1 1 1],'YDir','Reverse',...
    'XTick',[],...
    'YTick',[]);
title 'Epsilon'

subplot(2,3,5);
    spatial_sgamma = imagesc(sgamma_spatial_matrix);
    colormap 'jet';
    set (gca,'DataAspectRatio',[1 1 1],'YDir','Reverse',...
    'XTick',[],...
    'YTick',[]);
title 'Slow gamma'

subplot(2,3,6);
    spatial_fgamma = imagesc(fgamma_spatial_matrix);
    colormap 'jet';
    set (gca,'DataAspectRatio',[1 1 1],'YDir','Reverse',...
    'XTick',[],...
    'YTick',[]);
title 'Fast gamma'
     
display(p2z);


end

