function [ out ] = ge_coupling(in)
%GE_CFC Summary of this function goes here
%   Detailed explanation goes here

is_CSD = false;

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
channel_order = [1 15 9 14 10 13 11 12 8 16 7 2 6 3 5 4];
channel_order = fliplr(channel_order);

d = 50; %distance between sites in um

Fs = in.LFP.SamplingRate;
dt=1/Fs;
dt_start = start * Fs;
dt_stop = stop * Fs; 
span = dt_start:dt_stop;

broad_band = [2 300];
N = 1000;                   % order
f_n = (1/dt)/2;             % nyquist frequency
broad_band = broad_band./f_n; 
[broad_B] = fir1(N,broad_band);

%% Step 1: Filtering
if is_CSD
for ch_i = 1:16;
    raw_data(:,ch_i) = filtfilt(broad_B,1,in.LFP.Data(:,ch_i));
end
end

%% Step 2: Order the data
if is_CSD
raw_data = raw_data(span,channel_order);
else
raw_data = in.LFP.Data(span,channel_order);
end

%% Step 3: Compute CSD over the whole session
% Formula used
%CSD(x,t)= (?(2(x,t)-(x+d,t)-(x-d,t))/((d)2)
if is_CSD
CSD = [];
j=1;
for i=2:size(raw_data,2)-1;
    CSD(:,j)=(2*raw_data(:,i))-(raw_data(:,i+1))-(raw_data(:,i-1))./(d^2);
    j=j+1;
end
else
    CSD = raw_data;
end
% Calculate depth
depth = [1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16];
depth = depth * d;
if is_CSD
depth(end)=[];
depth(1)=[];
end

%% Step 4: Compute comodulograms on every CSD channel
for ch_i=1:size(CSD,2)
    
    data = CSD(:,ch_i);
    
    %% These are the parameters for the phase coupling calculation
    measure = 'mi'; % This is to select the method to be used to calculate phase-coupling. Available: 'mi', 'cfc' or 'esc'
    display(strcat('Analysis will be conducted using the', {' '}, measure, {' '}, 'method'));
    sig_mod = data;
    ph_freq_vec = 4:0.1:12; % Modulating frequency phase vector. Default=  4:0.1:12
    amp_freq_vec = 25:0.1:120; % Modulated frequency amplitude vector. Default=  25:0.1:120
    plt = 'y'; % Plot? Default= 'y' (yes). Otherwise, input 'n' (no).
    waitbar = 1;
    width = 7;
    nfft = ceil(Fs/(diff(ph_freq_vec(1:2))));
    num_shf = 0; % Default 200
    alpha = 0.05;
    dataname = in.Filename;
    sig_pac_name = '';
    sig_mod_name = '';

    %% Check data is columnwise
if size(data,1)<size(data,2)
    data = data';
end

%% Set up some parameters for clarity
xbins = ceil((max(ph_freq_vec) - min(ph_freq_vec))/(diff(ph_freq_vec(1:2))));
ybins = ceil((max(amp_freq_vec) - min(amp_freq_vec))/(diff(amp_freq_vec(1:2))));
alpha = alpha/(xbins*ybins); % Bonferonni Correction. Comment to unuse
p2z=icdf('normal',1-alpha,0,1); % Etter: this converts the Bonferoni-corrected p-value to a zscore

%% Filtering

% Each cell array element of ph_filt_signals and amp_filt_signals has the
% same dimensions as the original signals i.e. number of columns = number of
% trials
if (strcmp(measure, 'esc')) ||(strcmp(measure, 'mi')) 
[filt_sig_mod, filt_sig_pac] = filt_signalsWAV(data, sig_mod, Fs, ...
    ph_freq_vec, amp_freq_vec, measure, width);
end

%% Create shuffled datasets and distribution of PAC values
if num_shf ~= 0
if waitbar == 1
    fprintf('\nCreating shuffled data sets\n');
end
for s = 1:num_shf
    
    if strcmp(measure, 'esc')
           
        shuffled_sig_amp = shuffle_esc(filt_sig_pac, Fs);
        shf_pacmat_final(s,:,:) = find_pac_nofilt(shuffled_sig_amp, Fs, measure, filt_sig_mod, ph_freq_vec, amp_freq_vec,'n');
        
    end
     

    if strcmp(measure, 'mi')
    
        shuffled_sig_amp = shuffle_esc(filt_sig_pac, Fs);
        shf_pacmat_final(s,:,:) = find_pac_nofilt(shuffled_sig_amp, Fs, measure, filt_sig_mod, ph_freq_vec, amp_freq_vec,'n');
        
    end
    
    if strcmp(measure, 'cfc')
          
        shuffled_sig1 = shuffle_esc(data, Fs);
        shf_pacmat_final(s,:,:) = find_pac_nofilt(shuffled_sig1, Fs,measure, sig_mod, ph_freq_vec, amp_freq_vec,'n', 0, width, nfft);
        
    end
    
    % Display current computational step to user
    if waitbar == 1
        if s == 1
            fprintf('%03i%% ', floor((s/num_shf)*100));
        else
            fprintf('\b\b\b\b\b%03i%% ', floor((s/num_shf)*100));
        end
        if s == num_shf
            fprintf('\n');
        end
    end
end

% Find mean and standard deviation of shuffled data sets
if strcmp(measure, 'mi')
    for i =1:ybins
        for j=1:xbins
            [shf_data_mean(i,j), shf_data_std(i,j)] = normfit(shf_pacmat_final(:,i,j));
        end
    end
    
else
    shf_data_mean = squeeze (mean (shf_pacmat_final, 1));
    shf_data_std = squeeze (std (shf_pacmat_final, 1));
end
end


%% Calculate PAC measures
if strcmp(measure, 'esc')
    [pacmat, freqvec_ph, freqvec_amp] = find_pac_nofilt(filt_sig_pac, Fs, measure, filt_sig_mod, ph_freq_vec, amp_freq_vec, 'n', 1);
end

if strcmp(measure, 'mi')
    [pacmat, freqvec_ph, freqvec_amp] = find_pac_nofilt(filt_sig_pac, Fs, measure, filt_sig_mod, ph_freq_vec, amp_freq_vec, 'n', 1);
end

if strcmp(measure, 'cfc')
    [pacmat, freqvec_ph, freqvec_amp] = find_pac_nofilt(data, Fs, measure, sig_mod, ph_freq_vec, amp_freq_vec, 'n', 1, width, nfft);
end

%% Compute significance
if num_shf ~= 0 
for i = 1:size(pacmat,1)
    for j = 1:size(pacmat,2)
        pacmat(i,j) = (pacmat(i,j) - shf_data_mean(i,j)) / shf_data_std(i,j); % Express data in terms of std from null distribution (shuffled data)
%         [h, p] = my_sig_test(pacmat(i,j), squeeze(shf_pacmat_final(:,i,j)), alpha);
%         if h == 0
%             pacmat(i,j) = 0;
%         end
    end
end
end

%% Calculating peak PAC whithin the theta band, and peak PAC magnitude

%subplot(size(CSD,2),1,i);
figure('NumberTitle', 'off', 'Name', ['Comodulogram at depth: ' num2str(depth(ch_i))]);
pcolor(freqvec_ph, freqvec_amp, pacmat);

shading interp
ax1=gca;
ax1.FontSize = 18;
colorbar;
axis xy
ylabel(['Amp freq / Hz - ', sig_pac_name])
xlabel(['Phase freq / Hz - ', sig_mod_name])
colorbar

drawnow

PAC_theta_max(:,ch_i) = max(pacmat');


disp(['Done with channel:' num2str(ch_i)]);

end
figure
pcolor(freqvec_amp,depth, PAC_theta_max');

shading interp
ax1=gca;
ax1.FontSize = 18;
colorbar;
ax1.XDir = 'normal';
ax1.YDir = 'reverse';


out = PAC_theta_max;


end

