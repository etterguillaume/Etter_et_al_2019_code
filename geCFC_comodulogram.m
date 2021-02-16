function [out] = geCFC_comodulogram(in)
%GECFC_COMODULOGRAM Summary of this function goes here
%   Detailed explanation goes here

%% Get user input
channel=input('Please enter the channel to be analyzed: ');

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
dt = in.LFP.dt;
dt_start = start * Fs;
dt_stop = stop * Fs;   
wav_name = 'cmor1-1.5';
scales = logspace(log10(4),log10(2048), 100);
frequencies = scal2frq(scales, wav_name, dt);

phase_freq_vector = [2 15];
amp_freq_vector = [15 250];

%% Building phase-frequency vectors
low_frequencies(1) = dsearchn(frequencies', phase_freq_vector(1));
low_frequencies(2) = dsearchn(frequencies', phase_freq_vector(2));
low_frequencies = low_frequencies(2):1:low_frequencies(1);

high_frequencies(1) = dsearchn(frequencies', amp_freq_vector(1));
high_frequencies(2) = dsearchn(frequencies', amp_freq_vector(2));
high_frequencies = high_frequencies(2):1:high_frequencies(1);

%% Extracting input data from the structure
span = dt_start:dt_stop;
SPAN = start:dt:stop;

data = in.LFP.Data(span,channel);

%% Extracting wavelet coeficients
coefs = cwt(data,scales,wav_name);

traces = real(coefs); % Power for each and every frequency

comodulogram_AAC=zeros(length(high_frequencies), length(low_frequencies));
comodulogram_PAC=zeros(length(high_frequencies), length(low_frequencies));
comodulogram_CFC=zeros(length(high_frequencies), length(low_frequencies));
comodulogram_pAAC=zeros(length(high_frequencies), length(low_frequencies));
comodulogram_pPAC=zeros(length(high_frequencies), length(low_frequencies));
comodulogram_pCFC=zeros(length(high_frequencies), length(low_frequencies));


figure
subplot(3,2,1)
h_AAC = pcolor(frequencies(low_frequencies), frequencies(high_frequencies), comodulogram_AAC)
shading interp
set(gca,'YDir','normal')
%daspect([1 1 1])
colorbar
title 'AAC'
xlabel 'Low frequency (Hz)';
ylabel 'High frequency (Hz)';

subplot(3,2,2)
h_pAAC = pcolor(frequencies(low_frequencies), frequencies(high_frequencies), comodulogram_pAAC)
shading interp
set(gca,'YDir','normal')
%daspect([1 1 1])
colorbar
title 'AAC p-value'
xlabel 'Low frequency (Hz)';
ylabel 'High frequency (Hz)';

subplot(3,2,3)
h_PAC = pcolor(frequencies(low_frequencies), frequencies(high_frequencies), comodulogram_PAC)
shading interp
set(gca,'YDir','normal')
%daspect([1 1 1])
colorbar
title 'PAC'
xlabel 'Low frequency (Hz)';
ylabel 'High frequency (Hz)';

subplot(3,2,4)
h_pPAC = pcolor(frequencies(low_frequencies), frequencies(high_frequencies), comodulogram_pPAC)
shading interp
set(gca,'YDir','normal')
%daspect([1 1 1])
colorbar
title 'PAC p-value'
xlabel 'Low frequency (Hz)';
ylabel 'High frequency (Hz)';

subplot(3,2,5)
h_CFC = pcolor(frequencies(low_frequencies), frequencies(high_frequencies), comodulogram_CFC)
shading interp
set(gca,'YDir','normal')
%daspect([1 1 1])
colorbar
title 'CFC'
xlabel 'Low frequency (Hz)';
ylabel 'High frequency (Hz)';

subplot(3,2,6)
h_pCFC = pcolor(frequencies(low_frequencies), frequencies(high_frequencies), comodulogram_pCFC)
shading interp
set(gca,'YDir','normal')
%daspect([1 1 1])
colorbar
title 'CFC p-value'
xlabel 'Low frequency (Hz)';
ylabel 'High frequency (Hz)';

drawnow

for low_freq_i=1:length(low_frequencies)
    for high_freq_i=1:length(high_frequencies)
        [XX,P] = glmfun(traces(low_frequencies(low_freq_i),:), traces(high_frequencies(high_freq_i),:),'theoretical','ci');
        comodulogram_AAC(high_freq_i,low_freq_i) = XX.raac;
        comodulogram_PAC(high_freq_i,low_freq_i) = XX.rpac;
        comodulogram_CFC(high_freq_i,low_freq_i) = XX.rpac;
        comodulogram_pAAC(high_freq_i,low_freq_i) = P.raac;
        comodulogram_pPAC(high_freq_i,low_freq_i) = P.rpac;
        comodulogram_pCFC(high_freq_i,low_freq_i) = P.rpac;
        set(h_AAC, 'CData', comodulogram_AAC);
        set(h_PAC, 'CData', comodulogram_PAC);
        set(h_CFC, 'CData', comodulogram_CFC);
        set(h_pAAC, 'CData', comodulogram_pAAC);
        set(h_pPAC, 'CData', comodulogram_pPAC);
        set(h_pCFC, 'CData', comodulogram_pCFC);
        drawnow
    end
end

out.comodulogram_AAC = comodulogram_AAC;
out.comodulogram_PAC = comodulogram_PAC;
out.comodulogram_CFC = comodulogram_CFC;
end