function [ out ] = ge_Occupancy(Res);
%GE_SPATIALGAMMA Summary of this function goes here
%   Detailed explanation goes here

%% Parameters
display('Extracting data.....');
spatial_bin_size = 10; % in mm
min_speed = 0;
max_speed = inf;
smoothing = 1;

position = Res.pD.final_nose_positions(Res.good_frames,:); % Use nose positions
X_bin_vector = min(position(:,1)):spatial_bin_size:max(position(:,1));
Y_bin_vector = min(position(:,2)):spatial_bin_size:max(position(:,2));

position = position(Res.allZPnose(1,:) == 1 | Res.allZPnose(2,:) == 1,:);

display('Processing position data.....');

%% Binning space
display('Binning space and finding occupancy values.....');
for j = 1:length(Y_bin_vector);
    for i = 1:length(X_bin_vector);
    position_idx = find(position(:,1)>X_bin_vector(i)-spatial_bin_size & position(:,1) < X_bin_vector(i) & position(:,2)>Y_bin_vector(j)-spatial_bin_size & position(:,2) < Y_bin_vector(j));
        if ~isempty(position_idx);    
        occupancy(j,i) = length(position_idx)/size(position,1)*100;
        %occupancy(j,i) = length(position_idx)*(1/30);
        else
            occupancy(j,i) = 0;
        end
    end
end

if smoothing;
kernel_size = [spatial_bin_size spatial_bin_size];
occupancy_std = 2;

[Xgrid,Ygrid]=meshgrid(-kernel_size(1)/2: kernel_size(1)/2, -kernel_size(2)/2:kernel_size(2)/2);

Rgrid=sqrt((Xgrid.^2+Ygrid.^2));

kernel = pdf('Normal', Rgrid, 0, occupancy_std);

kernel = kernel./sum(sum(kernel));

occupancy = conv2(occupancy, kernel, 'same');
end

x_body_positions = Res.pD.final_body_positions(:,1);
     nan_vector = isnan(x_body_positions);
     vec_length = 1:numel(x_body_positions);
     if numel(vec_length(~nan_vector)) > 1
         x_body_positions(nan_vector) = interp1(vec_length(~nan_vector), x_body_positions(~nan_vector), vec_length(nan_vector));
     end
    
    y_body_positions = Res.pD.final_body_positions(:,2);
     nan_vector = isnan(y_body_positions);
     vec_length = 1:numel(y_body_positions);
     if numel(vec_length(~nan_vector)) > 1
     y_body_positions(nan_vector) = interp1(vec_length(~nan_vector), y_body_positions(~nan_vector), vec_length(nan_vector));
     end

%% Plot the results
figure;
occupancy = pcolor(occupancy);
    pbaspect([1 1 1]);
    colormap 'parula';
    shading interp
    ax=gca;
    ax.YDir = 'reverse'
title 'Occupancy'

hold on

plot(x_body_positions/spatial_bin_size,y_body_positions/spatial_bin_size,'color', [1 1 1 0.3]);

if isfield(Res,'zone_names');
hold on;
plot(Res.ZV{1}(:,1)/10,Res.ZV{1}(:,2)/10,'color',[0 0.2 0.8], 'LineWidth', 4);
plot(Res.ZV{2}(:,1)/10,Res.ZV{2}(:,2)/10,'color',[0 0.2 0.8], 'LineWidth', 4);
text(Res.ZV{1}(1,1)/10,Res.ZV{1}(1,2)/10, Res.zone_names{1},'color',[1 0 0],'FontSize',18);
text(Res.ZV{2}(1,1)/10,Res.ZV{2}(1,2)/10, Res.zone_names{2},'color',[0 1 0],'FontSize',18);
hold off;    
end
    
    
end

