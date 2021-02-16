function gePlotObjectExploration(Res)
%GEPLOTOBJECTEXPLORATION Summary of this function goes here
%   Detailed explanation goes here

%% Get and fix body positions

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
    
    x_nose_positions = Res.pD.final_nose_positions(:,1);
     nan_vector = isnan(x_nose_positions);
     vec_length = 1:numel(x_nose_positions);
     if numel(vec_length(~nan_vector)) > 1
         x_nose_positions(nan_vector) = interp1(vec_length(~nan_vector), x_nose_positions(~nan_vector), vec_length(nan_vector));
     end
     x_nose_positions = x_nose_positions(Res.good_frames)
    
    y_nose_positions = Res.pD.final_nose_positions(:,2);
     nan_vector = isnan(y_nose_positions);
     vec_length = 1:numel(y_nose_positions);
     if numel(vec_length(~nan_vector)) > 1
     y_nose_positions(nan_vector) = interp1(vec_length(~nan_vector), y_nose_positions(~nan_vector), vec_length(nan_vector));
     end
     y_nose_positions = y_nose_positions(Res.good_frames)
    
%% Get nose object explorations
%visit_times = vertcat(Res.nose_zone_visits{1}(:,1),Res.nose_zone_visits{2}(:,1));
%visit_durations = vertcat(Res.nose_zone_durations{1},Res.nose_zone_durations{2});
%max_duration = max(vertcat(visit_durations,visit_durations));

%visit_frames = dsearchn(Res.good_frame_times',visit_times);    
    
%% Plot the results
figure
plot(x_body_positions,y_body_positions,'color',[0.5 0.5 0.5]);

hold on

%scatter(x_nose_positions(visit_frames),y_nose_positions(visit_frames),visit_durations*100);
daspect([1 1 1]);
ax=gca;
ax.YDir = 'reverse';


end

