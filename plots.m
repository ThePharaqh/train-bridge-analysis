%[text] init
clc; clear; close all;

c = get_constants() %[output:767876c5]

if (c.LOAD_TYPE == 0)
    train_load = c.LOAD_FACTOR * c.TRAIN_LOAD_1;
elseif (c.LOAD_TYPE == 1)
    train_load = c.LOAD_FACTOR * c.TRAIN_LOAD_2_0;
else
    train_load = c.LOAD_FACTOR * c.TRAIN_LOAD_2_1;
end
%[text] Shear and Moment
function [reaction_a,reaction_b] = reaction_forces(train_distance,train_load)
    % given the start of the train is x m from the left,
    % return the reaction forces at each support.
    
    % this only concerns vertical forces, since no
    % horizontal load is applied.
    
    % constraints: 0 <= x <= length - length of train
    c = get_constants();
    
    train_moments_a_raw = train_distance .* train_load;
    train_moments_a = train_moments_a_raw(train_moments_a_raw > 0);
    reaction_b = sum(train_moments_a) / c.LENGTH;
    reaction_a = sum(train_load) - reaction_b;
end

function [V,M] = shear_and_moment(x,train_position)
    c = get_constants();
    
    train_distance = c.TRAIN_DIM;
    load_factor = c.LOAD_FACTOR;
    load_type = c.LOAD_TYPE;
    
    if (load_type == 0)
        train_load = load_factor * c.TRAIN_LOAD_1;
    elseif (load_type == 1)
        train_load = load_factor * c.TRAIN_LOAD_2_0;
    else
        train_load = load_factor * c.TRAIN_LOAD_2_1;
    end
    
    cumulative_distances = cumsum(train_distance(1:end-1)) + train_position;
    mask = cumulative_distances >= 0 & cumulative_distances <= c.LENGTH;
    cumulative_distances = cumulative_distances(mask);
    train_load = train_load(mask);
    [reaction_a, reaction_b] = reaction_forces(cumulative_distances,train_load);
    
    % SFD
    SFD_forces = [reaction_a -train_load reaction_b];
    SFD_net_forces = cumsum(SFD_forces);
    force_distances = [0 cumulative_distances c.LENGTH];
    
    SFD = [force_distances; SFD_net_forces];
    
    % BMD
    
    distance_intervals = abs(force_distances(2:end) - force_distances(1:end-1));
    BMD_moments = SFD_net_forces(1:end-1) .* distance_intervals;
    BMD_net_moments = cumsum(BMD_moments);
    
    BMD = [force_distances;[0,BMD_net_moments]];
    
    %remove dupes (horrible fix also but whatever
    [force_distances_u, ~, idx] = unique(force_distances, 'stable');
    lastIdx = accumarray(idx(:), (1:numel(idx)).', [], @max);
    % evaluated (i know this whole function computationally SUCKS but its easier)
    V = interp1(force_distances_u, SFD(2,lastIdx), x, 'previous', 'extrap');
    M = interp1(force_distances_u, BMD(2,lastIdx), x, 'linear', 'extrap');
end
%[text] Failure Functions
function height = h(x, min_height, max_height)
    height = interp1([0 60 280 980 1200 1260], [min_height min_height max_height max_height min_height min_height], x);
end

function thickness = t(x,lower_amnt,upper_amnt)
    c = get_constants();
    thickness = c.STANDARD_WIDTH * lower_amnt * ones(size(x));
    thickness(x >= 280 & x < 980) = c.STANDARD_WIDTH * upper_amnt;
end

function [I,centroid] = get_moment_of_inertia(x)
    c = get_constants();
    
    parts = ["top flange"; "left web"; "right web"; "bottom flange"; "bottom glue tab left"; "bottom glue tab right"; "top glue tab left"; "top glue tab right"];
    height = h(x,c.MIN_HEIGHT,c.MAX_HEIGHT);
    
    web_area = c.STANDARD_WIDTH*(height-t(x,2,3));
    glue_area = c.GLUE_TAB_breadth*c.STANDARD_WIDTH;
    areas = [100*t(x,1,2), web_area, web_area, 100*c.STANDARD_WIDTH, glue_area, glue_area, glue_area, glue_area];
    centroids = [height-.5*t(x,1,2), c.STANDARD_WIDTH + 0.5*(height - t(x,2,3)), c.STANDARD_WIDTH + 0.5*(height - t(x,2,3)), .5*c.STANDARD_WIDTH, 1.5*c.STANDARD_WIDTH, 1.5*c.STANDARD_WIDTH, height - (0.5*c.STANDARD_WIDTH + t(x,1,2)), height - (0.5*c.STANDARD_WIDTH + t(x,1,2))];
    
    centroid = sum(areas.*centroids)/sum(areas);
    distances = abs(centroids-centroid);
    
    parallel_axes = areas .* (distances.^2);
    Is = (1/12) * [100 c.STANDARD_WIDTH c.STANDARD_WIDTH 100 c.GLUE_TAB_breadth c.GLUE_TAB_breadth c.GLUE_TAB_breadth c.GLUE_TAB_breadth] .* ([t(x,1,2) height-t(x,2,3) height-t(x,2,3) c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH].^3);
    I = sum(Is) + sum(parallel_axes);
    
end

function [bottom_stress,top_stress] = bending_stress(bridge_positions,top_moments,bottom_moments)
    c = get_constants();
 
    I = NaN(1,length(bridge_positions)); NA = NaN(1,length(bridge_positions));
    for x = 1:length(bridge_positions)
        [I(1,x), NA(1,x)] = get_moment_of_inertia(bridge_positions(x));
    end

    bottom_stress = bottom_moments .* NA ./ I;
    top_stress = top_moments .* (h(bridge_positions, c.MIN_HEIGHT, c.MAX_HEIGHT) - NA) ./ I;
end

function Q = get_Q(x) % please input this from the bottom
    c = get_constants();
    [~, NA] = get_moment_of_inertia(x);
    y = c.STANDARD_WIDTH + h(x,c.MIN_HEIGHT,c.MAX_HEIGHT);
    
    if y <= c.STANDARD_WIDTH
        % we are in the bottom
        Q = (100 * y) .* abs(NA - y / 2);
    elseif h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y <= t(x,1,2)
        % we are in the top
        H = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT);
        Q = (100 * (H - y)) .* abs(H - NA - (H - y) / 2);
    elseif y > c.STANDARD_WIDTH && y <= 2*c.STANDARD_WIDTH
        % we are in the bottom with glue tabs
        Q = (100 * c.STANDARD_WIDTH) * abs(NA - c.STANDARD_WIDTH / 2) + 2 .* ((y - c.STANDARD_WIDTH) .* c.GLUE_TAB_breadth) .* abs(NA - (c.STANDARD_WIDTH + (y - c.STANDARD_WIDTH) / 2));
    elseif h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y > t(x,1,2) && (h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y <= c.STANDARD_WIDTH + t(x,1,2))
        % we are in the top with glue tabs
        y_real = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y;
        Q = (100 * (y_real)) .* abs(NA - (y_real) / 2) + 2 .* (c.GLUE_TAB_breadth * (y_real - t(x, 1, 2))) .* abs(NA - (y_real - t(x,1,2))/2);
    else
        if y > NA
            H = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT);
            y = H - y;
            flange_t = t(x,1,2);
            NA = H - NA;
        else
            flange_t = c.STANDARD_WIDTH;
        end
        Q = (100 * flange_t * abs(NA - .5 * flange_t) + 2 .* (c.STANDARD_WIDTH*(y-flange_t) .* abs(NA - (flange_t + .5 .* (y - flange_t))))) + 2 .* (c.GLUE_TAB_breadth * c.STANDARD_WIDTH) .* abs(NA - (0.5 * c.STANDARD_WIDTH + flange_t));
    end
end

function stress = shear_stress(bridge_positions, y, shear)
    c = get_constants();
    Qs = arrayfun(@get_Q,bridge_positions);
    I = arrayfun(@get_moment_of_inertia,bridge_positions);
    stress = NaN(1,length(bridge_positions));
    for bpi = 1:length(bridge_positions)
        if y(bpi) < c.STANDARD_WIDTH || y(bpi) > h(bridge_positions(bpi),c.MIN_HEIGHT,c.MAX_HEIGHT) - c.STANDARD_WIDTH
            B = 100;
        else
            B = 2 * c.GLUE_TAB_breadth;
        end
        
        stress(1,bpi) = (shear(bpi).*Qs(bpi)) ./ (I(bpi)*B);
    end
    
end

function stress = standard_buckling(K, t, b)
    c = get_constants();
    slenderness = t./b;
    stress = (K*pi^2*c.E)/(12*(1-c.mu^2)) * slenderness.^2;
end

function stress = shear_buckling(K, t, h, a)
    c = get_constants();
    slenderness = (t./h).^2 + (t/a).^2;
    stress = (K*pi^2*c.E)/(12*(1-c.mu^2)) * slenderness;
end
%[text] Envelopes
% SFE and BME

train_positions = -960:2220;
SFE = NaN(2,length(train_positions));
BME = NaN(2,length(train_positions)); 

bridge_positions = 1:1260;

[V, M] = shear_and_moment(bridge_positions, train_positions(400));


SFD = zeros(length(train_positions), length(bridge_positions));
BMD = zeros(size(SFD));

for ti = 1:length(train_positions)
    [SFD(ti,:),BMD(ti,:)] = shear_and_moment(bridge_positions,train_positions(ti));
end

SFE = [max(SFD, [], 1); min(SFD, [], 1)];
BME = [max(BMD, [], 1); min(BMD, [], 1)];
%[text] Failure Functions
% moments

tensile_failure = 30;
compressive_failure = 6;
shear_failure = 4;
glue_shear_failure = 2;

[bottom_bending_stress, top_bending_stress] = bending_stress(bridge_positions,BME(1,:),BME(1,:));
web_bend_buck_failure = standard_buckling(6,c.STANDARD_WIDTH,.5*h(bridge_positions,100,160));

central_shear_stress = shear_stress(bridge_positions,.5*h(bridge_positions,100,160),SFE(1,:));
bottom_glue_shear_stress = shear_stress(bridge_positions,c.STANDARD_WIDTH*ones(1,length(bridge_positions)),SFE(1,:));
top_glue_shear_stress = shear_stress(bridge_positions,h(bridge_positions,c.MIN_HEIGHT,c.MAX_HEIGHT)-t(bridge_positions,1,2),SFE(1,:));

flange_bweb_buck_failure = standard_buckling(4,t(bridge_positions,1,2),c.WEB_DIST);
flange_tip_buck_failure = standard_buckling(0.425,t(bridge_positions,1,2),.5*(100-c.WEB_DIST));
web_shear_buck_failure = shear_buckling(5, c.STANDARD_WIDTH, h(bridge_positions,100,160)-t(bridge_positions,2,3), c.PANEL_LENGTH);
%[text] Graphs
figure(name='Envelopes') %[output:9c5e7c97]
    subplot(2,2,1) % SFE %[output:9c5e7c97]
        plot(bridge_positions,SFE(1,:),'r'); %[output:9c5e7c97]
        hold on %[output:9c5e7c97]
        plot(bridge_positions,SFE(2,:),'b'); %[output:9c5e7c97]
        yline(0,'Black') %[output:9c5e7c97]
        title('Shear Force')
    subplot(2,2,2) % BME %[output:9c5e7c97]
        plot(bridge_positions,BME(1,:),'r'); %[output:9c5e7c97]
        hold on %[output:9c5e7c97]
        plot(bridge_positions,BME(2,:),'b'); %[output:9c5e7c97]
        yline(0,'Black') %[output:9c5e7c97]
        title('Bending Moment')
figure(name='Safety Factors') %[output:7ba20e7c]
    grid on %[output:7ba20e7c]
    subplot(3,3,1) % Bottom bending stress %[output:7ba20e7c]
        plot(bridge_positions,top_bending_stress,'g'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        yline(compressive_failure,'r') %[output:7ba20e7c]
        title('Compressive Failure') %[output:7ba20e7c]
        legend('','Failure') %[output:7ba20e7c]
        hold off %[output:7ba20e7c]
    subplot(3,3,2) % Top bending stress %[output:7ba20e7c]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        yline(tensile_failure,'r') %[output:7ba20e7c]
        title('Tensile Failure') %[output:7ba20e7c]
        legend('','Failure') %[output:7ba20e7c]
        hold off %[output:7ba20e7c]
    subplot(3,3,3) % Web buckling by moment %[output:7ba20e7c]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        plot(bridge_positions,top_bending_stress,'g'); %[output:7ba20e7c]
        plot(bridge_positions,web_bend_buck_failure,'r'); %[output:7ba20e7c]
        title('Buckling #3') %[output:7ba20e7c]
        legend('Bottom','Top','Failure') %[output:7ba20e7c]
        hold off %[output:7ba20e7c]
    subplot(3,3,4)  %[output:7ba20e7c]
        plot(bridge_positions,central_shear_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        yline(shear_failure,'r') %[output:7ba20e7c]
        title('Shear Failure') %[output:7ba20e7c]
        legend('','Failure') %[output:7ba20e7c]
        hold off %[output:7ba20e7c]
    subplot(3,3,5)  %[output:7ba20e7c]
        plot(bridge_positions,bottom_glue_shear_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        yline(glue_shear_failure,'r') %[output:7ba20e7c]
        title('Top Glue Shear Failure') %[output:7ba20e7c]
        legend('','Failure') %[output:7ba20e7c]
    subplot(3,3,6)  %[output:7ba20e7c]
        plot(bridge_positions,top_glue_shear_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        yline(shear_failure,'r') %[output:7ba20e7c]
        title('Bottom Glue Shear Failure') %[output:7ba20e7c]
        legend('','Failure') %[output:7ba20e7c]
    subplot(3,3,7)  %[output:7ba20e7c]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        plot(bridge_positions,top_bending_stress,'g'); %[output:7ba20e7c]
        plot(bridge_positions,flange_bweb_buck_failure,'r') %[output:7ba20e7c]
        title('Buckling #1') %[output:7ba20e7c]
        legend('Bottom','Top','Failure') %[output:7ba20e7c]
    subplot(3,3,8)  %[output:7ba20e7c]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        plot(bridge_positions,top_bending_stress,'g'); %[output:7ba20e7c]
        plot(bridge_positions,flange_tip_buck_failure,'r') %[output:7ba20e7c]
        title('Buckling #2') %[output:7ba20e7c]
        legend('Bottom','Top','Failure') %[output:7ba20e7c]
    subplot(3,3,9)  %[output:7ba20e7c]
        plot(bridge_positions,central_shear_stress,'b'); %[output:7ba20e7c]
        hold on %[output:7ba20e7c]
        plot(bridge_positions,top_bending_stress,'g'); %[output:7ba20e7c]
        plot(bridge_positions,web_shear_buck_failure,'r') %[output:7ba20e7c]
        title('Buckling #4') %[output:7ba20e7c]
        legend('Bottom','Top','Failure') %[output:7ba20e7c]

%[text] 

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":36.6}
%---
%[output:767876c5]
%   data: {"dataType":"textualVariable","outputData":{"header":"struct with fields:","name":"c","value":"              LENGTH: 1260\n           TRAIN_DIM: [52 176 164 176 164 176 52]\n        TRAIN_LOAD_1: [0.1667 0.1667 0.1667 0.1667 0.1667 0.1667]\n      TRAIN_LOAD_2_0: [0.1500 0.1500 0.1500 0.1500 0.2000 0.2000]\n      TRAIN_LOAD_2_1: [0.1570 0.1570 0.1430 0.1430 0.2000 0.2000]\n      STANDARD_WIDTH: 1.2700\n          MIN_HEIGHT: 100\n          MAX_HEIGHT: 160\n         LOAD_FACTOR: 400\n           LOAD_TYPE: 2\n    GLUE_TAB_breadth: 4.5000\n                   E: 4000\n                  mu: 0.2000\n        PANEL_LENGTH: 220\n            WEB_DIST: 80\n"}}
%---
%[output:9c5e7c97]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAXsAAADkCAYAAAB5eYQpAAAQAElEQVR4AeydUawVRZ7Ga1AvY4QbBg0MEgWTBXcyyTAiYO7O7MI+kH2AMCEQzWUf8AUxoAkkhOWBTUiWB9aQhSxKRH2QF28wELKMPPGwl2RmbkTAkH2YHTDh4gYZWEVywVFAcM6vuXXoc26fpk+f7j5V3R+hbndXVVf961fVX9eprq4eN3ny5B\/kxEBtQG1AbaDcbWCc0T8REAEREIHSE5DYl76KVUAR6JCATi8FAYl9KapRhRABERCBeAIS+3g+ChUBERCBUhCQ2JeiGl0thOwSARFwhYDE3pWakB0iIAIikCMBiX2OcJW0CIiACLhCwFWxd4WP7BABERCBUhCQ2JeiGlUIERABEYgnILGP56NQERABVwnIrrYISOzbwqXIIuAPgf379xucPxbL0jwJSOzzpKu0RSAlgRdffNEcPXrUvPDCC2NS2LFjhxkaGgrc8ePHDXGbI73++utm9uzZzd46rjABiX2FK7+6RXe75Aj8mjVrTE9PzxhDEfrnn3\/ebNiwwfT19QWCT1zOsZHZX7RokTlz5oz10lYEjMRejUAEHCJAj3z37t1mwoQJY6xCxBH6U6dOmY8\/\/jgI37dvnxkZGTHLly8Pjvmzbt06Mzg4aK5du8ahnAgEBCT2AQb9EYH8CDzzzDPB2DlibXPB79ChQ4aeuvVD6FetWmUYmsFZf7udMWNGsHv69Olgy5\/z58+bc+fOmVmzZhnSJA389+zZw0ZOBOoEJPZ1FIl2FEkE2iaAIHPSG2+8EYyvI8o7d+4MRHrLli0EBQ6BZmgm7BcEjP6ZOnVqsHfhwoVgG\/7T29trpkyZYubNmxeM1TOmv3DhwmBfD2nDpKq7L7Gvbt2r5AUSWL16tRkeHjbr168377zzjrlx44ZpJeqdmEU+3DBw\/Do4e\/aswa+TNHVuOQhI7MtRjyqFBwQQXQT\/iy++kAB7UF+pTXT0RIm9oxUjs8pHgOGUmTNnmieffDIYw8+7hPxy4AaTdz5K3w8CEns\/6klWek4AoUfkN2\/ebF555ZVgtk344WyS4l2+fDmIZh\/UBgejf5iRc+XKldEjbURgLAGJ\/Vgm8hGBTAnYWTiIPFMmeWC7adOmYAZNo+DHZ2sfzM6dO7cekYe9zMRhRg7p1gO0IwJNBCT2TUB0KAJZE0DgGU4JizH7K1asaOshLekwx56Hr\/at2bVr1xpm4hw+fDhrs5VeyQhI7EtWoSpOuQkwDs+0yo0bNwZvzyL87777bv0lq3KXXqXrhIDEvhN67pwrS0pGAFFfvHhxpIgThsjjmEv\/4Ycflqz0Kk4eBCT2eVBVmiIgAiLgGAGJvWMVInNEQAREIA8C4\/JIVGmKgAiIgAi4RUA9e7fqQ9aIgAiIQC4EJPa5YFWiIlAmAunK8uY335hmly4lnZUFgVzEnhdFmB5mHW8PNhvLiybHjh0Lpo8RLyoOy7USZh3HzekQ9udHHzVfXb1q2HIsd+8rRmXn0NwWXDsuO\/\/m8p1fuDC4Du21uPKJJ8xv5sxpcIRZV+br1bW2iD2Ziz1Cz5SwXbt2BV\/S4Ys6vCYeFnOEfvv27ca+IGLjcC5G4RD2lStXGpvOBx98YDi2L5MQx7qffvuteXzyZPMfNcGf\/eyz5sc\/+5k5\/MtfGuzwyVEen+xtZWtR5UBsyMtl14qRT\/7wDdv7n3PnmlO\/+IX5\/5\/\/PHA\/rl1vuP\/57W+D65BrkWsS99Rnn5mwI8w6e71yzZJWOI889pvLkUceNk0X22amYm9f3aagdu4vb\/0dOXLEzJw5M1jLG+D2qzr2rT8bh6\/wcCMgnUWLFgVLwtp0WOubFQOXLFlCEpHujVoPn4Y0MH686b95M+hlfHrtWmRcFz37+vpcNKttm0LlaPtcneAeAeqT4RjbI99c61w9feeO+fyhhwL33KRJBrest7ct4+31+u+16\/apu3eD65U8uGbJo63EEkSmHAmilTZKpmLf6hVwFnC6detWHeK0adMMy7wi8tbzxIkTwe6CBQuCjzDwCvjJkycDP\/uHY34lcEOwflFbGhGNzwo\/DQiXRwOKyl9+IlAGAlwvCC+O8nA94bi2EPbXHnvM4AjrxIWvV9Kns\/br27fr4o8dnaSvc+8RyFTs7yU59q9duImFnOi1833NS5cujY1Y85k+fbqxq\/pxk6h5NfznI8w2vCGgxQENiQaEe3q092Abb4tT5C0ClSaAuHKN9Nd+HSPsuCxEPSlUrlluJlyzOF23ScnFx8td7OmFMzzT3JOPN8uYPMJpsDQeeg40Znr7bPPIS2mWlwDPk4aG7j8EDz9r8r3UCP2\/1IZpEHicC+Wx1+3vH3kk6O27YJOPNuQq9vTiWb8bMHv37mWTi+PCaydheg40ZCv8VvRp6O2ko7jdI9BunWdlKUK\/atUqw4SBvtozFjuBwHfB\/9XosEl\/rTfPdZEVryzTsaJPBw2XZdpVSCs3sUfo+agyY+9bt26NXNApK8B9tYsubVoIP417wNOHumnL7ft5ndR52rLTppk4wLddmTBAOkwgGKr18llTnnD8fHN0co5cvx7MpKET5Lr92DhQu16\/unrVdVOdsi8XsafRtxJ6HuLeuHHD8JA2isTFixcNY\/uETZ06lU2D40GvDW8I6PAA0acRWeGnt49jFkKHSev0khCYP39+sHb86dOnG0rEKpSsTU\/bbgjw4ACh73e4N98KIdfrsokTg2Ed9fJbUWr0z1zs44TeZs3D2eZZNczCIZxZOXxebWRkxMybNw+vuuO4iLF\/GhKijyNzRF8NChLVduHOR\/iFQF+HcI7UrjGEnk6OjzXLGD7X6P+NG2d0fT64BjMX+23btgW9n7ihGzu\/ft26dYGFPMRdtmxZ8JIV0zHpIQ0ODprZs2cbxkiJxHbmzJnm6NGjHBbm7DghPxtpUBL+wtDnmVGqtJkpxkyyNWvWGNp3X2340Mcxe3rztGPmtvsq9OEKZOaOBD9MJHo\/U7Hn7VYEmQti9+7dZqg2lhl2CDZmIOhcLPTuCScuPXZ+DhOOY0yUh2A8DCMO24MHDxrGSAkv2tHb58KgJzEwOl6I+HPhFG2L8useAYYRw1+Goj0O1do5M87otHTPsmQ502b7R4dtaM\/JznI\/lgT\/wXWUqdjT8PlyTl+txxPlEHBrEoLPl3hsPL7RacPslvg2nC3HNqybW4Qf0edi6a9dOPSSuIi6aZPyLoYAYt\/8zIjnTO2+\/1GMtfdzoVNCO8WHdsu2bM4FwefGj3ORbaZi72IBs7apOT0uHIR\/YLS3zwXFWGhzPB37TwBR97EUCD2dEtop7dXHMiS1GcGnjN3qfPWNdnST2ltkPIl9RrRtb58LijVDEP1uNbiMiqRkmggweQAvO5mAfRxj+VE9fsK67WiD\/bVfnwhgt20pMn\/G8NXpaiQusW\/kkcmRHupmgtG5RBh6ZKVWJhPY8XmeQzF0iT\/hrhjNEgMIPfZUTegpMz18HkB3R\/CxwD0nsc+xTujtc6HR22eYh4vP9vj5aZ1j1ko6JwJMImAVVyYVDNUezDJxgIkE+OeUZdvJIvT\/NTISrERJ+2s7gZKcQNl\/9f33RtfavQqV2N\/jkPvfZuEPr+qn3kfu+DPNgIkCfaNjs2w5zjSDDhOzQt9hMqU4nY4Wa\/2wHEQpCtRBIST2HcBLeyrCz89MGiLud6MLPNlef9p0dZ73BDouAL8eO06kZAlwjbEcRMmK1XZxJPZtI8v+BMSfBokbCM3q4cLVT9DseZc1RdoLZWP4gq3cfQK\/f\/hhU\/Vf0BL7++3Bib1m4e+\/ef+LW1VvrE5UkONGSOijK4hf0lUfv5fYR7cNJ3wRfi5e2+PHKIZ6rLM9Ofzlqk2AtsAssGpTiC8911GVx+8l9vHtw5lQhJ\/eCQ3WuvCQDzcALngN+xRbZfv37zeHDh0yLABYbM73c6PeEXoWBrvvq70oAlw7jN9X8YGtxD6qRXjixw2Axmsd4h+e5YMIeFIUL81kjj2L9XXTeG7y1LuEPnktcL1UUfDHmeSMCo\/JxTQ0dP\/zbxwXboRHGSL+4d7\/QO1hL+YjCNZxA9Aa\/VDpzPFSFS9XdZZKZ2dTlzx4pN47S6l6Z1dR8J3t2SPsK1euNHYJWV5c4ZiVNavXNNOV2IoADds6bgBP37kTfPQhfANAODQElJwzy3OzUuvZs2eTn5RDTG7uOSRbiSS5JqrU8XFS7Bn\/5PNvw8PD9SWNeXGF4yVLllSiIeZVSG4ACAQN3ToeAnMTCA8BcSPgBsAMIN0EGmuDjghLeRf9bYWwFdQP4\/Rhvxz3S5t0ldbQcVLsp0yZEnwA5eTJkw2NjGPWwOcndEOADjomEHUT4AbAom6tbgJV6hVZwLYjMlQbXmRJb+tf5BahH6gN0WmcvnPqdHyqMiXTSbGfMWNGUIuXL18OtuE\/rq8bHrbV931uAPQeuSDsrwC2CA03gebhIEQIZ38RcDMo26+CtWvXBtW6b9++YFv0H35pfT5unKFeis67rPnRpqswJdNJsS9roypLuVrdBLhocNwMWAKCm4F9KYybgHXcDKxDvLgp4Fy\/MfC8iC9SHThwwJw\/f74r1UkvVEKfPXrabRYzdIZqv\/hw2VvYeYrei\/2rr75q7t59wXz99d+aa9dm1NwUc\/36dbkuMvjX7783uH\/80Y\/M3zz0kOl55JEGh98\/GWNwr9+9a968dStwx777zjz39dfm765efaDr+8tfaikU+3\/u3LmGT25u3Lix\/slNpl4ytPj+++8bbgZ5WsQNckDDN7khZmYTnY5OMugbXSCvkzTyOtd7sX\/77bfNzZsLTU\/Pa2bcuD019565c+czc\/v2rUhHGO6HH\/7bTJw4sRZ\/v3n44X8L9jmWm1gIiyuTJhnchdr2f3\/yE4P7tLbF\/WHyZPMg9\/e1G8mzz87O67qITJdljO3FbLfMxmFWzssvv1yfTBB5ckae6tVnBDIiGYYrWR66U8GPSNoJLyfFPvjGZw3P1KlTa38b\/0d9EejRR98wjz32Wu2h7rLATZr0nJk8+fFIR9j48QPmkUd+FyR8587TtZvCr83Vq181uGvXPjUjI0fMt99uDuLpj1sEGEpyy6J8raFX\/5ve3nwzUeqG4Zz+mzdNGd+wdVLsr1y5UhPaETNv3ryG5scxvahOvwjEzQFH4r29924QzTcHbggPPfS5uX278UbATQD3zTdvcrqcCOROAKGnR8+D2dwzUwaB4Jexd++k2PPwa3Bw0DAeypxm2h\/bIuc2czOwvxbCNwL7y4BfBFG\/BrBVrjoEVq9ebVasWJHbA1seamucvmV7yi2gjMM5Too9NchLVLw1u2rVquBhGNuDBw8WMi5K\/nGOGwG\/CMI3Afb5NcB54ZsAvwI0FAQVuXYJ0KNH6Ks2ZNUupzzi2+GcPNLuVprOij1AEPy+0afbbDnG31XHTQDbEH7ruAFEDQXpBgApuVYEmJJKGMM3bOWKJ8DsHG64xeecT45Oi30+RS42VW4Azb8Cmm8AHTHcSAAAEABJREFU9P55GFysZdXOzfXSP3X3rnlu0iTXzSy1fXZ2juvvfyStBIl9UlIZxmu+AfAcgNlBiL4dAmI\/wyyVlEcE7Di9RyaX1lSGc3i7tgwFlNg7UovcABD98PAPgi\/xd6SCCjKDYQON0xcEO2E2DOfYYbWEpzgZTWLfbrUUFD9K\/MPCr2GfgiqiKRsWQuPLVEOjr8WzZaZYU7SODjVO3xG+zE9mOIdlKjJPuOAEJfYFA0+bHeJve\/38AuAdgLD4a95\/WrLJz0Pod+7cGZzA7DAmDdgZY1kIPsM3mnkT4HXuz8D48YZfXc4Z1oZBEvs2YLkUlXcArPjzwDc875\/hH5dsLYst8+fPN729vSa8EBozxFgyYdGiRYabQdqyMkyAoODSpqHz8iPAry3m3vffvJkkEyfjSOydrJb2jKLXH57xg\/gj+PT82WqaZ3s8W8Vm\/frFixePedfj0qVLrU5J7M\/sGwQl8QmKWDgBHtb6\/GatxL7wJpN\/hog\/Qz30\/BH+mzf7g3V\/JPzZs6c3P2vWLHPjxo3Ub9Fq+Cb7eskrRZas8HUqpsQ+r1bhSLoS\/nwrYunSpYYljvmKWpqcGL5BQOzwTZo0dE5xBHj3wdepmBL74tpJ13NqFn77Zq96\/OmqhvXrV65caRizZ+w+TSoM3zw3aVKaU3VOlwhwc241nDM0OkurS6bFZiuxj8VT3kCE347zM9QTFn5N63xwvSP069evN8PDw4bF0B58xtgY9Or1HdmxXFz34ebc6kFt3+jyLi6WIRex37FjR7B4mb3L7d+\/f0zZ+Wj4sWPH6vGi4jCdzabBluMxCcnjHoEO\/oaFn7F+O61TPf5oqFkIPSnTq9dDWUj45+J6966WJnOxR+i5u+3atcuw3bBhQzCmGRZzhH779u3m1KlTDXE414JC2PmJbNNhPjPHXGg2jrb5ELDTOhH+cI8\/n9z8SpX212mPnhLzUHZg\/Hh25TwkENe7d7U4mYq9nZkwVBu3YpoaheZDI0eOHDGsRc+Fgt\/y5cvZmMOHDwdbG4ePOXMjIB3mLfMT2abDmCjHS5YsCc7Rn2IIhId6mMqJKyZn93Khba5Zs8bQDtMO3dhS0TPUC1SWhp9b6rDV2L2LJRpnTHZm8dERPuSwZcuWhkQvX75s+Jyg9Zw2bZpp\/uLUiRMnguAFCxaYKVOmBC+vNM9w4JiZD1x0QWT9KYwAQz1M5cSRKaLPMA\/7VXF0UiZMmBB8VIcOTdgxJJm0XdKrl9D732p8691n2rNvVX1z584Ngi5cuBC8ZcgF0+pFlOnTp5sZM2YE8blJBDuhPz09PfXwkLd2CyaA6PNgF8GvivDTiWFoMsrxshW\/UB9UDTyUpUc4oCGcB6HyIpy69KV3n7vY09theKa5J+9FTcrIWAL09hnXt8KP6OP0xm5rbCyo5eND2dYlqnaIT737XMWesffNmzcHrWHv3r3BVn\/KSQDhR\/RxeqgbXce2V6\/pltF8fPX1pXefm9gj9KwQyMJRW7duNUl+4qat7KHaA+G05+q87AlEPdRluCfLnHysc\/Xqs2wB7qTlS+8+tdgzTZILzjrW+EbgqQK2rYSeh7isI8JDWuI2u4sXLxrG9vGfOnUqmwbHg14bbgMYQ7X72rpDIOjtT37c0NtnfJ8hHkQ\/i2Ee3+qcXj0fwVCv3p32maUl9O77b7q9ImZqsW9+WMUsHIQ8TugtXB7ONs+qYRYO4czKuXLlihkZGTHz5s3Dq+441th\/HYdXO1b4Ef3wwmxeFWLUWN4BsZ0cthyPBrXc0KvnIxgtIyjAawL07l1\/UJta7FvVzLZt24Jpk3FDN3Z+\/bp164JkeIi7bNmy4CUrhnu4aQwODgZT3OyFxJa5+kePHg3O0R8\/CSD6Pj\/UpR3ycl87L\/vZXr2fNSary0IgU7HnpSkEmamVu3fvri+FQO8Hx4UCOASdmwG9e\/yJS4+dXwuE4\/bs2WN4a5YvAhGH7cGDB8esJU5cOT8JIPwM8eB8eKjLr9Y0L\/upV+9n+2zX6oHx4w039nbPKyp+pmLP264LFy4MlkDoG10QKLzlLVhbMASfuck2POqNROLbcLYc2\/O1LReB8ENdxvXt+L5LpUzzsh8XP+O5LpVDtuRDgCm13NjzSb3zVDMV+87NUQpVJ0Bvv3mYB\/HP4qFup2zTvOzHxc94bqd56\/xoAq750rt3dexeYu9aa5E9dQIIP0M8iL+PD3V\/umWLUa++Xp2V2KF33+\/orJxSiP3Q0NCY5wPyKxeTP\/7xO\/OnP50169Y9FnxikWEe19Xjnw8fNn29\/2DmzJnT4Hp6Fpi0Tmm1x64bvJ4ycww3etfap\/di3xfxbEB+fS2fm\/jO5oMPZgfz9unx41JfUAWc+IfJk82VG9vNmTNnGtyXX241aZ3Sao9dN3j9+eG3zDPHjxfQwtrLwnuxb6+4ii0C6QnYl\/mSvuxHTjx4Zht2+KV14XTYT5sO53F+2OGX1oXTYT9tOpzH+WGHX1oXTof9tOlwHueHHX6tXDieK\/sSe1dqQnY4T0Av+zlfRTIwhoDEPgZOdJB8q0pAL\/tVtebLUW5vxZ4XXFiPxz6IZR8\/l6qFl8yO18burI12a18uw1ZsxnYbxj5+hFnHMf5xcWzcLLc237C9Nn38rD1sObZhdosfYdZxbMPsFj8bzpZjG+bilnc94l72s8woC456w8+1sqhtvt4wqSOq3eFHHVrHsWv12I49Xoo9Fw8LrbGgGg8cebuWQm\/bto2NM46xXRZu4zu82GkdgoGRScqRJA5p5eHgyVvOzWnT6B+0ZEBWcZrzduGY+rN1yZZj7OpmXZF\/O05tc6WJW\/IiSfuN4+1imJdiv3TpUvPEE08Yu04OP68PHDhgECZ6LK6A5qtbLOjGWG+UTUnKkSROVNqd+LFWEZ\/Zmz179phkELQHLRmQVZwxmTvu0Y26SotEbXO4vvQKN+vh4WGzZMmSAGeS9htE9OyPl2JPQ\/3yyy\/NJ598UsfNPsJqP4FYD+jiDss4nzt3znAzijIjSTmSxIlKO60fQr99+3YDy\/fee6\/h28GkOSXB94GzikN+Prmi66oTNmqbJxvwhb9vnaT9NpzsyYGXYk9DZQgnSkQJc4E9oskvDdYKsmN+bPl5aO3D1geVI0kcm14WW7tmEUtWX79+fUySSZYMyCrOmMwd98ikrgooo9qmMZcvXx5Duqenx9B2cQTGxSHcN+el2PsAmQZD4zl79mz9BSf7YC8s+D6URTaWi4DaZrnqM2lpJPZJSbUZz64AGl7Nk7FBxJ8xb8YF20xS0UUgEwJqm5lg9C4RiX3BVcZXuvguL+OC2Wat1ESgMwJqm53xc\/1sL8WeRskHUqJ6x4S5Dt3ah60PKkeSODa9IrZJlgzIKk4R5ckyD9fqqpOyJSlLkjid2NDuuVm1uyTptGubC\/G9FPuLFy8GUy\/nz59fZ8g+PebTp0\/X\/bq5w7g8L1Q1TwXlIR5f5eJBaJJyJIlTZDmZRspMHb4HHM6XY1uurOKE0\/dh37W6asVMbTP++9ZJ2m8rti77I\/Yu2xdp20cffWSYevnSSy8Zevc49hEbxiMjTyrYs9lGst+xY4eZOXNm\/f2A5jhR5UgSh7SLcsyAGhwcNMzBRzTIl224XFnFIW2fnGt11Ypds53EU9u8f10mab8w8815KfZUxqZNmwLWzHDBcbBt2zY2TrhmG5l2yduWb731Vv1ljuY4UeVIEqfoAvOgGVt5c5lysW3+PnBWcYouWyf5uVhXUeVptpM6VNts\/L51kvYbxdZlPy\/FHqA0WOaC00hx7ONHmCsOe7AL+3DMuW\/+5dEch\/j4hcvAMf6kgWMfv3CcPPaxFZtp+M3p44ct1nGcV5zmdF0+pl6oH8uFffxcsxmbsM3aST1T32E7G+L09Rni49dunHD8rPaxFZvzbHekbfmw5Tgr+7uRjrdi3w1YylMEREAEfCUgsfe15mS3CIiACLRBQGLfBixFTUNA54iACLhAQGLvQi3IBhEQARHImYDEPmfASl4EREAEXCDgsti7wEc2iIAIiEApCEjsS1GNKoQIiIAIxBOQ2MfzUagIiIDLBGRbYgIS+8SoFFEEREAE\/CUgsfe37mS5CIiACCQmILFPjEoRy0VApRGBahGQ2FervlVaERCBihKQ2Fe04lVsERCBahGQ2Ldf3zpDBERABLwjILH3rspksAiIgAi0T0Bi3z4znSECIiAC8QQcDJXYO1gpMkkEREAEsiYgsc+aqNITAREQAQcJSOwdrBSZVGUCKrsI5ENAYp8PV6UqAiIgAk4RkNg7VR0yRgREQATyISCxz4drN1JVniIgAiLQkoDEviUaBYiACIhAeQhI7MtTlyqJCIiACLQkEIh9y1AFiIAIiIAIlIKAxL4U1ahCiIAIiEA8AYl9PB+FioAIBAT0x3cCEnvfa1D2i4AIiEACAhL7BJAURQREQAR8JyCx970G3bdfFoqACDhAQGLvQCXIBBEQARHIm4DEPm\/CSl8EREAEHCDgtNg7wEcmiIAIiEApCEjsS1GNKoQIiIAIxBOQ2MfzUagIiIDTBGRcUgIS+6SkFE8EREAEPCYgsfe48mS6CIiACCQlILFPSkrxykZA5RGBShGQ2FequlVYERCBqhKQ2Fe15lVuERCBShGQ2Keobp0iAiIgAr4RkNj7VmOyVwREQARSEJDYp4CmU0RABEQgnoB7oRJ79+pEFomACIhA5gQk9pkjVYIiIAIi4B4Bib17dSKLqk1ApReBXAhI7HPBqkRFQAREwC0CEnu36kPWiIAIiEAuBCT2uWDtTqLKVQREQARaEZDYtyIjfxEQAREoEQGJfYkqU0URAREQgVYE7ol9q1D5i4AIiIAIlIKAxL4U1ahCiIAIiEA8AYl9PB+FioAI3COgv54TkNh7XoEyXwREQASSEJDYJ6GkOCIgAiLgOQGJvecV6IP5slEERKD7BCT23a8DWSACIiACuROQ2OeOWBmIgAiIQPcJuC323ecjC0RABESgFAQk9qWoRhVCBERABOIJSOzj+ShUBETAbQKyLiEBiX1CUIomAiIgAj4TkNj7XHuyXQREQAQSEpDYJwSlaOUjoBKJQJUISOyrVNsqqwiIQGUJSOwrW\/UquAiIQJUISOzT1LbOEQEREAHPCEjsPaswmSsCIiACaQhI7NNQ0zkiIAIiEE\/AuVCJvXNVIoNEQAREIHsCEvvsmSpFERABEXCOgMTeuSqRQVUnoPKLQB4EJPZ5UFWaIiACIuAYAYm9YxUic0RABEQgDwIS+zyoditN5SsCIiACLQhI7FuAkbcIiIAIlImAxL5MtamyiIAIiEALAqNi3yJU3iIgAiIgAqUgILEvRTWqECIgAiIQT0BiH89HoSIgAqMEtPGbgMTe7\/qT9SIgAiKQiIDEPhEmRRIBERABvwlI7P2uPz+sl5UiIAJdJyCx73oVyAAREAERyJ+AxD5\/xspBBERABLpOwHGx7zofGReUXFgAAAGcSURBVCACIiACpSAgsS9FNaoQIiACIhBPQGIfz0ehIiACjhOQeckISOyTcVIsERABEfCagMTe6+qT8SIgAiKQjIDEPhknxSojAZVJBCpEQGJfocpWUUVABKpLQGJf3bpXyUVABCpEQGKfqrJ1kgiIgAj4RUBi71d9yVoREAERSEVAYp8Km04SAREQgXgCroVK7F2rEdkjAiIgAjkQkNjnAFVJioAIiIBrBCT2rtWI7BEBERCBHAhI7HOAqiRFQAREwDUCEnvXakT2iIAIiEAOBCT2OUDtXpLKWQREQASiCUjso7nIVwREQARKRUBiX6rqVGFEQAREIJqAFfvoUPmKgAiIgAiUgoDEvhTVqEKIgAiIQDwBiX08H4WKgAhYAtp6TUBi73X1yXgREAERSEZAYp+Mk2KJgAiIgNcEJPZeV58vxstOERCBbhOQ2He7BpS\/CIiACBRAQGJfAGRlIQIiIALdJuC62Hebj\/IXAREQgVIQkNiXohpVCBEQARGIJyCxj+ejUBEQAdcJyL5EBCT2iTApkgiIgAj4TeCvAAAA\/\/9Bww0eAAAABklEQVQDANKsN6iiVzWWAAAAAElFTkSuQmCC","height":213,"width":354}}
%---
%[output:7ba20e7c]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAXsAAADkCAYAAAB5eYQpAAAQAElEQVR4AezdC8ztRXkv\/lkoIiiIG0SRg2CDFzxRKxfN9krrsVHhYChGgm2iMQUTqA2muKP\/g2E3ReVPjXiwkALGsNMWaoMlcCDHesveUUrlqp70GIFWkKKCsEEuIvezPr+9n5d5f\/u3ru9a6\/2t9c7Oft6ZeeaZmWe+z8wz85vfZe20bt26pwsVDMoYKGOgjIHFHgM7pfKvIFAQKAgUBBYegeLsF97EpYMFgRUiUIovBALF2S+EGUsnCgIFgYJAfwSKs++PT8ktCBQECgILgUBx9gthxrZ2ouhVECgItAWB4uzbYomiR0GgIFAQmCICxdlPEdxSdUGgIFAQaAsCbXX2bcGn6FEQKAgUBBYCgeLsF8KMpRMFgYJAQaA\/AsXZ98en5BYECgJtRaDoNRICxdmPBFcRLggUBAoC84lAcfbzabeidUGgIFAQGAmB4uxHgqsILwYCpRcFgbWHQHH2a8\/mpccFgYLAGkSgOPs1aPTS5YJAQWDtIVCc\/Wg2L9IFgYJAQWAuESjOfi7NVpQuCBQECgKjIVCc\/Wh4FemCQEGgINAfgZbmFmffUsMUtQoCBYGCwCQRGMnZf+xjH0vXXHPNMvra176WXv7yl09SpzVR1wc+8IG0ZcuWCku4zqLT7MRedRvm6W9+85vpTW96U091Nm3aVOmcl2mKX3311VX\/9LNnZRPOyPtHT9U38fDHJbZq6m\/OO\/PMM4euvkm\/Jt7QFWaCeT3sLh3Z7LJl+\/gTSkeeEH76NGg8kEXGDFllRum\/sohudFS+F8knR34aNGwf6EAXesKJLk08\/DbRUM4+OvLBD35wB91f+tKXposuuijVB8sOgoVRECgIDEBgstk\/\/elP00MPPVRVuscee6R99tmnivvz4he\/OD3nOc8RrcJDDjmkivtjvj\/\/+c8XTT\/\/+c\/T97\/\/\/Sq+2n\/4mgsuuKDvZmS1dWxz+0M5+40bNyZA9+qIQXPCCScUI\/QCqIH\/j\/\/4j+kd73hHWr9+ffrSl77UIFFYoyLAuR177LEVph\/60IdGLb4q8tPW+Re\/+EXVL3P0gAMOqOL+HHbYYYIlesUrXrF0hX744Yenvffeu8qL8lWiBX8sQm984xtboMlyFaZtx+WtjZca6Ozt2A888MCq9sceeyydffbZ1WTipE455ZSlnUOTEeqXvPXLxfplk8s\/l0bIJaF8JI6H4rKJQiEvX1vqJ4NyObLS+C6\/zjnnnKWjCHXIt5uRRyZInfKCmmS0CaOQEdZ1Vh8d8eUjZZSVp516mkwQHcnRjw74Qmn8IPXIG4ZuvvnmJTuyZdC73vWupZ0cfekd9Qst+uxO3pXer3\/966XmLr744qpO4U477ZR23nnn9PGPf3wJa0c7dKZ76v6jrzrR9773vfT1r399SRbPFSN5cVjV8\/ERGXUicbxNmzZ1W+j\/nwzZIDj3L\/FMbn0uwCPok5\/85JKgOqP+CPFCYFidlVGePdglyucYiuNHv2ChfjzO\/v3vf79oeutb37rk2CtG9w\/nHjv\/2PXr44033tjNTZW8+ugQFO1VArU\/oS\/ZLd3jIuO7JtIz2TQ2+R36KLTffvsJUrQxDCZVge6fwIZeSJ8Co2524\/8o068f6lCXOsmrSJ+VwYMVvjjCl08uKK+DDHkyZKXVEbLjhAOdvcs7AwXQ5557brIjjYZc3l144YVJngme71ApyhmErFA9Jj8jSedkl4uCZ\/E444wz0llnnZXEg\/\/KV76yMnKkhfK1pX5pRA74AJQO4qzsXKTpbTCbPC4P5eEHqTN0Vc\/nP\/\/5Ha5wtHnyyScvHWOpi950inqE0vjypet03XXXpXvuuadi57su7dp1ybjllluSHYQ6avrKTrm+FWMFf7RBX3rn1Ujjy8\/5efwFL3hBeuqpp1Kn08nZyQLwohe9aBkvEs961rOScpEWvupVr6rwfvrpp6u66vlkELvB43Wve53kQIKpsWGM5MLGn3Gb81YSN3bUWa8DT16dP+k0XF72spctVfvc5z63uvpmPwvxUkY3Yhz\/+Z\/\/eTeWUjhT8+P222+vysBXfZXA9j+9xpv+oe1i1TGReb9SZxX13XnnnREdOuxlc33St17j2XiIcXLppZcu839DN94VhFXU001WmNT9Bj3oIx+RhxvbSK+UBjr7fffdt2qDI+KQqkT2h\/Nn2NzRMypFiVmVYsdjxcaTtmKJBxlYVm95IcexaBdQdpNx\/hg6RVmhs0VyymsTD3BHHXWU6DKST47e9D\/ppJOqBUX92pFHRqFDDz20GuwWCLsfPAsbGbLKMMaRRx4pK7nEpHfeH\/2Sxj\/mmGMqufofTpwzx6d3DD76SytvYZI\/jL7k+hH72C3kpM9hF3rSN8dVv9WJr5\/iTcTpcuzyNm\/eXO32t27dKpme\/exnp3e\/+91VPP9jcTCxTjnllGqhiLzrr78+ffGLX0wcPt4TTzwhSD\/60Y+WriqVpdM73\/nOKm\/Qn49+9KPVIgJTtmHL6Jur2MCgXz1sbiLm+Inrg3LsZ+yIq1sbxic88SzgHJD4NIlNYz49\/vjj6ZQuvuHoH3nkkXT66acnIR1e8pKXpPe9732JbtIPPPBAuvvuu9M44y36rD1zRH1HH310NZfE+1HT2IQ1zOF35ZVX9ivemBc2lxm6CaWNHeNdPCcLMl3wyOY+Dm8UggEsjAM2UVZ\/bKbFtU8PcW2RI68c3iRooLMfp5HYmTLM+eefv1TFeeedV03QvJORedttty2tmiZ48DkLjtBVhPrwgZJPFJP2q1\/9arXrla\/NkA1d8BHwLrvsMtGKTErOVOKGG25YOsIgQ1ZbdcfmcphDoJNjD4apnxHrY9zHsKBYWMh9MrvE12ZOnLm+5G2G\/hY9i+04+uZtDBunJ32dgStjJ8xZifcjdtlzzz0rEQ76pptuquIcB6fc6XTSa17zmoqX\/5EXCwKnFHnhqCJtsXj00UfTV77ylRTYf\/e7362ynUnLrxI9\/tAvnFk+5jgQY4bdYgL2qGIodj42OAkbIJM4xtpQlaxQyPg1juPc\/YUvfGFyRBML8R133JG+8Y1vpMDd1dXb3va25Gaupm0+HO2EzsPODzbTZ3XA4YorrhCtdrNsVCXG\/BP+YJTiuc1z3a699trKH7GL8Z7Xab4iPM45+iM9DjVhF\/Xk+hmDxqK8HDvpldJOK62gXp7inBW+wcZRiyO7BJNevL47jwEpL4jju+uuuyLZMyTncjMEtKltabrQSRxpnx7iyOAzwcUZ1+4M2U0qi++ylsPmHKTJ22mQi50cPmIoBhNXXj3k7BLw+lHeBiefO3YTT7+G1bdfO8PkwYyDp7vJEBN+UFnOYZdddqnEOp3O0pm9HXM4mV5HOVWhhj85LrLVH7jSj93wn\/e85yUOS7wX0S+cmV2b8ijvY31s9qprEJ+DVzcaZqEcVN+o+THW49hj1113TbCLeix6dAvbso9jH+ObjHLjjLf6XDaHzVH1WmzUPS7BcZi5NEz9nKkNwyBHDifzYZg6e8nAsldezue3zPPgBXaRXkk4cGcfhnOE4Sij3pgdrpXPwK7nLVra7t1gC2euf+EwYgAylN1w\/RKMQzKxBuEUVzUm4Hvf+97qeMlEsevX3qTIDsfOPSc6cqza2Jg9gaW\/+s0hylsNgr3F1hVAvf0mXl1m0mk2iSOgHEN6asu8cAUojmAHQ1hKz5JiB6vNTueZ+yidzrZ4p7MtlG\/3zylzOsrhzZqaxiaM8enieMxGSHyaBAN2NhcdA02zrVnUPdDZczI6bADkNxQoB3BHFfIMZA6PswOSfDvbfEXMd1WxiJBbKWnfDiTq0aa2pelCJ\/EmckWgf\/IsWgZVnfJLPHVx5iHTawDGroEcbGKSH3HEEdWTDdprIhOMzvSPxZWTCyc8qr5NbQzi5fjBRH\/1e1A5+a6aHLOIO8YJhxg4weFTn\/qU7JFJ3+0+4WMxjTp\/85vfVGfRxmK03aty+tnxyleefeoUDpvMuGQHa1yGroN2j+O2M0y5vM+dzjbH7pzeuNR3Ibuoy7gTwkg5mD\/22GNY1Uty5OuUzw+C9SujwMI8s1Mls1qkf8a39oWuXutX5\/LgceKJJyZzT3pWC0yun3YDO\/GV0kBnz8lEhw3eOL6wS3UpTTlKGNTOB8Xz3Wm+IsaNHka3iJCdBNHruOOOW3Ki2rQaqzt0EW8iTplh5eUGtQPXR87OLi3SeOLkUSxadLDgWPDIRDkyHCV8xB0hWPTEmyjXxy6LTN6HPL+fvspNguIS1sSwUA2qU1\/vv\/\/+SqzT6aQ3vOENVZyTFmGXT3\/606LJVVEVGfAH3jB15eEGrTHnhlZg7\/jGWPzsZz87oKZU3ddxJEbQ0RLbigvZTDvaw5sE0TXu+cTN9nHqjWMA9em7Omy23PQU70dsEn0OOfc2YhzSy83ZyBOSV26c8caugWGuY9x3Un8\/Up4d6oSvXCxEw2KiH\/qjrPGnv+I2U04s1Ft3+OSVi\/uMOe7KTpK0oz115vrl2MlbKQ109hpwSR8OUbqJ3IQxMOTZxdg1iZugYTSg4q3kESblmwhILpW1pU0ydHaGLt6PrrrqqurxUQblNNRht6OMhc6Cpx714ckjg6KtkLPgceycf74wRt\/zGzXqaqLcuavLbj+XG0bfXH7UeH3wwRXBeJi6br311iUxCwScDjrooIrnyOXVr3519Ty9xapiDviTY89JEYc7Eu90OpX9OGvpQdRkI7ZiMzbW3qA6BuWzGduRi\/EilB6H7IhtkpTVb5gaq8Ys3iAKxxhycFRePfSyGLsSi\/xcfpzxpk51ayN0HOfmauiTh1HPKJjkD22EbmFzuOpj3kbE+TRzVtp45YDFJ00xJtUb+sFOmn7CldJQzt7kdylvwtcbNDkox8HneS6F6\/KUdllfl83LjRM3qdQrjPIWGzrTPXi9Qs78wx\/+cPVqeC7DeegHnnrUhyedE17IGRxu+mg\/lxGHR\/2SF79OnA1c8YXqFA8aRt+QHTekZ94H2HpMjz7qdANZ2ESx43766aeXZd93333Vs\/adzrajBOllAj0S\/bC3eNBtw4YN6Z\/\/+Z971LCcDc8mG+kvG2tveYnRU9qId1CitHFiDEjbUdpZig9DbO49F3Mo5Nni8ssvj2TfMHeMjr3iCZwo5FHWhx9+uEpqg3yV6P7R9qD50RVb+q+fKBjqMz9XOu\/r9dBrWEzYlG3ZOPQSxthRl3QThSO2aMVVVZPcSnjGi2MjNo16YGgMRXql4VDOPhphrPp5HQABGTJ5WJe3I8lB1UGTTp2cS5SNcnV5DpVsU5vOFqMuMmSjPqE0flNZ+fogj0xQrhMZhBf5EeLJyynaCxmhfoUMHPSvzpef66IevDrlMupATXrk5fIyverN5cmoF8HWY3qBkTz1eWY+HJhF327O00vKvPnNb66esRcnE8dS2pD2boI85JE\/mBgTR3Tva+ChHDP9w8vpLW95S\/UIpnL0yfXTThMPH+lDXpc0fj+ijzJs1SmA8gAAEABJREFUR99+svLJkUf0r5dv0q+Jp516ffrq2FDdSN3k9ENavrrw8rLeR3CUQSbI0ScbS9OZvHJB6lGf\/CD9iXz4R3l8FHJN9UW5CJvqj\/IRNtVDT\/yQoWMTJtFOYBPydKa7fKG0PPrjoTo\/11V9ZJp4uW5hG7L1+vBQXkddB\/krpZGc\/UobK+UXDwFn3Z464bwNUDs4oQkXvXV+SybyyEorGzIlLAisZQTcM7BRQuZLYOGdD8eLrkAcDQZ\/nLC1zn6czpQys0fA7tyNN0dPWrebMWDrN3bjngYZuxxpZaULFQTWOgL5fbq4QjaPXLXAxvGOKwLxcWmunX0cCzhLczMDOCjfVY4LTCk3HAIuY106uwSNEvmjd5748ARSPpjJSbvhO60bXtooVBCYFwRsgFz5ui9R19nZvXlW54+anmtn\/+1vf7t63RlIjg6C8vO2UQEp8itDwNGMRxrjiQmPo6oxv+EnjVyeRr50odkg8PKXvzx5vjw\/LoiW8WyYgqQjr33hYmnkqthOPvxYhJPyZ3Pt7L1wwNxuzgoLrR4Cdug+NetxtvxYZ\/U0Ki33QsCj1K6q6vkcu3spsXkq91bqCM13eq6dvac+JnGWNd8mXH3tHZs5RnOcRpvdd989+VyrBUAavf3tb6+erY8dY7xsJa\/QbBBgDwtyvPORt2q37yko91LsMOU5WpAu91agMRz99fbHV4eTnq3U3Dp7g9NNQAM3HIiQ46lDiP+z178+FWrGoI7XKGl4u9yM3aDPGHhhZ7fddkvxTLLjmtd38Q8ZO0a2a\/po2YxsNLdjYRTb5LIcve\/Ye\/v0y1\/+cvUSWp4\/6r0VcyrojoMOSijSazH85a67VpuZ93XHuf7n2LYlPrfOPgannb2717nD4YDqAL\/shz9MhZoxGHdwxoKrfOwGPTHwr\/\/6r9WPjbjy8q0azp+TCRk7RulOp5PqR3B3\/s3fFDv1Gauwro\/tYdLs4hlyN9MffPDBHYrEvZNR7q2Yc2j\/W29Nu117bTr1sMOW3qvAXyv03IMPTl\/YujXpLyyE49ppB8NMkDG3zj4fvPEkCGcC5Gm+1jxB7BemqvzpG53qdDqVs49v5HgNv9PpyFqiTmd5eimjROYSgb3WrUtXNCwic9mZEZS+4oEHKumzujv7KtLiP3Pr7Hth6psejg1ip9JLblz+opWzOI7bJ4usp24cpbm5px67fUcGTz75ZPrWt75VfT9d3GOyISP0OKZPHRQ7QW0xiMO\/6f77F6MzQ\/Zi\/6eeSm\/Yc88hpVdXbOGc\/erCOX+tu+RcidaOZJzBO0qzcIj7gYx\/\/\/d\/T\/HdFs8Oe64+ZIS+UcLZr6TtUnayCLiH4su07Bh0\/PHHVz8lOWxLd+y0U4rd7rBl5lXOwnbJ9h\/qyftwzTXX5MnWxOfW2Xue28sGdok5ms6JPfrnJ\/xyfolPDwEO36LxiU98IvlJQZ8h9mnYvMVOpxzb5Hi0Le7eiS9fdjqdFDfS2fSSSy5JPpwmfxidj95jj\/SW7b8TPIz8PMpseOSRdG\/3jP6SrqNvOr5Zv359K7s1t87e+bzHwnzP27EBdDl+LyU4WnDEgFdoNgg4vvnMZz6Tdt5553T11Vcn91SiZcdqwz6NE2VKuCMC10xxx+iHSlyBuZmeO3ZfN\/UQRG7PHTVbznGcwxna+S7Pmf8UR3\/8o48mfWxy9G3u4dw6e6B6hdhA9Iy3ieB4wDGCnab8QrNB4H3ve1\/627\/928SpazE+cSw+6tM4yhRqRmD9+untGG2O3FC3u48fW7F58jZ0r2+9N2u5jcsZOtJZJIfveOr4rqN\/w557buvknP2tnD1HOa\/k5mCOOYdf74v8Oq+kr6meC4bDSvHxOrfzXvWg3AbyOJB169YttadNafxYqPGQ8sI1SsswasJgEvh4y9nCnNtJW\/vvv7\/qU\/CF5MjLz4lgnm6Kv+jf\/i399sc\/HtinprJt5NX7A4N5osrZU3h9d9dQaH31rGxbcSh2ard9jJtio\/bbiJ1WSuw8b7Tk7OdN8aJvQaAgUBAoCAyPQHH2w2PVasmiXEGgINAOBBxBtUOT5VoUZ78cj5IqCBQECgIrQsAR0YoqmFLh4uynBGyptiBQECgItAmBnVKbtGmZLp4d9yMPLsvq5FOx8Xx\/P7W9\/EVWSF7cI239ypS80REothods1mW6GefUeYDWXNSffSvp\/EKNSNQdvbNuCzjenbfpVlOviA4zIsmXv4iK1xWaUlMBYFiq6nAOrFK6\/aR9oMpNkMTa6RU1IhAcfaNsIzGtLvId\/5273bxajGIpYXSOW3atCmh4JHJZeWdc845acuWLRWFXAnHR2Dathpfs1aXnJpy1157bXrooYeW1Z\/byNg3Lwjge\/bfr2z5cZzPfe5z1TsBkY45Ry7mY15eHT5\/bl6hkCGPH2l5ZAfR1nu3pqD7b7o\/PbLhkUFFVjW\/OPsVwm+g2JnE90T8eIcqfVBKuFI6+OCD04YNG5LPQKy0rrVefha2WusYj9p\/b+v6llVc+dZtdOmll6aTTz45cfjejHcl4K35E088MX3qU59KedqVdr\/yoZsXMX2Yz5W6xcAC4jPd0uaxxUN7Id8r\/MnNP0lBJz3vpPTaj722cv67\/nLXXkVWlV+c\/RDwGwyx6gsNkBgMBiBHHIPVgDMYh6h2KBF1qXMo4SJU7fTYKGjWtiom6I9AfS5J+zlLZ\/DITyOyXcwn88s3sIb5acRhy5tTV155ZaXojTfeWF1ZxCchfEDRD+vE71tXQj3+WByCLn7lxenW\/W9N6\/Zal7Z+YWv1cmaPYqvG7unsL37wwbSWqJ8FLr744sp4YdjcuUc5zp9jMVDtHII\/i7DNdpqGbv0wbauttm69N60VGsU+dtJ77713Ouqoo1L8+pzfpMjryL+1lPPr8XHL+wBc\/vG3er2jpnc9a8529h\/cffe0lmhUg4Z8OHnfD3HJaUHwrfbIn0W4luykr+Niupq2Wrdur7RWaBT72MHbufu65ijliuzoCPTc2Y9e1dosccghhySDlZN3ybk2UZiPXhdbtddOdu8+s+wIxW9S5Jo6T8\/TveIrLd+r3kXht9fZzxHCceZIZXf1hz3GMcDdDIqnCJxL+sqgegpNB4Fiq+ngOm6trrbMAWfnPrO8efPm6sgUX51uuA77meWVltfeuERPR7hB0uPWNa1yxdmvENnzzz+\/qsFZMUPbhTi7N4DDiVcCDX+UtZOJz\/y6Qqg\/htZQrLDGRADeihZbQWF1yA1Z8yTI8ecVV1yRHOfQyNWx41B8Mp50O\/fcc5fyParp94svuuii6gmdenpQeW1Mmjh2err\/4Arf+JKOBWvS7Y1bX3H2fZCzUzj22GOTAdRLLGQYGflBFd9w9yKVp2gMYnGhtHjUVy97+umnJ7t7stpTFxIv1B+BwDKwbZIOGXZCsC22akJq8rw69vAPqttMOvLqD0PEHNrOr34RzZyKNM37lWdvc5o+ZM01c0690vjy1SE9iOIJIBs1dZFXVlq90m2h4uzbYomiR0GgIDBXCLhyjyeAPLefKy89zNV9Xmba8eLsp41wqb8gUBBYSAQOOOCAhHTurrvuEiwj998if1nGKiWKs18l4Euzq4tAab0gsNYQKM5+rVm89LcgUBBYkwgsOXt3vgtd0+ofRzZCi43abyN2KlQQaBsClbOPO9+LFHr80TcwPOoV\/RLHkxe8kcP166vngKdZziNcXuH2CFe04wNrHsvMefKk8eUjcTx5QdL48pE4XuQLpfHlS8+S2INd2CfaFceTF7w2hnVbtW2CF32mh4BPLCAtNH1LxxyOfDKrTZWzX20lptG+72v45sbhhx++VL24Z3S9wLHEnJNIvB1Yf61cmlP06NikZGYNyaLZatb4zUN7Phvc66rUgt62Z9KHwXTYOTdMXbOQWVhn76t2Pp163HHHJc\/CInGOMZ6HnQXAk2rD87+bN29O3s71Eod6hfnbhZOSUfcsadFsNUvs5qUt7zTElZmrSPPQ1Rte\/oz8vPQn9Owx51I+L0N2tcOFdfaMcOqpp1b4GlxIYuPGjYK5JC9r6IdJYpck9LZhvnhNSmaWAC2irWaJ36K05VMjxjXyIz6eY4++uTLwQz5+klB+m64Ghplz0Y\/VDBfW2QOVE\/E2nN0DEseT12bivO12DKK6nnj6EiQ9LZl6vdNMswv7RL\/E8abZ5iTq7merSdS\/Vurg6A899NAU94xuuOGGdMYZZ6Tc4TuGdXVrjNjkxI+atAEj85BeQdJt0CvXYaGdfd7REi8IzAMCa1FHDp2j940c5+Aw8B0j34065phjJCvy6fBwonH050umVWb5MxCB4uwHQlQECgIrRyB+q3QthKOiFW+Z5m+huqrzdFhel6\/ERjryfXgweCXsj0Bx9v3xKbkFgYkg4Ofq1gpNBLBSycQRKM5+4pCuUoWl2YLAnCIQz6Lnz6p7es5vD+RdynfxkZ\/v9nPZEt8RgeLsd8SkcAoCBYEZIuCc3g3Zo48+eumG7Ec\/+tHknZjLLrtsSROPM8bz+H6ztp6\/JFgijQgUZ98IS2EWBAoCs0TAd+Y5\/PghHzdsTzvttOp79aGH92ZOOOGE6pMmfhzkwgsvXJYfciVsRmCnlJozCrcgUBAoCEwDAU\/UND1ay+HHo4t+kMSOP2\/fDVt8Mh5N9thrnl\/i\/REoO\/v++JTcgkBBoCCwEAgUZ78QZiydKAhMF4FS+\/wjUJz9\/Nuw9KAgsPAI+LYOWviOTrGDxdlPEdxSdUGgIFAQaAsCxdm3xRKLqkfpV0GgINAKBIqzb4UZihIFgYJAQWC6CBRnP118S+0FgYJAFwFvvMbniX2iOKf654y74o3\/vVBFVujjaeJ+06FRuDB3QKDFzv4ZXX3+NB8c4gaOAfSMVEq+ed0rL5db7XjoSdcmqn+r24Bukqvzrr766uRFFP0zIdRDRnm8aZC6tVEn\/Lw9tmIzcvqf580qPsw4ohsdexEHw9GMq3PgQJe8DnWqu45bLlOPD9KV\/Y2DerleabLK6Hvogffd7363epEJP6d6H9SrHBn1KIuXk99j8Jx8Tp6drz9Tn5eJuOfqyQqDVw+jfToEwRW+uWzI9dIzl13NeOgZfWkKm+zQpHOrnX1MDC9Q1JV\/6Utfmi644IKl16vr+SU9XQTCNn5ApaklfM6dXFP+LHl0oMskxpHvtZx11lmpyZEN6hOHY8wau7msutSp7pzfhvgf\/\/Efp2c\/+9mNqsCzyZE2Cg\/JrDu3vH44SQvr1Vn4Nm\/enIy7eh5c\/VbwV7\/61cS5I7\/4Rm7nnXdOH\/\/4x6vFzBgxVvAXkVrt7H3\/oj4xciMw4kknnZSz1nT8l7\/8Zfr7v\/\/7mWCwcePG1M82lJDvGyfiq0mTHkfPec5z0iJ+R92OmQO36\/aWqx3ji170or6mm+Qc5Oh9BoFjpoMfMtF4vzkuH+25556JXcSbqNPppP322y994QtfSPoYn1N++umnU7TnDV3jutCOnO0AABAASURBVKn8IvBa7ewZB8iPPfbYkkEMAqv3z3\/+c1mVw7FjqhLZn9\/\/\/d+vVvG47LHyZ9lV1OCKfGHTyq5uuwn5QdL4VSXdP+qWp7yfThNHJks3u+d\/fdAXfcrJYDTxouBhhx0W0Sp86qmnqtDgNCEMVhhxrn\/0R3+U6GG3EoP\/Pe95TyUfen7729+udjL6AQPHP\/RFfkBC3+RJ64\/6xO2I7KqUiZ1RVXH3T+iiH35kosuq\/r\/iFa9IvXZL6lKnutVZFej+ydunc5e19F+afNAgjBUcZxzB+O67705f\/vKXE2zVg\/CF+RcY6f4v\/\/IvCY7yQje6SqMfdRdH333hHKXZmNy1l19e7SzDVsbDNd26rr\/44spGlcw\/\/MNSXPpft2xJtx51VHrtk0+qKu30q1+lnR5+uIrv9q1vJSShzj\/\/kz9JP3vNayq65nvfW1aPun58wgnp3q1bK1KnuvF\/cPbZ6Yj161VTEae451e+kl75qlelXX784xQ4yHz1vvtW9f\/wL\/8yHX\/88VjpWc96VvKd+u985ztVm45vfNWy6t8116TAS1twk5YH69\/93d+tygReBx54YM8xVDXW\/ePqo9PpdGMpacucMCaFMR532mmntMsuu1Qyv\/M7v1OFT3Yx3H333as5Y0wjVwjGYCWw\/U8+VumMXZfBY3P5ORkf8pDxKs\/8+ou\/+Iuqn9LKye9FcNEX86tOPjMR5aJ+dQbhyW+1s6cgMmiPPPJI0Yr8cIFva+i0M7z6eR+n9yfdQa5cVaD7hxGj091kEje4xIOUc5kdRhT6abSYoCEnjS8\/eELl\/XSaOOPceOONoisig4DuTZXk\/Yv8d7\/73dUCGGnhC1\/4wmRw7bbbbpJLpB8wMAmCaSf36U9\/OnU6nYqlP\/ol4UNU1113XYrFAy9IXY4iTAovv5hgFjO\/A8xeITduaMGw6NSx4DRhNEy98BplHMGiPo4Cq\/i0boyjTqeTIi9t\/0dXuMPjvt\/7ve3c5cHje++9nCHVrevxl79cLHGyTx5wQBWPP093ryx+9T\/+R7rnv\/yXivWrrhN7qFtG4jf\/7b8lJI6e6jqyn\/zP\/5n+s7todT0w1hJx2Pd\/5CNp4+mnp73WrUv\/X3d8PLo99+buLlg7kk888UQ1Hs577nMruf\/TdeT6+pvf\/CahP+uOl5f93\/+b\/nf3SIR8L+p0OlWWcbFhw4b08PYFqmJu\/2OM\/l4NK3YzLy0e28X6BkcccURa1+1PCMHfeLzllltSbKKMV\/mOcdg4xjieBYF+xpw0Z51vnvBQjHdxZByyuXhO5pg6cp72\/+AP\/mCJdf311y\/Fx40Yi+ZDvTyevFY7e583tTpTHoixUplAdUdLJic7RosBoA0uebHL5JDk4YWcHbK2GCF+Ck0orbx6lLFrUA7\/jW98o+gyivoAHANrmUCWMMDUF\/2KMAYGPQ\/s7mosHLGq09NuRDV2M8Igk9eOSj\/+6Z\/+aWlHSp6+nFfIRqhvHLg0OeFee+2VTALxvG0L7Ote97rq07PyHn300QQT2KjHpAxnaoKRn4Sj15bjIHjl+sBOHoxgJd5EjeOou7vsN444s05nm3Oq1wlnttKm\/kuTgXse4sPduTds7r333so5krnjjjsE1QLha4\/6hcG5C40j\/et0tukgrS3EcZFRt5C9OEnxnO67774qSU692jAuQs8qs\/unfuXYZSVlhL\/+9a+X7eLxgu6\/\/\/7EUdY3W5FfDy0a+mRc5DrjuyK99tprKzyUi7H1n\/\/5n1X79DH25DWRnzDUP3nGifGnzJ\/92Z8NvL9i7BrDsIWzOvbuLsI2OvyMTy\/jwZ0MWbZl0xjvxoJxSId8rgbWTRhHfep0bKaNXqQtC45xl9OmTZuqIvT0pVAJGKuTnvqGx\/e12tkbRBdeeOGS06I0YkSXeFu2bGk0JIBNcLKcjRVd3Pev99lnn+q8FXi5nLZMOnKAsap\/8pOfrJyZwYlvZwlA8SbK62vKH5VnsbBoIHGrs35z6PW6OCeE7yjm9ttvF60oDB4OvGJ2\/xiYblrZnXWTibM3ucVjIbntttuWdkP4r33ta6tdnrgJJoSxS18TIF+UDcpeNlJuWGILNiGf6+N3SPWNLfudobPtOONIe00EJ\/dHtKntHHfyMY5++9vfSlZkkf7L7jFHlej+iaOlbnSH\/zGOwkHoo99kDcHzzjsvkel0OpUjDH49pGPw\/qF7FGQc\/dVf\/VWwqtAiUEWG\/GMjwsbEOVWOhZ3x8foRpx75+Th65JFHKjY7V5HuH2OJAzM24wrAZqXT2bb4dUWW\/TeWHbvBJc8wVzhJOnPgkZfLGbvGsDxX4+piV8dONnT8Dd5VV11FJJHtdLbpAQN6mp\/wReIxV5WtCtX+5PXVssZKGuNOOTh5Cwd7sA39osJWO3tKAg6AJktuIHkM4vvWwJYO4oQYPtL1MM5bGYLzNFiRdsjGomDwcfDy6sCRq9Ogduvyw6QNGu2j0K9fOY4obj6FXODW6WwboME34PJFAR9PyAmgOK7AQxZLIbI7c9ZKt36LINmVkDbZRB0mrfZQbpOwKZkmGmccNdWDZ9H8xCc+kbQJIzwUGISdYsF0LPAX3fNZY61pB65sTsaRNoxPfPbjYMSRsU1GPBYaccRJCnNiU04LZijqzWV6xZ\/bPbrpdJaPm16yo\/DZNOSdmXuwgDMP3q677prgxd7y8elS7y8+Mk7dpPXoMTvoM35OjjPtwPH+4z\/+Q5DYL+YLB+lmcN5GLMp8jUUDfqjT2YYJfhwvjTJX6Vefe5VCK\/hDf7ohGNSrar2zD4XzlcvqZccoz8A1kMUnTe7Mx8podwXAiy++eGLNRJ36k5OVWSOMF47D4HB5eMopp1Q7cPmrQXZaMRmEnc62Qb8auozT5rDjiNPkVNk8bGPM4WvXro9zER9EnP4LXvCCSizK33nnnVV6En\/y4yHPxIe+N910U1W93e1BBx1UxY2jX3Vv6EpwdMImssDgW6g6nfbb2JWPBdACYRNgt761e+PZnJHWl06nU13Vi8cVbKfTqW6Qc5COa+zew0bkhqVeczVwHLaeXnLspi9h2wgdVyljEfMkkzjSZ2OXj5FGrXX2duvOVBnB7toum8JB+WSJ1TfyBoV2AWQYgvMM4CJ0OWSiW0jImeSOcvLdFf60KfrFYB\/+8IeXHaf0atvE5ojy\/OhHfXLnu5KQxxPvdDpLxzXSQTnuwTOwYPeWt7ylOvYSx4v8lYZsYSKrJz\/n1E5QDHoyOU1zHNGp0+ksNRd9Dp2MXZmB+49+9KOlM3v8fgRn45MM++Xj3644rnSGcUydzjYdYxzFWb66e9Gtt95aHRXJt1hFOzYibIDPYT7++OOiQ5F7Q8oTZlMhevDBB5Mze\/NMWr+b5uUR3RuvnrJzlRaLtvpg8\/nPf756MCHKnn766cl5Olk7d85S3a7GhEH44UTN+\/pumx3I5nLsiye0GdPGOHNVHZMic97cjf7DpV53a509YxqcFLa7NpFMniCrljxGcM4mPiyRV84kchNWOQPGoqL+uOmBj5wXy0cGHN4syVmjm0XapC+HLp6TyYjw7FDi0lIafkK7cqHLYaHB8ZGPfKRy0NLqjR1ofr4qL8hNNAMq0kK2gFtOePLgXJ9A+Ahfvjhc4SvuUpptxJFFNu67uAlmF4Mv5CC0a2eFV6dxx5GrFk41H3cmNr42ODnOm\/457hx7jKO3v\/3tRJeuxDiEKO8IrMrs8yee0GA\/N6hDNPDRVtQXef3CfByR63S2LQLidbIhinsP8rTDprB2tIJnrDhuggEdOT\/8nGCD8NxAtPiK77\/\/\/ks3Yx3Z4JmX+sT2n\/3sZ6vHLY2JwLM+L5VB+fhQ1u6enkGOX4x1soGp+DAU4115i0deRv10o2PwA2Npc5U+4rMi7cVJR\/39ktY6e+DEjSjxXpTfsOslU+dbiZXDN4EZzaQ2YA1cl3L5AMKXj8SVmwUZ\/PQx0AxYetK3V9smpDN7Bv\/DP\/zDpZdMOHELJ8dYL2vCqh+fnNCxAGcmXifOkxMwKWMS12Uirc0TTzwxKRO8PLS7szvGgyt89TGcCX6QG+4WGboGFkJp7bhZG7L1cBrjyOLjZqdxBHdtwr3T6VQ7TOlOp5Po9oMf\/ECyehwwFto4u4cjDNiZUKfTqe4FeITW7ix20ewOGxT4DLNDV6c2LN6wglmUl9ePPKAQRz795NRrsRbW5bSd4xOOOH+yxpWDM3u6dTrbFiD4GA\/I2ICPeVmvP9KOcWAd6aZQfr9x0lTG2DXe5cEN\/kgaOS7iK0adq8pOkmJRUmcsykLpoJ0i0sYQ0C6tmpwU47v86nX5Pqg\/yhlIuRxn4vlaiwG+wR6TTVq+y0ODRjqelhCfBtHj0ksvXVY1nTljzE6nk1796leLLtHXv\/71ysEsMboRTsExlHcDlO+ylv6bzBxBMKQ9NWKSBq8ewsWkzcvlMmEbbZoIeV4el3fqqacu01dZOsI6l42xkNtDvvSgdqLspMYRHb\/yla9oPsU4gld98QvdPP4n3ul0djgaU86OPxyKSjudToqdf9SPH6R9Y997D8HrF9oA\/PCHP9xBxOONmJxp7Lilc\/q7v\/u71Gvhp3vI6l8TvpFft+fll1++zO4hp2\/13bey+bwM2Tw0lowDYyfnRxxfPrngDRsa7\/CmW14Gz4KM12uuBib9MFZ+pWSM158407Z+q9sVR6udPSURsF0i5mSnA2D5OXHEHEhu1Chv4QBKyDNUXmc9n5zJFjLyv\/GNbySDBk9eLoOftyuviZRTfhj5uo7SjmmUf\/Ob31x9\/A0O8MDj0NUrHvTe9753SQ3l3cTDMIk+85nPpLe97W3VUQ55dcNIX6VhR7ZOeZvkcqKL\/CjjMjfOVPHskOLYBV65vsrSMdqHlTJB0nlb0pE3KNSXvKy49nJd1Yffj5SBUbRHX7ZwzwIvyqpLGonjkxMGKSNvSbf16ytbsKNySP0hL9Q+nZWTdrn+zne+syqnHmVQlCP\/p3\/6p1U++SDn3\/SBtf6ok6x8ZR2bHHfccdWChlcnZYNHF20H761vfWty5aNuMhGKI0+uhN1hEOW0b2yQCVKWfvo0iOgd5fIQPy8rLV97+h154njyyDTx5eGTFQaRlxckDRPp6EM9HWV7hepQnk719upl5JMjj7SVl58LZ1\/vVFPaAOFEmvIKb\/UQCEdPA5eVBqHdhjib4S8aucyfd\/JIrfn0kpe8pPre0rz3Z9L6z+OYXQhn7xLUjnQeDbDoOrux7MkRL2\/Zxeuv3YbLfue8FgO8RSGL2byTJ2HiRSYvZnlSZt77NA39523MLoSz93SC4xsOZN4MMDl921mTS0uXsMJcQ0975OkSbw8CZT61xxaT1GTunb2jAI\/j9btTP0nAFqEuZ3l2OpzwsGehk+y33bzHWd0ziN3+JOsvdY2PQJlP42PX9pJz7ew5DUcBzuPqO8e2A7+W9XND0dMJ9acu1jImbeh7mU9tsML0dODsp1ewhgVkAAAQAElEQVT7lGuOF008Yzvlpkr1E0LAi1Be63bk5ux+QtWWaiaAQJlPEwCxxVXMrbPnNLyRl9\/464Wznf\/PXv\/6VKgZg164TZrPZieffHLyIpJH9ZrqLzZqtlHg0oTZJHhsM+x80l7oU8Jme8GobTS3zt7nZb2x6K07zhx5VMzxwEUXXbTDp49f9sMfpkLNGMBu2gOTM+HofU\/FCx6eoGpq886\/+Ztipz5jdVq2GjifPvCBZeYqdmqeS+FjpmWnZUYYMTG3zt5NRs9qewon77OPKg370bC8XIlPD4Fw9N7O9R2Uptfqp9d6qXkYBMp8Ggal+ZaZW2fvZpK3MsHP6Xu6xGcBnve851Vf0MMvtPoI2MH7zQHPbfssgKux1deqaFBHoMynOiKLl55bZ9\/0so6do++1yDN4F89c89ejY445pvqJOz8cEdpz+L6t4xPWFoPgl3D1EDBn6i+\/lfm0evaYRstz6+w9auk5cWEA46afszIOP3glXF0EHA+46grycSbP13tLk\/1W4zn\/1UWkna2bR+whDA3LfAokFiOcW2ffBL\/dfHlZpwmZwisIjI5AmU+jY9bmEm129iPjVl7WGRmyUqAg0BOBMp96QjOXGZWzd\/SxCORGLSsI8\/7g5ekSvyblGMwSH59gjTP7XIeIz1KXaHOewlniYx5pT1jHCL\/OW2tpGDQRHJr4q82rnD0l4ky1hNu+J95GHIqd2mubfLwUO83QTtu\/\/5\/jP4s4G\/ci7ffKW03+krNfTSVK2wWBgkBBoCAwXQSKs58uvqX2gkBBoCDQCgSKs2+FGYoSs0egtFgQWFsIFGe\/tuxdelsQKAisUQSKs+9jeM8Zf+1rX1v25Io77WjYtz99F4as0Nui4n4gok+zJWsMBIqtxgBtxkWKjWYMeK254uxrgDQl\/UC2O+zbKQm9bTjM25\/eSCQrbKq78CaLQLHVZPGcRm3FRtNAdXCdxdkPxmighJ263X6Q3btdvIJ29NJC6Zw2bdqUUPDI5LLyzjnnnLRly5aKQq6E4yMwC1uNr10pCYFZ2MicMt\/qVxuu5PHoMYgefvivUy8aVHY18ouzXyHqBqZfXjr77LOrHb9vvqjSjzYLV0oHH3xw2rBhQ\/Iy0krrWuvlZ2WrtY7zSvo\/KxuZT9ddd13y5dxbbrmlmruu2H23aePGjUN14fWvf1\/qRWmoGmYrVJz9EHjX3yCMXYGiflrPwIljGkc79W\/skxuX1KXOccuvtXLFVu23eFts5HMQ0Mp\/1vS8885LflzHrl9eP7r11v1TL7Jw9Cu7Gnk9nf3FDz6Y1hL1A79+xpg79yhncFgEHOX4xazgzyJcS3bS136YttlWdF8rNA828vsKftnOmDFvkU9v+5xHP\/3nNa+ns\/\/g7runtUTjGjCcvJ9HvPTSS6vLQT+mPW5945RbS3bS13EwUma1bUX3wbQY8w7e49CsbeTK2ZWGnXhQ02ZunL60rUxPZ982RduqzyGHHJJuu+22ysk70mmrnkWvlIqt2j8KZmmjO++8M\/nBln322af9wExAw+LsJwCiy764g3\/mmWemYY9xfvGLXySXkfHkzpFHHpnK77NOwCB9qii26gNOS7JmZaMrr7wyPfDAAyl\/mMINYk\/ExZwcFhLlHAMFSQ9bdlZyxdmvEOm4uRPnfvvuu2\/1mGTuxHs1oazB5pzQIHGF4GmAXvID+CV7AALwJlJsBYV20ixt9NOf\/jSdddZZ1YbL\/ENHH310Ou2009IoD0Vw7PkTecaXtCOpNqFcnH0faxgMxx57bOp3PBMycd7np9z8FJ8XqQwYT+mIC6XFo7562dNPPz3Z3ZOllrqQeKH+CASWgW2TdMgUWzWhM31e4N8mG8WcjDFhfuINi4Yr+iOOOCLZqMW81T9pc3nYemYhV5z9LFAubRQECgILh4CjHuf9zv2vv\/76Zf2THubqflmhKScqZz\/lNkr1BYGCQEFg4RA44IADEtKxu+66S7CM3H+L\/GUZq5Qozn6VgC\/NFgQKAgWBWSJQnP0s0S5tFQTmFoGi+LwjsOTs3YkudE3j54zbgovB1hZdih69x0qxU29sFmXcsPG8UeXs4070IoU+XVB\/O86bcnjy2txXH1V77LHHkke4Qs9TTjkleSwz58mTxpePxPHkBUnjy0fieJEvlMaXLz1LYg92YZ9oVxxPXvDaGK4VW7EDe7BL2EEcT17w2hhOy0a33357Qpz+i1\/8YsEyMocjf1nGKiUqZ79KbU+1WW\/H+aDR4YcfvtSOuDvnN9544xJvXiJ333139QLIYYcdtkxlaRPO42KTklnWwMoTA2sotnoGolHt+UzJ6caKjZ7Bt602ekbD5tjCOntvx91zzz3puOOOS56FReIcYzwP2wxJO7meUd68eXP1dq6XOGgpPPDAA9NVV10lmSYlU1U2wz\/FVh+r0B7HnlXBGfwpNmq\/jQYNg4V19hzfqaeeWvXfEQWS2Lhxo2Auycsa+uHy2dmn0MfX8sVrUjKzBKjY6oPVvaJx7TkLWxUbtd9Gg8ZBq539IOUH5Rug3oCNc0RxvEHlVjuf8\/blPY67rgte9EcoPS2Zer3TTLML++gTEsebZpuTqHst2Yo92IV9kDjeJHCcZh1ryUb9cFxoZ9+v4yWvIFAQKAisJQSKs19L1i59LQgsHAKlQ8MiUJz9sEgVuYJAQaAgMMcIFGc\/x8YrqhcECgIFgWERKM5+WKSK3KIhUPpTEFhTCBRnv6bMXTpbECgIrFUEirNfq5Yv\/S4IFATWFALF2Y9h7lKkIFAQKAjMGwLF2c+bxYq+BYGCQEFgDASKsx8DtFKkIFAQKAj0R6B9ucXZt88mRaOCQEGgIDBxBIqznzikpcKCQEGgINA+BIqzb59NikZrG4HS+4LAVBCYS2f\/gQ98IPl1HJ\/57UVnnnnmVACLSnMdfIc8+PXQd\/S\/9rWvVZ+w3bRpU5U9bNlKeEp\/Qq8tW7Yk+tTT9WbpDmthPa9XWr3qV64XFTv1Qm8bv26XeppU8HKMjTl8+YOo2GkQQoPzYQ1z4x2e9XTUYP7kdpr2+I92hXPp7Ck+iHwiGLCD5NZq\/j777JP8alf8dJpf8fLLXpHOcTEgX\/nKV+asicWLnfpDOchOb3rTm9IFF1yQXvrSly6rSBpf\/rKMMRPFTv2BG2Qnpfmj+jyCq\/klf9q0sM4ecAb8pAa7+iZF8X1t3wRv+h79uO2MUu6AAw5Iz3nOc9IDDzyQ7r777vTiF7+4Svslr+9\/\/\/tVVbE7MSArxpT+FDv1BnaQnY455pj0\/Oc\/P1mkzz777GRMCaXx5feufbScYqfeeA2yk92+X5VTg90\/O918882S6dBDD02z8FNz7+z9chPgcgImFDkzRhC3qrp8cqnFieEhqyq+MgyCh4D\/zW9+szp+kY\/IyutF6lU\/WWXV0SSrHe2RiyOgOi\/0JUNWfl5X3hYZ8mTISke9eRn60Ev+xz\/+8cq5m8Aw9CtJZO081EXWzlA+\/kpJG7mNxOmq3mInKDxDsB\/GTpdcckl6xSteURX0E5zXXXddFRdKS+y7776CoanY6ZpqzpsDk5xPhxxySDXfHnrooXTZZZdV9rj++uurMB\/\/FWNKf+be2ffDxe7m9ttv7yfSmMfIZ511VrVjygXscA2CnBdxzvfzn\/98dTmt3QsvvDDFDjlkhg05Xk435A2Gk08+uTpbx+MM6o6YfDhwMpMiffnyl7+c7PgnVWe9Hm0UO9VRGZyGm1+LsnAK41ej4khhcA2jSWiv2Gk0zEL6k5\/8ZHXV9a53vavyC\/zFEUccUWVbmC3QVWKKf7Y5+yk2MO2qOUY71Zw4Ze3ecMMNFbDiwxIjHHfccUur8CmnnFIZKS65XIpZDOr1bdy4ccnRn3vuuclRTV1m2LTVP9rNd792B+pwae4SXTx2YuSVw+tFFh+DDWact8nrkj\/KKi\/+oQ99qKqCzIc\/\/OH0ne98p0qv5I82cxuJFzs1Izqqneq15OMjdo91mV7pYqeLq\/luHpgPvXDCH9dO\/MdFF11U+Qtt2FjGQq3eadHcO\/tewAAxLpd6yTTx40alvCuuuGJpsTBp1Llhw4YdHLkJYmetzKWXXrpDPv4olC9S+qDdKG8xikt3zvjKK6+ssgw8+laJAX9i58fZ26k56nL1EOf3iquP05\/2INQ3fdTmKFTsdHcjXI4aYxHNx0ej8AjMYqfeYA0zn\/LScX8Mz6bN4iw+bVpYZw9EK6ZVdBIgupFqV8wJ9qvvsMMO65c9VN6dd945lJwJmDvju+66q7pRN6jwG9\/4xuqIijPQnxh89foG1TOJ\/GKn3iiOaqfc0bOl8Z+Pj94tDc55\/vOfn9RX5tOOWI1qJ77E0ZurcrVZnJvuscmbJM29swcY4HKKSzC71SOPPHKSePWs67777qvy7PBnYbiqsRH\/OOt348+ViKJ0dZxST\/e6L6HMuFTsNDxy49ip7uhPO+20pavS4VtOqdhpeLTGsVNeu6tyGy68SWwS1dOP5t7Z9+vcSvP222+\/pSrsaJyfNzly5\/luoIbhjjjiiOS4ZanwlCJ2xXk7sUOfUnOtrXat22lSjn7aBl7LdrKBsrHytF4+Z6eNeV7\/3Dt7u1Ig5vTFL36xOqbQ0V\/84heCFKFHCY866qiKx4G7IqgS2\/+4K+7uuGT+\/Kubo64UtFd3+M7zXS5\/9atfrY5R8jbUM0nSzi233FJVmbdjl3H00UdX\/F5\/HNmceOKJ1ZM1zuubbs7Cw1l9rzrG4SsDt9xG4sVOkNmRRrFTPoYd3Yy7ow8tip22+YZJz6cm\/8MPmcOw50OE06S5d\/b9wDH44+Zffg4eA7rpUUXONJy2nTOHxDE5V9OW3bvLL\/E6eQLntttuq9jT3N3rk75pKPpCT2lOXNiL4samBc3C1nRztlfZafH1RZ\/UX+wEhZSGtZNjSpsQpfLxaswiO0p5k6Bipx1RHNZO559\/frXJUkPMWaF0P58if1K0sM4egHaxdknAclPEeaR4kOMXRzORjpDT9tSNwR08Ifn8eWa8Ol111VVT393rk77pY7SvH57tj3SvMI569M3CFlcsrhake5WbFl8f9EWftFHsBIW09EZzPzvZfcbOcFup6f0tdmrGdtj5ZG7xHXxIXpN5iy8\/508j3m5n36PHnLGdtiOHXtQEIEeSyzuuiJcd1KfeaJLz8fRNXT7yySojX729+IxIF3LaI9dUtolHNteDrngor1fdeZ78XkRX8qGLctLCXmW0deqpp1Y7k6bLTU7HjV87SRS7ybxP9YVWWruwUX\/edugoH9GVfuIwV2\/I5\/jIR+Qjn6wy+OrtxacDXchF+aayTTx15nrQFQ\/l9ao7z5Pfi+hKPnRRTloYZfI25TVRlI8yTWHep6Y68GCjL3n50FE+0hb9xGGu3pBv0pV85JNVRln19uLTgS7konxT2SaeOnM96IqH8nrVnefJ70V0JR+6KCctbCpDTn5QL7mmsivlzaWzX2mn5708zh10WQAADcxJREFUZ8qpovz+QezS7QavvfbaiXZz4\/aXxuqVcvRnnHFG8m6AAexJKLtNNw1Dlo7vf\/\/7k3sEZDh6aefNIbOI4WrYaRFxnHaf1oqdirOf9kiaQv357tq5H6eP7Iw055LbDkZ8pcSZ27V7TLOprnghJM7ctevlrri57ckD9y\/cy7DbUofdkLTzZulFpVnaaVExHKJfKxZZK3Yqzn7FQ2X2FXCWdslNN2OdAbpUnIRWHL1duzdrfR+nqT0f2qovLnFV4WWTeLswn1B0k3YFoA3pRaRZ2WkRsZtln9aKnYqzn+WommBbdsl28o5FcprkGaBduvsWzkgffPDBHbS3a\/cESDxWVhfwXLWnffC93SvMyVMkkZ\/zFyk+CzstEl6r1Ze1YKe5cPacipcRnP3WBwOeI4wg6bpMSRcEmhAovILAWkJgLpx9r5uDHLsbfY407G5X68bfXz\/88NBjZlqyQytQBAsCBYGpITDK\/J6aEj0qbrWzd57b6+ag3f6wN\/5i1z9u+Mtdd61+0KBX+fe9\/vV98\/Ny05C9d+vWodvPdYl4j7GxKuzQadzwp+94R2ozjduvKDdNo5hTrqCjLaENVVOb8oLuOOigNGiOhOyihtH\/mN9NmK02r7XOnqPvd3Nw1Bt\/dv7jkjPpZWXXr6++eR28\/W+9dVk6+E3hNGQNoqa2huWZgOoYlTyb7DFPN2mbynob1ieU5Xn5RJiTG76Rn\/OH1btJ7v\/8r\/+V2kyvfNWrhh4rTf0b11Y5vk1xjt6P78jzhJe2XSmL93L4ZJAxvfOdd6Zf\/df\/uqK+qWve6JxDDkls+vH776\/6Dgt9mJad2Gdcaq2zH3RzMG7srdUbf+MafNLlLIQHdXd2BneQY7Xddtst\/exnP6t+3\/aBBx5I73nPe5ZdfUjXn+KZhG5veeKJdPQee7SWJtHHadThtf89urj5VIhFXBueUvHGpytoiwFeL9pr3boE+175i8g\/\/tFHk2Mbfb9kl12WunjNNdcsxdsUaa2zbxNIRZfeCMTAtsNf373i8VLVw917GN\/97nfT5ZdfnjiOX\/\/61+mFL3xh8rglmR\/\/+MdVmrPvXXPJmSUCnkbx5JUwb9dinqf7xY\/efffkSLGfzKLkbXjkkSVHX++TMZ5SqrNXPT3Xzv5Zz3pWOumkk5btGI8\/\/vj07Gc\/e9WBnRcFwlmPq+8vf\/nL9Gh3h+MxSnX5IBsnHo+A2hG+4AUvSFu79xV8s5vMwQcfXKU9Zz9uu6Xc9BFgO7+KZiG3aA9q8eqdd05v2HPPdFP3SAMNkp\/XfI7++O6Yt6Ofpz7MtbPfaadt6js2WN\/dVaJLLrkkPdG9lJ8nI6ymrjAbpn07Ps\/1u7TP5R2nPdLd5fhwnLpQ\/lJX3Fv5+te\/Xp1pykfSnL17M3l9Jd4eBOITvK7IhtXqZ905yeHf0Q0XcZdvETu+6+j1cVhM2iK3zVu2RZsR9HBjr9PppE6nk8Tzor1u\/OUyJT4ZBHyPZ133vNaO3q4deaLDrlALFgNhubcCheGoDVK+W+SxZmf29QV+GP3cN\/n\/d921OtbhIIcp02aZK7r3nfSDk0dt1rWXbnPr7O++++705JNPpqeffnrZz685KnCM4AZvr04X\/uQQ8CSOxTWurjy9oXZPdoTDly40Pwhw9H557bbbbkv5VdqoPTir6+wddVzSvXlpl89ZjlrHastz8nT\/WffIeFgnf01bb9BSrO0UPzLCkYSuHgvbtTuYdukOpOAJfbALiQcZMBEfJ\/xt94biOOVmVebmn\/xk2X2LUdtdCT6wdl7PRtplF8czSBzfJxWE8oPYMi8X\/JXooo6VYqGOadJK9VspPsP0ja3Yhm17yY+ixzE\/+EHS77bPo6a+vujf\/q3S\/dAf\/WiHOQaDJlrfPVJu4q82r9rZU67Q8mfn24SHQTKUPt1BVuRW147FVquL\/6zGPzvPG1XOft6ULvoWBAoCBYHVRmDrvVvTA1c8sNpqDN1+cfZDQ1UECwIFgYLAMwis22tdemr\/p9L9N93\/DLPFse3OvsUaFtUKAgWBgkBLEdjzDXumXS7ZJdnlP\/6Wxystnf1XkZb9Kc6+ZQYp6hQECgLzhcCuZ+2a7PIfvOLBxOG7b5Ba+K84+x5G8dig58Wt0nXq9WGopqrIqkd98utpvELjIwBX+NZtJA3rYWsmqx71KVNP4611Wkn\/4QpfdqkTrIetm6x61KdMPY23WsThP\/zXw3\/ufNZ6Fmc\/AHGPD1qpg6S9bOJZ5AFFS\/YMEWCXsJFQuthphgYYsil2YZ8g6UWy00537NTam7bF2Q85SEPM76v6VkikhXYXsVvxG7CxEOB7ntwz5xdccEH63Oc+l\/J0fCqAXFN5dZ955pmCQiMisBp22rRp04haFvHVshNbxZwz\/8yzSMsb2zJHbE5PvOWJ9KW9vjR2FdMqWJz9iMj6Ee177rkn+VaMogaKnUm8QXrppZcmbx9y+F\/60peSnYs3ek888cT0qU99alnaW779yqt\/IWgVOrEadvIS0ip0da6bXC07+d6Pq4stW7ZUGzBvgkubxzZn5u8gYGNxyMP\/\/t9fm35y80\/Sx+792KDiM89vdPZbt96b1hL1Q91OPDemtDdCnRki3\/qWH86fg\/ea+ZFHHtmv2ipvpeWrSsqfCgF2YYcg6VnbyaJeKVP+9ESAXcJGQunVsNOVV15Z6XjjjTcmV+pXXXVVlb7uuuvSAw88kJp+bKcSyP5YHOq0ZcvLlz74l4m2Itro7Net2yutJepnCTvz3KBW\/r333jv5ImB80dEvMuV1DPsN8JWWX0sLsr7mGNfjbbYTXem\/Vkh\/e1Eb7eTbTvWPKfbSf575jc6+PR1qnyZ28HbuPri22tqtpQVZX0fBu012ojf91wrp77DUNjsNq\/c8yhVnP6bV7N59edMl33777besFud\/yxg9Eist36Paws4QKHbKwGhxtNhp+sYpzn5EjN24cQPHWZ9f79m8eXN1Roevqo997GPpwAMPTHEGiNeLVlq+V72FnxJ7FDu1fyRMwk7Ry9WcT+a9exBB0qFXW8Li7AdYwg2kMKDQ51+vuOKKpadx3JD1BA6+fE\/mnHvuuUv5Hi3bY4890kUXXVQ5oHp6UPkB6pXs7QgUO20HouXBItqJYzfv3c9zf899CWkLWZvMUZx9D2vYJRx77LHVrp0Bc+Kg82LSke+n+5xDRr7HK9\/1rnel4NfT5PqVj99yJVdoRwTaZCfjZUcNCwcCbbMTfehlrnpyzryUxmdHc1J6EMUTde7jqYu8stLqlW4LFWffFksUPWaPQGmxILACBLwUGU\/UeW4\/r0raMSKZnL+a8eLsVxP90nZBoCAwtwgccMABCenAXXfdJVhGfu0r8pdlrFKiOPtVAr40WxAoCBQEZolAcfZjoV0KFQQKAgWB+UKgOPv5slfRtiBQECgIjIVAcfY9YPPlO49SNpGPJ7Xtsaoe3SjsgkBBYEoI+MQCUn3Tt3Ta9hmG4uxZqoE+9KEPLT126blZH7nyjLBHLOMxyoZihTVjBMqiPGPAx2xuEe3kcc14C77++RRpPoPMmJBNvFhx9iuANP8G9je\/+c2UP2ZlcJ9zzjnJr+q4OihXAysAuk\/Rsij3AadFWYtqJ8\/lb968Ofm8tZerQC4c9i168rOi4uzHRJqjP\/TQQ9Mpp5xSXQHccMMN6Ywzzljm8A8\/\/PBkILga8JZtfOd+zCZLsTERYCsLLpqLRXnMfs57sXm1k5eoXP278jfGhOZ7vGTVFrsUZz+GJezgOXqfTYjLtPPPP7\/6DvYxxxyzVOPNN9+cDAQM38\/2oyeHHHKIZKEZIcCBsFVZlGcE+JjNzLudzHObuiDpMaGYWrFGZ7\/13q1pLdGo6MaLEvmLFC7n\/AhCXpcv+UU68of9ImaUK+H4CJRFeXzsZlmy2Gk2aDc6e7+SvpZoNlBPvpUdF+TFXqRHRbBNi\/JastU822lU3edJvtHZz1MHVkPXpsetfBDJz6vl+uS7+MjPd\/u57DjxtbQg6+s4GLWlDP3XCrUF86LHcgSKs1+Ox1Ap5\/RuyB599NFLN2Q\/+tGPJp8yvuyyy5bqcEc+nsf3M4b1\/CXBEpkKAm1ZlKfSuQWqtNhpNsYMZz+b1haoFZ8e5vC\/+MUvJnfg3QQ87bTTkoUguumG7AknnFDl+771hRdeuCw\/5Eo4HQTYgo3KojwdfCdVa7HTpJDsX09x9v3xqXLdWfeNazdZK8b2Pxx+3H33zXqDdntWFbhhi0+mvIhVQTLzP2zE4ZdFeebQj9RgsdNIcI0lXJz9WLCVQm1EoCzKU7bKhKovdpoQkCNWU5z9iIAV8YJAQaAgMI8IFGc\/Jat5PRxNqfpSbUGgIFAQGAmB4uxHgqsIj4dAe0tZkFF7NSyaQYCNkHih8RAozn483EqpgkBBoCAwVwgUZz9X5irKFgQKAgWB8RBou7Mfr1cTKOWN1\/g8sefoc6p\/ObFXc16oIiv0\/Q9xnz\/tJV\/4BYGCQEFgWggUZz8AWZ8u9Zx8Tp6drz9T31SNT5ySFTblF97KESiL8soxnEUNxU6zQLl\/G8XZ98dnYK6deq9dvx293bywXpEfN0HBJ5PLyvPjJ370JGRK2BuBsij3xqZNOVOxU5s62GJdirNfgXE4ep9BOPvss6sfMPHNdNWddNJJghXTwQcfnDZs2LDiekoFKbHVtBflsjCvfKTNyk42V\/WrDce2eCvvRTtr+H8AAAD\/\/8APckAAAAAGSURBVAMAhoTa1\/sMWzcAAAAASUVORK5CYII=","height":213,"width":354}}
%---
