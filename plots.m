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

    I = NaN(size(x)); NA = NaN(size(x)); 
    for k = 1:length(x)
        xk = x(k);
        parts = ["top flange"; "left web"; "right web"; "bottom flange"; "bottom glue tab left"; "bottom glue tab right"; "top glue tab left"; "top glue tab right"];
        height = h(xk,c.MIN_HEIGHT,c.MAX_HEIGHT);

        web_area = c.STANDARD_WIDTH*(height-t(xk,2,3));
        glue_area = c.GLUE_TAB_breadth*c.STANDARD_WIDTH;
        areas = [100*t(xk,1,2), web_area, web_area, 100*c.STANDARD_WIDTH, glue_area, glue_area, glue_area, glue_area];
        centroids = [height-.5*t(xk,1,2), c.STANDARD_WIDTH + 0.5*(height - t(xk,2,3)), c.STANDARD_WIDTH + 0.5*(height - t(xk,2,3)), .5*c.STANDARD_WIDTH, 1.5*c.STANDARD_WIDTH, 1.5*c.STANDARD_WIDTH, height - (0.5*c.STANDARD_WIDTH + t(xk,1,2)), height - (0.5*c.STANDARD_WIDTH + t(xk,1,2))];

        centroid = sum(areas.*centroids)/sum(areas);
        distances = abs(centroids-centroid);
        parallel_axes = areas .* (distances.^2);
        Is = (1/12) * [100 c.STANDARD_WIDTH c.STANDARD_WIDTH 100 c.GLUE_TAB_breadth c.GLUE_TAB_breadth c.GLUE_TAB_breadth c.GLUE_TAB_breadth] .* ([t(xk,1,2) height-t(xk,2,3) height-t(xk,2,3) c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH].^3);
        I(k) = sum(Is) + sum(parallel_axes);
        NA(k) = centroid;
    end
    
    
    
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

function Q = get_Q(x,y) % please input this from the bottom
    c = get_constants();
    [~, NA] = get_moment_of_inertia(x);
    
    if y <= c.STANDARD_WIDTH
        % we are in the bottom
        Q = (100 * y) .* abs(NA - y / 2);
    elseif h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y <= t(x,1,2)
        % we are in the top
        H = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT);
        Q = (100 * (H - y)) .* abs(H - NA - (H - y) / 2);
    elseif y > c.STANDARD_WIDTH && y <= 2*c.STANDARD_WIDTH
        % we are in the bottom with glue tabs
        Q = (100 * c.STANDARD_WIDTH) * abs(NA - c.STANDARD_WIDTH / 2) + 2 .* ((y - c.STANDARD_WIDTH) .* (c.GLUE_TAB_breadth + c.STANDARD_WIDTH)) .* abs(NA - (c.STANDARD_WIDTH + (y - c.STANDARD_WIDTH) / 2));
    elseif h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y > t(x,1,2) && (h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y <= c.STANDARD_WIDTH + t(x,1,2))
        % we are in the top with glue tabs
        H = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT);
        y_real = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y;
        Q = (100 * t(x,1,2)) .* abs(H - NA - t(x,1,2)/2) + 2 .* ((c.GLUE_TAB_breadth + c.STANDARD_WIDTH) * (y_real - t(x, 1, 2))) .* abs(H - NA - (y_real + t(x,1,2))/2);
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
    Qs = arrayfun(@get_Q,bridge_positions,y);
    stress = NaN(1,length(bridge_positions));
    for bpi = 1:length(bridge_positions)
        if y(bpi) < c.STANDARD_WIDTH || y(bpi) > h(bridge_positions(bpi),c.MIN_HEIGHT,c.MAX_HEIGHT) - c.STANDARD_WIDTH
            B = 100;
        else
            B = 2 * c.GLUE_TAB_breadth;
        end

        I = get_moment_of_inertia(bridge_positions(bpi));
        Q = get_Q(bridge_positions(bpi),y(bpi));
        
        stress(1,bpi) = (shear(bpi).*Q) ./ (I*B);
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

bridge_positions = 0:1259;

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

[I,NA] = get_moment_of_inertia(bridge_positions);

[bottom_bending_stress, top_bending_stress] = bending_stress(bridge_positions,BME(1,:),BME(1,:));
web_bend_buck_failure = standard_buckling(6,c.STANDARD_WIDTH,.5 * (h(bridge_positions,100,160) - t(bridge_positions,2,2)));

central_shear_stress = shear_stress(bridge_positions,.5*h(bridge_positions,100,160),SFE(1,:));
bottom_glue_shear_stress = shear_stress(bridge_positions,c.STANDARD_WIDTH*ones(1,length(bridge_positions)),SFE(1,:));
top_glue_shear_stress = shear_stress(bridge_positions,h(bridge_positions,c.MIN_HEIGHT,c.MAX_HEIGHT)-t(bridge_positions,1,2),SFE(1,:));

flange_bweb_buck_failure = standard_buckling(4,t(bridge_positions,1,2),c.WEB_DIST);
flange_tip_buck_failure = standard_buckling(0.425,t(bridge_positions,1,2),.5*(100-c.WEB_DIST));
web_shear_buck_failure = shear_buckling(5, c.STANDARD_WIDTH, h(bridge_positions,100,160)-t(bridge_positions,2,3), c.PANEL_LENGTH);
%[text] Graphs
figure(name='Envelopes') %[output:41ba2cd8]
    subplot(2,2,1) % SFE %[output:41ba2cd8]
        plot(bridge_positions,SFE(1,:),'r'); %[output:41ba2cd8]
        hold on %[output:41ba2cd8]
        plot(bridge_positions,SFE(2,:),'b'); %[output:41ba2cd8]
        yline(0,'Black') %[output:41ba2cd8]
        title('Shear Force') %[output:41ba2cd8]
    subplot(2,2,2) % BME %[output:41ba2cd8]
        plot(bridge_positions,BME(1,:),'r'); %[output:41ba2cd8]
        hold on %[output:41ba2cd8]
        plot(bridge_positions,BME(2,:),'b'); %[output:41ba2cd8]
        yline(0,'Black') %[output:41ba2cd8]
        title('Bending Moment') %[output:41ba2cd8]
figure(name='Safety Factors') %[output:973541b3]
    grid on %[output:973541b3]
    subplot(3,3,1) % Top bending stress %[output:973541b3]
        plot(bridge_positions,top_bending_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        yline(compressive_failure,'r') %[output:973541b3]
        title('Compressive Failure') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
        hold off %[output:973541b3]
    subplot(3,3,2) % Bottom bending stress %[output:973541b3]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        yline(tensile_failure,'r') %[output:973541b3]
        title('Tensile Failure') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
        hold off %[output:973541b3]
    subplot(3,3,3) % Web buckling by moment %[output:973541b3]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        plot(bridge_positions,web_bend_buck_failure,'r'); %[output:973541b3]
        title('Buckling #3') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
        hold off %[output:973541b3]
    subplot(3,3,4)  %[output:973541b3]
        plot(bridge_positions,central_shear_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        yline(shear_failure,'r') %[output:973541b3]
        title('Shear Failure') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
        hold off %[output:973541b3]
    subplot(3,3,5)  %[output:973541b3]
        plot(bridge_positions,bottom_glue_shear_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        yline(glue_shear_failure,'r') %[output:973541b3]
        title('Bottom Glue Shear Failure') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
    subplot(3,3,6)  %[output:973541b3]
        plot(bridge_positions,top_glue_shear_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        yline(glue_shear_failure,'r') %[output:973541b3]
        title('Top Glue Shear Failure') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
    subplot(3,3,7)  %[output:973541b3]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        plot(bridge_positions,flange_bweb_buck_failure,'r'); %[output:973541b3]
        title('Buckling #1') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
    subplot(3,3,8)  %[output:973541b3]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        plot(bridge_positions,flange_tip_buck_failure,'r'); %[output:973541b3]
        title('Buckling #2') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]
    subplot(3,3,9)  %[output:973541b3]
        plot(bridge_positions,central_shear_stress,'b'); %[output:973541b3]
        hold on %[output:973541b3]
        plot(bridge_positions,web_shear_buck_failure,'r') %[output:973541b3]
        title('Buckling #4') %[output:973541b3]
        legend('Base Case','Failure') %[output:973541b3]

%[text] 

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":31.2}
%---
%[output:767876c5]
%   data: {"dataType":"textualVariable","outputData":{"header":"struct with fields:","name":"c","value":"              LENGTH: 1260\n           TRAIN_DIM: [52 176 164 176 164 176 52]\n        TRAIN_LOAD_1: [0.1667 0.1667 0.1667 0.1667 0.1667 0.1667]\n      TRAIN_LOAD_2_0: [0.1500 0.1500 0.1500 0.1500 0.2000 0.2000]\n      TRAIN_LOAD_2_1: [0.1570 0.1570 0.1430 0.1430 0.2000 0.2000]\n      STANDARD_WIDTH: 1.2700\n          MIN_HEIGHT: 100\n          MAX_HEIGHT: 160\n         LOAD_FACTOR: 400\n           LOAD_TYPE: 2\n    GLUE_TAB_breadth: 4.5000\n                   E: 4000\n                  mu: 0.2000\n        PANEL_LENGTH: 220\n            WEB_DIST: 80\n"}}
%---
%[output:41ba2cd8]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQ4AAACiCAYAAACwGCOEAAAQAElEQVR4Aeyda6wVVZbHN29pFBERWx0REl+djtqoaLDtgJ3gJEroGB9ETEcTX4k2iRrjGGNHzPCBMaY12hpfH8SMMhjQSODDaNIj2j1EQGw+tLHVRNSgoIhXfCDy6vOre9dhn32rzql7b9WpqnP+hHX2s9Ze+792\/WvvXY87fOLEiQclwkBjQGNgIGNguNM\/ISAEhMAAERBxDBAwVRcCQsA5EYdGgRDIGIFuUCfi6AYvq49CIGMERBwZAyp1QqAbEBBxdIOX1UchkDECIo6MAZW65giotDMQEHF0hh\/VCyHQVgREHG2FW40Jgc5AoBTEsWTJErdu3boGWblypZs2bVodZeLkUW\/p0qX1\/DJGsA87k2Tt2rXuqquuKo3pPrZJNoM99Yow2sbHa6+95s4\/\/\/xoXGAPtoJ1O20CA2ub9uN8iW\/Jpxwxu9tpZx5tWd\/xR6HEYYbMmjWrXz+PP\/5499RTT0UDpV9hh2aUuVud4A9IBskS59GjR7uzzz67QSVp8hsyK56AsDkfGQd0pVDimDt3rjNDMCaUww8\/3N1yyy1httIFIYA\/zjvvvIJad27cuHHu9NNPdx999JG7\/PLL3cyZM921117ruAJyZUe40nPFD41cuHChO\/XUU8PsTNLHHXdcg54w3VDYIYlCieOEE06IYPzpp5\/cQw89FA0EBsOCBQvcZ599FpVBLLBdlPB+GAgMFBMGj1ccRbm6WDlhXB10M5Wk3IQ0+ZGS2o\/pYYr6yCOP1JdUcfpq1ev\/6QN9oU++MMN68cUX6\/Vs5mXtE9JmvUItQlvkY9v9999ft8GvR5w6JtiL7trh9f+cVJxcVgd9Z555Zr38\/fffr\/vBbMY3+IhK5jPi6KYN00WIXygzIU0+bV5\/\/fXOr0\/bPs4cE9pHv4866iiK6uK3i45zzjnHvfTSSw4budLfeuutbsWKFXWM3nzzTXfppZe6zZs3x+rAPrDz28bueuWEyHfffRe16Y9R+kMaW7Zs2RJ7pN8ObSNhe9hDPniBG\/iRRqyu1SEPHGjbbzBsJ6zj44gu9KLLBOzRR\/7DDz\/suHCQZvwWShwYgeBsHEsc8a8oc+bMcW+99RbZdeHKwQlZz6hF6AwdrEXra2DqkTahDgBZGqAXL15cB8TyAYh8yi2PkAExY8YMotGA2bRpUxQfyg\/OffbZZ\/vNvLA9dDTtYNvFF19MNJKNGzcm9hd7mV5aP8Dn9ttvd+AdHVz7Qd8dd9wRXc1ryZb\/t27dGtVBJ7ppI8ro+8EvNuD6sqKANm+44YaGftK2j3OcffjMJ7ZImffzs5\/9zL399tvu448\/rufSlk9wI0eOjHzMjIVKcbaDd4gNdZvJjh07HEI\/bCZGSBri+Oabb\/odDjZx7YDb0qX99+7AF9zokym74oorHGMDmy2PNu+6665oLJAXhyV1Hnjggdj9NXRhA8eagD32WtoPh\/uJdsdffvllB2vTLoYb0wEKziXfJAxfeOGF6Mp422231XWce+65UbWbb745GqA4j6slV07qUzh16tQ6cJdddlk0oPyZgdUDZAYBx\/iydu3aqF1A9WcNfh2L43T0Wb8sxKnUgfHnz58fncjgQF+wFZuxHRvilmr+rODRRx911l900h46CEmjg36C57x588hydjwDhb6PGjXKjR07Nirz\/WD22kCn7urVq6N62IVu326woZAZAO0R94XjaRPZs2dPVIQOcL7wwgvdlVdeGeWZTvpw8ODBKK\/ZT0jg+\/btc1999ZWjnU8\/\/TQ6dMSIEe7II4+M4uBBuyRoA7zAnnbJSyv4yI4xorKQvvb09DSo4iJBW2SaD0gbbmBvY4M6JpRTD1vJg0QQxgn56CJ\/\/PjxbvLkydG+YJKvOc6\/SHOcCfrRh176Rv4pp5zi8LmPD\/YUShzMJJ5++uno6o2RJjiVqREGArblW4hT6AxpdJAmznEMQDpLesuWLc5ObupTD+DYvKL87rvvjkiA9TJppoUMNuJxwiCB7OLKBpPH7GXSpEnRoatWrarPrLCZk5YCyMc\/CXHomjVrKIoE8rH+MoAgEgrWr18fESqDgX5ycoKPfzwzu9dff53qjhMrijT5oS7HYA92UZWrPT4gDjZgRDu0R54vdjw6\/KsxJ\/S9995bt8F00pcLLrggIjpfTxj3ZxuUff31127MmDHRSTRs2DCyIjn66KMdWHFykMF4YFwQpw\/4gPhAhBkf9dELLoSkP\/\/8c4IGYdwx\/sDo8ccfr5c9+eST9aW5XfyskLrgStp8Stwf22YDuk866SQH9vggydf4DlvRY+JjwfhDv5XFhYUSBwZhJFdvn9HIRwDixhtvjBiUtAlgMvgs7YcMDpiXPBicExDhBAIw8m3zipMOsgjLqRMnu3btcl988UVc0aDyjj322Gi2gYO3b9\/eoMOWBGDAYLBC6oYnipX5IScCyzxOPvLtSog+ZhD0GTGiHDZsGNWaCnWZumIPeqiM79CDQPYMWPKtPeIIdvt9fP75553NJrCTGQgzBepa34kjcSch+Uny448\/1osefPDBiEDJYBYCdiwvSIfjCPuwk7K0YsdwAbjkkkscITrCWRD6bNyF44ixjC3UAT\/GJXEkrEse0gwTwx4fxfmafHyIHhPaxw5LtwoLJw4z0AY6VwOE2QZlAAmDEs9aFi1aFC1p0AvjcmJAMKSzENNJf3yxkzmLNrLWwazFt9Xi5NMWy5ApU6YQHbLs3bs30sGghUiiRMV+NmzYEO1zcDIygySEmMgvfVeGYGBhxMFUib0MrlRc9X2WpT\/+VccYlPxWwlUFlqYeg90Gvh9yC4\/2ICXqQVIsVwbCuBw3VLGrFYON2Yevz\/rM1YurpF+WFKc\/9ItyQnC1DTfDE32sYX08rrnmGrdt2zYOSyVffvllfXkJdr4ui7M8aqWMvRXqYDc2EEes78QRu1ITH4q8++677p577qmroF1wsgx8gC8snSZkzEB81LW7P6TJJ88XmyUwI2YvwsqwAVtIJx1LWVpp5mv8wyyRmX5afXH1CiMOZhhckTGKJQRXekjEhKs\/ZQz0uGkfZXECaB988EFU5G+EslfCIEd\/uAHFuhTnIbNnz46ObccPVyWuTrTFZhZkShxbcTBxMAIr4nHCALX+giPPxlCPqx\/TZpZrkIetjzkx\/M0xyrjaH3PMMRwWPesARqGghwqQ8htvvFFfkzMDMbvBlePAmT5QP0kgimHDepdHXECot3\/\/foJo38mOR6e1HRXG\/ITTbqpgZ9yyMgkv+oAPOHagYnsMdlyYtnzGMeMZkmBz2fL9ze2kY61umrCZr\/EPFxTGehpdSXUKIw4MYoMIhiWeJGzSDJQd2UxCLyeJrfEISXMisiEWDiCIC+HkS7Il63xsWL58eXT1ZjCxR4BjfVtZTrVq199cg3B9HQxUNlMhHzYd0cWJSB2EOHn+vgDpJLENTnSi27ebtjmulc84SalnSxU2Stnjsj0O\/AQG2Gc6qZ8kbDr6ZRMmTHCQKfj6+Ra38UEa\/bQD9qTpE+FAxE5UjuF4ZpLEQ2Ec0xb54E4cYQZAHoSbxTK2la\/Nh7SZViBhyJj62FsocdBBNsYADIN8wQFMqVlW+Plp4qaXpYpfn7S\/JGE6TZ7VgWzuu++++tU03OG2elmGDKbrrruu3qbpxi7fVsuPCzlBqMsxfjn94d4+bZBPf8EUbEkjxJ977jn37bffkkwU6nGsDWx0xtmNL1v5DP8wy7HNURqlDzyfQhu0RR5Cn9BJPE5++OGHaIYyffr0ejF3VCCHekYQof2bbrqpAXPa4A5fveoAIv5JxQySmWTS4XE+oC4XLcqIZyHoCrEEV\/LMhwNpB\/9AOHZMocRhRtBJpua+wGoMTquD4Zwc1AkHJmnyKaeeHWP5lCGkrcxC8ihDILFXX3214XFm6lmdUD9lcTLQ+tiMbmwwQYev2zDCRga+X2ZxjrHjCePqginYUo4Qf+KJJ+p9Ji9OqMex1hZhnN3YSZkJgxR94fHoIo8y6lh9P58y+oROTuzvv\/\/evffeew2PnNNHrtqzZ8+u36F67LHH6re2wYo66EKPtRPa7pdZnbjQPw7bqOPn4UfS5KOTdmkfO8hDwj5Sx8eAOugm39eHDnSRj27qIRxLHniimzyEOHmUIcTJowzBTvRTRnvkmZAmn3LqkW\/tkF8K4sAoiRBohgAnCicNJ09YjzIGMxKeHGFd0uzrQDYIeyjkISx5WCYxU2P5QZ4kHgERRzwuyu1gBPwNSNvjgEQgHbrNPlgcQVEm6UWgJXHwwA+gmsDWvYce+mWzi53xZnVgdisnJH1Ig2KVQqDixjLlZq3Pmj\/sCksipulhvtKNCDQlDkiD6R8gE7LzzV0HnzwgDV5UYsfer8Ox1hQkwYs5poeNINJ2y83qKRQC7UKAtT4zDMasLyx72mVDldtJJI5p06ZFz\/UzOwBkOsn0jef5\/ecjeGGIMtvFtjp2fx89bFz5t+hgfNL+8wTokAgBIVANBBKJg51UdlRDBuYetT\/F46m+cE1oG0s8Ks4Tcjwp568rgYY0sxdmLKRN7tq926IKhUChCPy5dhcHwQhCjU2Q6JVE4ugt7v\/LzjO5PAbNbIIHgOxRWvJ94dFhe6oPwvHLiLODbeWkkTsmTnRf7dwZybaxY+sfY2HmUwkJvp1aNpvBuCgpGxbY89GsWdEY+\/Tkkx3ij70rJk1yvzvrrKiccOEZZ0Tj0q+DjrJIO\/06IOJgdsASJJxhZGnwR3\/5izu6Rh7In2oEcupppznksF\/8wn35y186fz2q+MwB48Egz9JfA9VVtM9e\/tWvonFkY6rnlVciDF\/ZvNkhjDvk57WZL3Lihx9G5YQIZSb++EQfclhtnBbVx3b6NjVxMLvgKUQGCo+KE+YtD9RmHOak6RMmuL+OGlVn\/Hd6ehzTx7xtkP7OQGDVrl3R2Ll6zx43b\/z46OLEmELo4R\/GjXMI8bTij08bp8vGjHGMTWYlhGl1Va1eKuKANPiuAXsVfHCFDdAiOuo7CgdN2b8\/GgzmJK1B2+8VZqH+rfh1fUs1\/65a+6061CJjgvFx4oEDdbI4VJp9jDEKGUEkf+u70HUigbQkjmakwQYqT9mxQRrnAt5UZS+EMl5ZdkQ8YZPVyr3sVFEcZFcOnLSsxvQX7t0rIkmFXnaVbI\/KbrXPnNm7fAo31bNrMZ0mI4yrazMMxgcnc7ojs6vFDIa2jUCY9WSnvVhNTYmjGWmY2WyMhndHuJtCOXdX7AWg8IUx0lnulcQRCYOGqw3SiawPxkWLXRAGewHI2n6Wr\/gb33PSFkEYYZ+MQJj1dMo4bEocixYtcq2WJ\/b8hn1fgKkr3zXggTCWNMxKeKuO14h5EAxQCadOnep4NZt0HgKRMGgYPAgzEgYUgvM6if3zwC+tTu6cZXkBSNtuWM9mGL+uzTrxN74P6xSdxiYbh0XbMtT2E4mDpzo5ubndyrcK1vWtXS3k5KdxyIF9D2YdlFGXgeRPVXngkFUzYQAADcRJREFUi6dF7b0AQv7uhT1Yhp68BSJhQCE48JMRIxqWNZBJ3jZ0mn5mpHwEiYsCvjdp5\/6GEUaZZhjN\/Mw4nHfEEdHYa1YvfVkxNROJg5M67pHcmX1rWMjATIY8eHPRyqrwrL9NH41IltX2SJiFMCNBRCTm3eTQHu7jQsHFAP\/bXkc7yAPSuLrAPYxkZJqXsOfBuGOMIc1rl7M0kTiyNJfZCe+m2KBi9kGaWU2W7QxFV3Ql6LtNh1MhEvRBIiY4mTU0+RIXffOCCwZPGLMkBRMuOOtqs1Oe92HZSl4egi8gDWaPeehvh05s\/3T48Oj2bTvay7KN3ImD6ezs2bMd76YwqDCe2QrpMr+rApFgKyRisqw2K\/FvAYtQQKi\/cDct7qng\/jUHnsMeBrhz0iED11CuI7gzWEXyyJ04bDrLuym+y0izL5LnVclvL4s4ZIKjjUgsbEYotMuUmlAyNASYYaz69tvoeYx0mqpRizHFGIIQq2Gxc7kTh93nT\/uuSlWA8+1sRijU858vYXCYMN1mX6Wqyx+Wmny\/gqUo\/TThTkurb29a3bQh5AtOkHXaY6pULxpDFdo0zZ04quS8rG1lMKCTKwoDPhSuMtzdYfkDiRih+CH5CASDLk4gwjIIS0+WnNx+t5kjJMKmOrfgbd8jC1v\/Y\/fujptphLjYpim+xudheZnSpSOO88+\/zfX0nNQnk6Ovb\/MF7k6UP+7b5649cMBdNGyYO7l2e3j0qFEuFPL\/vTZiFtbqgcGqH39007\/+2l2wc2cqoa4v\/\/b739e0ZfefO2jcVeE2\/LrapuiCBQscm9\/sY2XRiu1p\/NfYsVmoq4QOLjRl3\/coHXFcdNH\/uOHDH43Euf91+\/d\/6Pbu\/amlUO\/gwf+rHbfUjRz5n+6I2rSvU+SLCRPcxzWhP+8ddZR7pyb\/P3GiSyPUnXPYYc5k3wkn9J082QWQx8y+2\/SEWZEGsyvb07DZW3ZWl1tT2ckjd+KwR5Ht0WTfXXHvqixZss2NHz8vkgkTprsJNZk48WjXSsaMWeZGjPikRjRTaiRzodu586t+0tPzTm0m8477\/vs\/+2Z0fJyTzmTbkiWV6C+kcXXfMxqVMDgHI33yYOaVQxODVpk7cbTrXZWxYx9w48b9ISIciCeOaCAhCGb\/\/ikRgfjk0q2kMuiRk+OBbIJCGtNrs6wcm6mEasgDHMCkTAbnThxskLFRxmPJbJzRecKpOb+rQjtxAsFALJCITy6kjVR8QiEOqcTpUl72CLAxyNWVkyV77dXVyJ4H2JSlB7kTBx1lzcuGGRtntoHW7ndVsKOVGKlMnNi4NIJQOBYCgUhMSO\/efRdFkowQ4A1SkUZ\/MJl5\/Lq2mV4W8mhJHLxzwMlu4v9pBOset+L8j7nE1bG6VQwhFOxmVuLPUiCUvXsb91Mgk27bQwGbLOSdnh73u\/Hjs1DVkTq4nQ95sP9TdAebEgekMbO2W27vmOjvqjS6C0Jh2ROSCXsoNishhEw0M2nELkwZaXwyvOmQDA\/rujTkwTMtLOeK7Hyil3jHhFemmWnwoA9G8has\/q4KSCRLEpn4MxOIRLOSQxhCGrytLNI4hEmzGOTBbepmdfIuSyQONjV569H\/rgbGbN++3XEblTjCZwN5AAhSIY3w5S9CvgTWSe+q0KfBSEgmLHH8WQlEsmvXqsGorvwxPCW7bMwYx1OTle9MGzvwt5EjXZH7HYnEkYRB3n9XJandTsoPiYS9E\/rHsgaBSKq0tOEu2bp165wJafrTSow0eMakVV2VNyJgm6VF7XcMiDjYBOU7C+EMo7FLSg0GAX+vhBlJuLQpK5FAEnxbxfbBuHtGmhfgmuHA8oSrJkuUZvVUlowASxb2O5Jr5FeSmjjY82j331XJr9vl1hzOSOKIpAw9YEzMHsK3VrhqlqEfJbBh0CZAHpDwoBUM8sBUxMEAKcPfVRlkHyt\/WByRsJyxZU1R+yOD3b9ioOtZjeyG5ZQDB9r+x8ki4uC2q61PCVeuXOkgC7pGmEQabKAW9XdVsK1bBSJhX4TbwISjRv21\/l4OhNKuOzaD+daK7Wt0q+\/y6Dezjqv37HFj16\/PQ32szog4uHMyc2bvH9Ih5G4KpNCMNExbWf6uitnTjSFEAokgLGvCOzZl2R\/hlX5uuWozNPtRyn7Rz+++O3vFCRoj4kgoc0X9XRVmPZJDdykGgsXf\/36Z+8c\/jnH\/\/Of7kdxyyzh3xhkL6zOS3\/52WpK7c88\/bf0ed92sWe6ss85qkNGjz3NImE969OjzBlyGLoTjQyEfCfNJk48QD4V8JMwnTT5CPBTykbT51KM+QjwU8pEw\/4+\/+Y27aeviti1ZEomDXXFeRGv331VhxiM5NPsbKhYvvHCq+\/DDE+ufJdi580+5E0RSA9tGPuY2b97cT3bsuNchWZWhC8lKH3rQhxAPhXwkzCdNPkLcF\/IQP8\/i5COW9kPyET\/P4v898hTXrrtUicTB06J8Ai5p4PLimg0QHv6aM2eOs7p82MXKLKS+lROStjKF7UOAZU1WrQ30Wyvcco5rm3wkqzJ0IVnpQw\/6EOKhkI+E+aTJR4j7Qh7i51mcfMTSfkg+4udZPCnfyrMME4kjy0akqzMRaNe3VjoTvWr3SsRRbf8Vaj0b6GX61kqhYHRZ46UgDu7ecAvYNgGJk9epvqBv9JGnLsM+kmc4EJLOq06odzBplpw8LZr0rRXrK31B6Dd5g2mrCsfQN\/qYp9\/QDZYmpNuNTeHEAdA8J8LzIOx9MAABgTs6hJ0o9I0\/RhX2jQHA49rNHt\/Oqk7Y9lDSkAe+MyGNPvkWFHolK7+l0dPbYr6\/hRPH3Llz3aRJk9yaNWuinjL9Xb58uePE4s5OlNkhP7zrwweP+Ixi2CVOslaPb2dVJ2w7r7R824tsVn5Lo6e3xfx\/CyeOuL\/6tWHDBrdr1y5nb+IOEoZSHQZpLF68OOrXM8880\/BpAgydPHmyGz9+vNu4cSPJupCGRDk+qzp15TlH5NtegLPyWxo9vS3m\/1s4cfA9D5YpzDTC7lIW5lU1bbeseSqXP6wU9iPN49tZ1QnbziuN\/+Rb57LyWxo9efky1Fs4cYQGKS0EhED5ERBxlN9HslAIlAYBM0TEYUgoFAJCIDUChRMHb9fyPgw7xqHVlIV5nZpO8\/h2VnXahSH+k2+dy8pvafS0y7eFE8fWrVuj27EzZsyo95k4dxg2bdpUz+v0SJrHt7Oq0y4s5dtepLPyWxo9vS3m\/1s4caxevdrt2LHDzZ8\/P\/p4EDMP4nzXlBft8oegHC1wV6nV49tZ1WlXj7vNt0m4ZuW3NHqSbMg6v3DiAIw777wz6hePLiMkeLqSsJuEJy7pP0\/P8jgx4YoVK5xPoFnVaQeu8u0hlLPyWxo9h1rNL1Y4cdA1BhjPN9gjy8TJo6wTBSLgkwUMgrB\/5BkOhKTzqhPqzSONH\/EnfUGIk5dHW2XQ2S2+LQVxlMHhskEICIH0CIg40mOlmkNAQId2FgIijs7yp3ojBNqCgIijLTCrESHQWQiIODrLn+qNEGgLAiKOtsDcvBGVCoGqISDiqJrHZK8QKAECIo4SOEEmCIGqISDiqJrHZK8QKAECpSeOEmAkE4SAEAgQEHEEgCgpBIRAawREHK0xUg0hIAQCBEQcASBKCoGORyCDDoo4MgBRKoRAtyEg4ug2j6u\/QiADBEQcGYAoFUKg2xAQcXSbx9Xf5gioNBUCIo5UMKmSEBACPgIiDh8NxYWAEEiFgIgjFUyqJASEgI+AiMNHQ\/HmCKhUCPQhIOLoA0KBEBAC6REQcaTHSjWFgBDoQ0DE0QeEAiEgBNIjIOJIj1XzmioVAl2EgIiji5ytrgqBrBAQcWSFpPQIgS5CQMTRRc5WV4VAVgi0hziyslZ6hIAQKAUCIo5SuEFGCIFqISDiqJa\/ZK0QKAUCIo5SuEFGCIGBIlBsfRFHsfirdSFQSQREHJV0m4wWAsUiIOIoFn+1LgQqiYCIo5Juk9HNEVBp3giIOPJGWPqFQAciIOLoQKeqS0IgbwREHHkjLP1CoAMREHF0oFObd0mlQmDoCIg4ho6hNAiBrkNAxNF1LleHhcDQERBxDB1DaRACXYeAiKPB5UoIASGQBgERRxqUVEcICIEGBEQcDXAoIQSEQBoERBxpUFIdISAEGhAYAHE0HKeEEBACXYyAiKOLna+uC4HBIiDiGCxyOk4IdDECIo4udr66XjgClTVAxFFZ18lwIVAcAiKO4rBXy0KgsgiIOCrrOhkuBIpDQMRRHPZquTkCKi0xAiKOEjtHpgmBsiIg4iirZ2SXECgxAiKOEjtHpgmBsiIg4iirZ5rbpVIhUCgCIo5C4VfjQqCaCIg4quk3WS0ECkVAxFEo\/GpcCFQTgU4kjmp6QlYLgQohIOKokLNkqhAoCwIijrJ4QnYIgQohIOKokLNkqhAoCoGwXRFHiIjSQkAItERAxNESIlUQAkIgREDEESKitBAQAi0REHG0hEgVhEBzBLqxVMTRjV5Xn4XAEBEQcQwRQB0uBLoRARFHN3pdfRYCQ0RAxDFEAHV4cwRU2pkIiDg606\/qlRDIFQERR67wSrkQ6EwERByd6Vf1SgjkioCII1d4mytXqRCoKgIijqp6TnYLgQIREHEUCL6aFgJVRUDEUVXPyW4hUCACpSWOAjFR00JACLRAQMTRAiAVCwEh0B8BEUd\/TJQjBIRACwT+BQAA\/\/8gMwFLAAAABklEQVQDAHRyUYRMP8u3AAAAAElFTkSuQmCC","height":108,"width":180}}
%---
%[output:973541b3]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQ4AAACiCAYAAACwGCOEAAAQAElEQVR4AezdDZRlRXUo4DoNwziMIAygEBAGQV3Ehy5EjIDgaCKJaECNBpFoiAEhKE8SkUfeYi0ma5nETDDJipHwoy5wgSRK9EkAV4wREHSiIApqiELkxz9QGP7kf2De+c70vlSfOff27e7bfft2n1mzu6p27dq1a1fVrl116pw79rrXvW7DN7\/5zQ3f\/\/73N5xzzjkViAN4+UAcDvzrv\/7rhhUrVlSgDJz8008\/fcN3vvOdihdcTodeGv6KK67YcMEFF3To8JC\/7777bpCHJgBPeQFNNOo8\/vjjK3mCri4zfmSEDxpllJWnnno66IRkREc+MsAJpeH\/+7\/\/e8NNN91UtUk75ecAhy4ALVzQqF8eeT7wgQ9M0APe8gKuv\/76DV\/72tequgIXIT54\/s3f\/E1HnmuuuabSzb\/92791cF\/84hcrHNpoW\/AQfve7363466doI9noSBn15HJ94xvf2EAf8rpBUz1wQa981HX11Vd3xtJ1111XyRL6Uob+yPm9731vQ8j0n\/\/5nxWdPO3HVxlptBGK42EsfOtb36rKwAE02qYsvtoMH7hcxhhPOU593crW+aHFG6hHvrIBOV806NGglQ6Zgl6oTeSS3wvwogM06JVTHk84dagLrgnGUvbvVa96VQKBeuYzn5k++MEPpjVr1iTxwL\/gBS9IH\/rQhyJZhfLf\/va3py222KJK+4PuX\/7lX9Luu+8u2YFf+ZVfSfvtt1\/y7\/HHH0\/lREi\/9mu\/lsqGJHnwAXhGXficccYZm9Co8z3veU\/63d\/93aoYXuQmU4UY\/yMNL38cNSG49tpr0913313hXvayl1WhP+p9\/vOfL5puvvnmdOutt3aVF1HeBmXpgC7kBYyNjaXddtstkp1QW4455pgJbSyKopO\/YcOGtGzZsrTddtulpn8vfOELm9BdceR7+ctfvkn+kiVLKpx+ivbQDR3pD\/1SEYz\/edaznlX1XzfdKpOPrfFiCU5epKcaPvHEE+n222\/vqxidIzTm6NFY2nLLLaE6gEbbmmSiK2XoA49zzz03ff3rX++UnUpEHfmY0O\/1MVyfD+j\/+I\/\/eMIcm0qdddpTTz017b\/\/\/um1r31t1Q7tW7VqVUUWfV0lGv5MMByU8bd\/+7cVsx\/84AcVucmGiYaedNJJ6Ze\/\/GWF32mnnaow\/\/PTn\/40oSPMVVddVWVR8hve8IYqnv+Rj87A+fSnP51OOOGEyjjhrx55aJQpLW81UQ3i7bffHip96lOfquREqwzFv\/71r6\/yTARy5+3RLmn4N73pTRVd\/Q+DwDDAkzsmAfmllWfk5NflPeqoo9Jjjz0mKxmMUfa4446rjICyZKCfBx98sKJbunRpWrt2bQVHHnlkhfPn\/vvvr\/QY7YcD2qx+g1u6XB0rHXz2s59NJgLc8573PEHfQD6GSIH169cnMparvmQFgdMfv\/M7v1MZfHGZP\/7xjwUdoNu\/+7u\/q9qjXeeff36VRxf6UEIblKcH4wWOUTZoxZtgq622qtAmDr7GTOhAf\/U7eZ966qmqfUcffXTCa\/PNN6\/4PvLII8k4ijEP+YpXvCLVDfvq1as7ffnRj340GbdopwPGrDrp4qrxuWIMv\/SlL63YGaP0KRE6Q68cXDegC4Yg9BvjLsoqL\/77v\/\/7E1hYdM8777yqfWg4C+bDBKIsMcFw3HbbbR1llO5hh+zKK6+sVllCRWdrVN7ZBPznf\/7nik7Bs88+OwVtvnrLI9jnPvc50QoMLBNTonSbKusnjgatuhgDuIC3vOUtlYdBJorSAXVl6Ihjjz22Mjo62YBDx9IGn3poYmpLXmfIz4BacbvJ+\/DDD1fsDGry0o9JAZnr1kA1iOEjFA8wGXQaOU1k8sj77d\/+7RQTUNrg1+FWXCsv3Be+8AVBX5DLp0DIQqdPPvkkVCIr3VWJ8o+BTa\/65ZZbbikxk\/\/HL\/roIx\/5SDrxxBMrwx99PjmHZgrGstyyNWc2YKN9FqBnP\/vZFQUe5TarGnPGvPYCRj03HCYifSt08cUXd+aJdB36STeN8yiX94s5dOmll1ZZ9HjJJZdU8cn+aN\/WW2+djB3jQ1v02wMPPJB+\/vOfb1L8Oc95TseTMfYZrk2IMsQEw\/Gzn\/0sy9oYVfFdd921MdHjLzoCBomBb3BJE4QyxEFd+GiUPJPbqgKsXsrC77zzzlVnmYDSlMBtQxcrGzygaAoXVx4fdE3uJ5ocTJKog8HIjURM6CZ5L7zwwrTtttt2WJE3Og\/SoCOD1QOecYGPUDwg9EZn73rXuyZ0aNAIN9tss0QHILYW8P0COQyuoA+dMlh4wxfF09sk6fA06XXVqlVQfQFjof3AJOyr0CRERVEk2zrGcxLSKpuRqCLln6J4ul0x5sjF+wIlSbL9EtbBuKjjppr+yU9+0lcRY8FcCmJz0VyLdLfQwqWPzAMGJwxDnV+UZ9AtqsYnHJ3oM\/EmmGA4mgjmG45XoYMpJGSLSRmGgaK51Vwyigo6yjBweykErZVHaEU89NBDqy2UzuKNwA8SuMc67KKLLqrYqqc8sKviq0vXOB+8l19+ebVSyzQJYssjXRQbJ8JBBx0kOTSgb3rXJn1FEBObhygODM56H8J3g2hn6Cpcezqw3Ygtarfyg8Lfe++9FSvjbbIxVBEO4Y+F7t\/\/\/d+rra7qyWrM03eeri+28kC+6PYykAMzHFYrK7HKgdWSxRM3mExm8SbgqZgw8gwKg64OVkH5AC+GIWgMKHhuPMWJA5Y2XGSKC2NjpSQfmibgupKZ\/NxaNLwQ3oh4k7zOOO68807ZiTzk5RLyriDhyJvLAReTC00O5FM\/XLjYzj6kQVEUqTwZr844bGdMIngrS64DuG6Qy4dGH+Bl4ms\/HJdaGBBeqXxbWPgop330Te\/wAWQyPpTB2+oWecMKQ1\/CGHPari0Mm7bQb8inrxxe9juGotxMQ2PAWAg+octIzyRkPBgVh\/d5Hf3wHKjhOOKIIzpPUBy6WbEJESu4eBMYaNEh+eRn1TVMx1q1Ig0nHrxiMBucjBfPA02UQ8fYGLji3HNuungT5PLE9iNvQ56fyxuHeM41yKtO2xt1rFy5sjqTEV++fLmgOqDL21EhG\/4UxUZvgvfhnCNI9tlnn4imMC62GHTQycgiv\/jFLzopOiBfnMvIiG3TwQcfXHlZcPXDVl6XyWVA77nnnkhSURTJlorODcYK2fBHGS60rDhwFp8MQq+xevIclSmKjXrR\/4wl\/vDaEXJvs802SRo+wDkVoyktj0zKx\/kN414+Dk65fvU\/fTnH035jWxvwGDSoJ8ZNXg8ZDzvssJ7VGZvvfve7q\/NFcjKGjLWxD8QZRQsWvWGW16FN0vDaLGyCgRkOzFXIWhtA0bkMAvdHfi+47LLLqoMcnR9nEjpQmVjt8cEPTp56QNQVdHGoypDY\/6MBBp6yVlEKFu8GudIonBeS09bldcYRBkGHhXdSl4V+GAC80GmTeB3ywVMUGydIbJvCSOy1117VEwxtZDDw4OFE3dI5xGSBYxDpJCY\/HLcfrze\/+c2SlTEKL6pClH\/wpucymnbZZRdBcr6iTdpDLxUy+0N3dAgV\/SaUHgTof2OG\/MEvdNO0QNAtAxAHwM40lMdHefr1xCi2jHABefsn81yjzHTCGDfK0pW+IqM0PQu7AS\/Z08c4zLeQmAvGRj4G8gcYUYcQX\/Os29iUPzDDYWCwbkKMAffOlkJHSfcCHeIxGYFzOl4D6wiHD35w0jnABR2jwGVWf04jbuLaRoj3AkoLWYR45vTd5EVjKyMEynWTxQTUJnRNQM68oz05ce5hMhvc9TJwvZ6qMG4PPfTQhGJ0RHcTkGUCL6tx7pGU6Oo\/PdNjlRj\/41H0KaecUh1gj6M6AR2485APeHUGD4PcYO8U6DNCRlsN5PrIE4dIwwFyoRPPQf+9\/\/3vT03t423kj8fzcuKMo7ZYKK3QcIMGOgvPIXjTGT1GulsY2xlz0fgKT4oXIx3lxM0nYyBwQvXAy5dugjECGtjcFwM1iOxD4VhhSg68QQPfxNiECV5o0EY5oTR8U1n5BJWHJiCXCQ2Ai\/wI4eTlEPUFjVC7gka7tK+Ol5\/Lgg9cHXKaAw44IB144IHVmUMTPZx6YrLgxQOyrRInl3zy6HgrDLBiKhN5X\/ziFxMdRV3wAXD44Oeim7S8cG\/Je8ghh1QywgNy0Z14DlFWHn51UI82Rxmrr7FUp4t0rmtl8MVDXJvlk0\/b4A4\/\/PDqcph4NyBjyKAcXUY6ypALnbQtmHpCJvL++q\/\/+gR9oCMbGrRkgyMrHKjjc7nps4mmGw6eHDFvom74nC8Z8jz53YCs6EMW5aSFTWXQyQ\/oRpeXHZjHkTNt480acO7h6UIYAh6azjLglQDOPNBEHlppZeW3sDg04KzIwgGMiWh1eA+8CVvAwM912BqOOdS4x4b2nbZBqrVyGRgOU3fffffqYNkKaQsjD43VQ1pZ6RYWhwbyMzbnDsYJ4AHRgK0ZT0V8GNAajjnUOpeQS80FjWrjQpW0bYmnHfmggZe2n3aqLt3CwteABYPX6Syl3lpnEMZSHT+X6RkbDvsh7rY92jAt4FwqbVB12X6sLB\/Tug\/BmDj9xtvtQGEOTsUjP8e38YWrAV4nD8P8ysGcG3arZ2w4JmuAVdJNNm5WDvm+fjIe8hcShE48+sy3LgupjW1bFrYGZt1wxCrJ7ZpvVnNYXcsz46HRh0dkXp9mTIYlT1tvq4GpamDWDYdHi4TyqFbYC+54yUvSQoRebXbRR\/5kbyOiqcNC1JU21ds5qHR4vHcuW5a+d8op1eW5wI1iqB3kHpR+psJn1g2Ht0T7PQH+yVlnpV1vuGHBQb+dG8Y1jG3ekQ7JIj\/wi11foYephLy8i+++O11x+umb3N+QNyrwixe9KH3jrruqNvQ7vjbR0wwQs2o4PGL0qNFFJ40LWIznG3ThZSLP5\/P+spVz8Ok1a7dEXQuuv5Uo3a\/xzXkvpHjoL7\/TEO2Di7EllI68pvC9y5enI8c\/utSUPwq4A9evT4dtvfXQRJ1VwxGPFw16z6L333\/\/6gtMwsVmPDw18fSEEfXxGQNc6I3LOCDtRrPHHnsk15yHNkrmQcWu2nskXReFkXBBLs7Q2gtzdQ3NTnpWDUccAuZ3FzxiMmnyt0pnp2nzj6ttm0\/xFcXGl9aKokhezHILkNEIies0GzZsiKxFFzo09lSOwa03nhcy3QtzX9188\/QPtfd26vzna\/qURx5J5B+mfLNqOLo1jFvOPeemd6NZaHiD3Lbtq1\/9arUv5XWBf\/qnf0rucrjTgcZE+OEPfziBRnox3hxlNLxzY\/v2sY99rHp7Oh8X4dG6IJfjpXknyuf4PM7NP7LXdiUnnmfx\/1MajmvGPyY9LNGGYjiG1dhh1suj4HnVL++47OXgk2wzmQjKLzTIPdb4Cljexlh46DDHiy\/khemOsbG0pnwypJ3Dglk1HFZR12PtQ\/MGctnt631QJccv57s2YgAAEABJREFUxriXlrTbE5PFOhG0fxhw0dKlI7ddueSBB9KPSsMxDH3ldY6tHf88\/2yEbkay\/A5Gc\/6u0XIlHWTleILl6YUS79UuuoiPF9GXuDBvO\/3RYx3fi29eftTiTe3Sdjqgi2gP3Ez0te+NNyYQ\/OZzSCdg2E9TyADG9i+fdPQLCvRL29LtT10TzioWjE6mMGbaNu8\/4zFQDaTxP7Yp49GhBrO6VRlqy9rKWw0sMA3cs27d0M82QqWt4QhNtGGrgXmuAd7GReW5zHwQszUc86EXWhlaDUyigfnkbRC1NRy0MEhoebUamAUNuPA1X7wNzWs0HC4iea9ibe2JiwItbKqBVl+b6qQXppu+jLf6o\/tefGYjz6UxN1XJEjBsmbTThTXhfIFGwxHCeVyan4oHvg2bNdDqq1kv3bB1fUl778T9n25lZhPPQPjtEj+zEOPeOzBkWmzvVk2m556GY7LCbX6rgUFqwFe7vbeT8\/Q2caz8QunIr3sHeR6ayfLRBKD1MxKMl+99Bt67VRdffHHK361q8phyw8LwufhIXpDn4ctAwQdIw48SzK3hGCXNtLLOuQb8FKMbxSaryhkCF7xc+uIBmNRedjPRTF4\/AOVX+eShQRuTlCHwnkt4D\/V8\/HNQtzTjJcyBIfHFNlfg1XvGGWckBk69gJEQMhjqPfbYYxNjA+cnFxkdMuMpZKDg5fNopJWVPyrQ03BQdlhF4ag0alhytvqamubr+pI2+U1OnHzJ2\/s93vORNqlNWPE6oEEb7wL5oprPOZj0aOX72ce99947mdxwOXgNwst0vomS4+txfNRDtsi7\/vrrN3kBL\/IYG0aHHNrlJUbGDB4NI8n4jdpLjD0NBwvPKgZoaB3WrbsnLSaotz9Pt\/radCzk+qnH6\/qy+vo5yPrPKvIiLFzOHxgWfExg3zdxZV+ew3wTUx7wsxO8E3kBrqi7ti5\/EMAjwjvnyyAwBIygPDRRV7zEGHnygTYEzaiEPQ1HP41YsWK7tJigH530ollMutLWXrqo51l9\/fiUL57JC4PB1efag9zjsIpb1MLgMET5RPWbqPJzsPqb3Pjn4FMPftPG5M7xTXF1mPCMGCOg\/njDGT2vR53kCeOlLfIAvPwccg8GTf8wHMoZG47hiN3WupA18LOf\/az6VTvfLzHJuk320AGDY9VG6+VJWxE8TOzcCwn6ptA2CD7OOsQDnD94RCvEm1fEWNiy8HyCrh6GYXMGoi1LlixJtkO2RXXaUUu3hmPUemwBy2timvjODKKZMckYAIehjIE8aduTfCXnqTjX4FH4ejwP4rjjjkNeAVpllK0Q2R9lnD3wIBxgRhaZfN4RXwYK3nYnPijNkDgMhZMnzcgED3UxGn4G45prrkm2VzwNfNHLJxPZpEcFehoOSuSSBYxKo4YlZ6uvqWm+ri9nBSavCWold5hpkhl\/vAnfbzGBGYh6PhpGxbdJScEQnHvuudWbqfKACXzyyScnZdHUgYfAk3BvAz0gkycksZXAl4wh+5o1a5K0rYpvq9TzyW17ZfuiPnUEX6F8RiXy0YwCNBoOiuWG6bQcRqFBw5Cx1dfUtN5NX8aaiRXcGBBbEHhgVTYuYxLX8+Xh\/XT5T6e8fD0\/6PKwzlO9uUxopeEB\/tK2UzH5peUFhLzKAnSRJ5SGHyVoNByj1IBW1lYDrQbmXgOt4Zh7nbc1thqYsgZcebjvvm+lRx45ZcplZ6NAazhmQ6stz1YDA9aAR9tLl16UnnjildW9KUZkwFVMiV3fhsP+EmcHOgFOg50KwwfEM+6mvDpN8KmHTqWdTgf9VEMyqT9kjvJ44u3EO+Ss1x1pj9Di5DvK9wrRKqM8\/kHbhIu8PMzL4xFQb4My+MvHWzm4bhC06CfC2pSn6YveuvHJ8U086ZV+m+i6ydnEh0zwOR9ykU+efsvzBhFXH969wAFoPZ9MZMtlIB+6r3zlK8kPbknLR4deXuDgpwLLlq1JW299WHVvaptt9pmRASEDWbpBtz4LeSc1HNFgh0BRKEKPzs4555zGK7xBM53Q6bjT6skmRRNvg5dMZMvz8cIT7xw\/H+I60el9PNLLZaL3pkmZ08xlnKyeKNTrpFf6ped6Xj0dY6qJD1p4kwyd9DDBj2E99dRTaYcddthEDGPMWDPmNskcMKJpgn\/\/+z9IL3vZ9umFL3zBgGubnN2khsP1XwrqxsqAOeGEE7plTxtvEnm8NW0Gc1wwP413qt5v9TwKtwt70c+WjnvV2ZTHKPjxqKY8OH12xBFHpMkm\/OrVq1OvMYWX\/OOyOxhww4KxHj9H0K1vfvGLX6Sjjjoq1Z+oTLcNnr40wS23PDctW\/ZX02U77XKNhkPHs\/is3Nve9rYJzEN4q4Jn6jJ1cpPVfc1rXpO4PPgAqxX6AOXrv4l6zz33pIcffrgi8b6BCN5WXa6fX0LDKyB4CuXn7zNYrdF95jOfSfmKTnbP9PEmg7Tn6dLdAA+8ABmAOPiP\/\/iP9KUvfWmC6w\/fxIuc8uj3j\/7oj6p7BkFndXMfwF0C16ufeOKJyEp77rlnxZ8+w9Bsttlmqe5mn3322Z0y+nHVqlVVOtqpPIR6hDm4bEUu8gWQN2hcevKTldLK05lQOsCtyv322y+SnXCrrbZKeOujkL+T2SXyyle+Mh1++OGb5JIp5BPiqV10YaxcffXVla700Z\/92Z9VcXRXXnllJy7NaOfMtYXuY4wLbTnQ5Hnq0lc8EXnak+sdjodCP2RTlzicvAD1Rz4aQEennXZaR05tQq8t8uuAhy2MXwSUhy7nKV\/5bhDjQltzMHcshlGurvNGwxHEGqsTIp2Hnpd7Lq4yz7BdfMnzGZNjjjkmWYUCT8F5Q7bddtt06KGHRnYVbrfddqUFXVbFXRs2ELwezbIXRZHq1h9PRmXLLbdM0\/33l3\/5l4nxeLp8quRmbMhLabvssksnmwwgEOoGkc5DkztP5\/Ff\/dVfreqB+9GPfpSKohDtwGOPPZZicEZ9XjuPXy7DOyZyFHrRi16UeAZpkn95vyDVX3\/913+9iScQ+tUP6AKUpzNh4ITkc1FLPACNsaCOoni6jY8++mild2PIWAt6oXZr85\/8yZ+k3\/zN34SqwI9WkalKZH\/Usc8++2SYVI2VQw45JMUkX7p06YR8k0PfTkB2SeDvDVbjQbmiKCr+afzfi1\/84iRvPJlcLxcvikJQAZx2VYnyj\/4viqfzS1Slf\/NJHMTiSRfSOWiXhVbfPPe5z62y0BXF0zwtBlXGDP7QUV3nPQ2HulzddfNNHLBqwGQlMFw3YJkNCgOMZUNnpY8OXLZs2SaTBU1RFGn9+vVJ3V6PXr58eXmavHH1JcsVV1yBrIInn3wyMSqseVFsVJiyMqP+t771rclKYtWAN0jd1hPXMQajeN6p9957L1Sy6j3vec+r6jeRIfGPeIRFUVSTXGeSj5xodaSwCcgMTzd33nmn6CagPLnJT5eMdW6kvAbOOwkvrSiKZIBvwmgckQ+kG2+8sfJ4DHh6RKJt+KlLneqmX9vRSy+9NJns6AB9aS+aW265Baoa+La3VSL7o40f+MAHkjDQJhLvxDjyTQr4eDHt937v96pvXpiw73znO9OOO+4ouzK06ov+gySzMGgYVGmA3\/\/8z\/9Uk1wbtQnOoiTfhNDH4uqyWBjfAYyEdspHKy1OBnrqNrbRKKcuNPoJDqiHcbdISvMs8QLGjXxl5fE0heqja3GLjLAoiqo\/9I1xAgeMeyBOJ\/Qr3gSMufkQ7Y0wPB1y2p6qn+6MC3JOajh4Eq7uKphXbDDZFhAQ8zxPnAJMfHHeSXS09wfqqySaOqiPsk899dSknlCa8NWvfnWHPAaiQQj5yCOPVJNcvB8oio3GRkcVxca4ct\/+9rergWsQcv8Meh0sj\/xh\/B566CGoDhRFkQzKkIu8oEPQR+Sggw6q2kzHyA0kAzo602CAB\/\/1X\/8lqIxWFSn\/GAzdBsuznvWskiJVqzCXVkJbimJj2+mP3uG5qgaSOJ7eHA0DAWewFkVRTeY99tijI4Mr4fJzsE3wBmqOo1vbHy+WhTE0OdVpMNveoGcUjSdx48LkzXnpD3l1oHe8wkCvW7cuaRM649BqLR5jR7wJeFHqzfP0iXFJTrrJ88SNJ\/oRN\/7vuOMO0cqAkdf5XeSH4TPXvJJfEZZ\/yB8ev\/pKVKXj8C6kLXz1+ulH\/XRmDNEv2ukAfeEHxC0y2j3WixlLSfEGbQhOmLwM\/PvKLcnnSlftUw8+mFaWJ9Dyt7jvvnTyrbcmOLBv6UHAb7lhQ3r2OI10NzCQzv+rv0qfefaz04klf\/WgjcEkDna4\/35BGisHsMjmv\/xlWjrOX53qBu8s3f4lCEo49PHHKzl1DAWXqKpDi2Lj5JHet+SrDeIHvfSlEyZylJGXQwyEI488MpkAeV7E9y49JPHnljI+fzy+S7n\/f2V5XgHPmX7luK6kczihdO19Jv9\/ZdsyZxg60gAJ2q222CJdWD4F+GrZBvXAC6V3GHfXi6JIxx9\/fLWXPumkk6r2o9t6yZJ0VekJqgccXq7W8MHzFT\/\/uWQaKw3mWHkAWCXKP0VRdHi8sKz7pytWJPKm8p9JF9urMln9p0P6p6v6OVpFkP0xsdFCmXTGpHZL9wJlGMJnPOMZFRkDoqy+4cXGim\/LXBF0+XNfOZZNHHrSli5kE9C8G\/VPQGYJEz6SPG99SDb1wBtLRVEkhp6u4Iqi6Og4jf8zH5QfT1aGRb0W1xgTuZcZdFMJGQuygY58vRiwplyTALSvfe1rK\/cWjrcBN1YO\/C+\/6lXp7WV42\/gJ9N1leMry5RUO\/pubb440PVw2\/udlngSFaKR4DvDSxU47pS3OPTdt9sxnSlar5Cc\/+clErgpR\/rl1fMJtKOP+P1DyfrSsQ1yd6gafLCfME5AlXF5OrJBTB5eoxKXUpoDjP\/3ppA3ytE8Ysn73u9+tvBG4HELuiy66qOKX50X8O+Py\/qiU82vlCgj\/VKm3W8rJJv5Y+eeacV2V0Qn\/zywnwHblhAzZJ2RmCTz+b2lcDiy9C\/XIEko\/OK4buCagu7eW8qgHqBNd8PxCaVikHygXgP\/953\/eGQt5nzxcyqmuKIseWHlj4YmJQVexqqJpAobDBJHHSxGGrsVjxRafDpClqRwjwT2PJyOxpQ3a2DJIx9gQHyQccMABHWOhzbzB+8sFIepYVhr5bvIHTa+QZ8xBiHEfYTwZPPHEE6v3ffAIfTCgPT0OVtFZBkvjtLeunNxdnK5V44YSJAQWxkBSX7jRlFYURbLiaERAWFW0ges3LIqnPQx8dt99905Rbjl3FkLd3Fqrl\/SgwJOYmEjcT\/Xgrf10EnmBlwcCL24LkNMqa1XgVsqvQ5xR0NdZZ51VTXyrnUGBVj9zmcVB9KvJ6azBNgreKp5PJNu4kNNAZiTQ1cFTtDDW8hxoGkfKkMFEzY0QmssvvzzlZ0AG+3XXXSdrUuAtRJs9IjW+LBJAHIQ3pJoH0sgAABAASURBVA3qhwOnnHJK8sp8jH+eCs+X\/umcrkMA+ox4P6HtbNAZV\/ipE0T78Yzx\/mDpzdORfrB1irLSERfSk8fAeISctvvypgPR\/3R+9NFHd7Z6PQ2HximgQvuooigq15YiAUslT4fn31CA6wcogsto4OIXYOArryMphgJjsL3xjW+ccMpOrqAVThViUOGT3xtw4MSYmAzkZERitWNQ5U21LvR0KlTfrrvumvI9rXoMTFtDOok64Ok4BrjBgQdwMm8V8oEYabpziMkIao964ANitSqKIlnN4PVxUWw0om8rH7\/H+YizKwMZzY9\/\/OPE0xIHBvT73ve+6nakfnvHO97RWRl\/+MMfImkEBi1kQLDXXntVT1bEo+0xrvQ7vANU9YkDj3wtKJGvXyKu34piY1vQ0hWDIb6i9Na0SXybbbbpXBWwLYYriqfLSTOgdCNOj3HorF\/0T8gpXx8J+wXzJca0tngIoM\/0Xc43+KHRRnrIz7jMEficTpxBJueHP\/zhvp6yKdML6Fw\/oCFrT8OB6Mwzz2x0y+UF+NybARHpQYUe6xmsRVF0Hm\/p5Nibqseg0bkxIXUGSyvPJDKouVu3335754OyOsbTHTQsuTzxoFfG6gKng01a7rLOg8vrl54KWF2DnhzqjHS3kPG0+oWOo63oeUZWFwNbGpAProl3Xr9HiNrqMaz2KWsCmBTwDJjJTL+rV69O7iqEoQ3aotg42ZSDM5A\/8YlPiHYFKzWD3JWgzMjzjYPYqpRZ1WEs2WPCqLsoiuSsIvoNXQDvCK2xok1o6C3aZoyhlS8Exgxv+8tf\/vKk4x\/9VEFfOqxVbmxsrNoO6DN9BweKokg8JnGyFkWRyG2xhQugc+2TpoMLL7wwMcjS6lCX+HQgxr\/66c64MK4mNRysrufKcZ6RV25Cce1iD5jnzTROiVwswK3Ej3IYBvEAj0M9oiQLnElmoIkHcLe0I1\/di6KozkzQ\/Omf\/umEcxM4\/LTNAPIhF7gAky\/0waoHvp\/Q3lHbclrt82g0x0Vcmz3VIX\/gIqQL7Y002ogLP\/\/5z094\/AkXoH0RFzK2DsEYCekAstGvrQeo6zbohB5hH3zwwcmXrqS7AY+jKDYaHG1oomMMAu+uT0zqaGNRFNWj\/NyQofcoPHjiwQh68kS28DzQgWib\/pQuiqK6KGhyHHbYYem0005L559\/fuo2\/pXxlCn606psYYPvB9RR33IxmOqP8oxsxIXyv\/Wtb1WHoNK2iwyH9knnQA8XXHBBjppynNGpj3\/tbTQcBojBYpBHTSawONc1gOXBGD6AEZGvPD6BVx7ewCyKonJPpbtBXnfw5Fp75p6XWbVqVVVF0Kj3gx\/8YLV3Dzp1IxIGTogfenKqDy4gb1s9j7sbvNBFmQMPPLCqFz151AmnHjhpIB5lhGhtK8R5IXSEDhRFkWJgS4MoTxfOHJQD6hEGMATaJy3Uzia55ZscDA066QCyqbMODE2+L0dvgud0IScd5ePkH\/\/xH6ttkjLaIGyCaI8QDzTiQiD+rne9a4Jx9DQhvhyGBpx++unV3RYTVTog2hZyBl5IH7mxDr3Jy8EWLcqTMepgQMkXdViAopx7RaGnHC\/feHHpTRzgjVYcyL\/pppuqe04WtjAMDFzkq9fkZjiUbQJyodffxkUTTeDIgDZAutFwRIFBh5TETRw034XCzx7Xj\/1oDwOiowwAcbqDb+FpDSxmffEYbbEBjbgPI8whaHLcoOJzZjgcuLHGgxJ8IfJx+OQQ1ooZqwDrzqXmWZkoC7Hdk7Spa\/Zi1ZcLdrxSHlEcjMPlipIOmhw\/qPicGQ6n3RpiEgxK+IXGhzvPRRbmbcsPQ3P8Yo\/T02LRV3icwpUrVyaPtfW\/BcYjeZ68PDhhTgM3aJgTwzEXDRm0YuYLP16GJ0DOFAySYcsVe30T1oo3bHnq9c83fdXlm27adtWhqdBhJaMZvHilsaXtRhO0gwrHVNQvqLRf2qDzPoS7AZ4\/e5zDMnoO7ZFR0CzUcDr6quuCnjxqZTzqeW167YR7RfSxEPVlHDnvCmAo4HKAi3yhdJ4\/6PiYSmYTfM\/AJRxvO6rHVkXa7TbpFvavnsQ06cGpuUdtdOakvIGma9nFSLuQ9TXoiT9TfrO6VfHYct999035YV8vge94yUvSQoRebe6WR3d+QczlOo\/OmugWoq60qamtk+FafU2mocHmz6rh8OqwC1K2KNxIYKvC9T7vvPM2uQr7k7POSrvecMOCA+2eSrf1Mwnwa\/VFC6kaR5MZWZStvmhhMDCrhiMO0nK3mdvt6crRRz\/9wsxgmrIwuPRrNBZGa2feilZfM9fhdDjMquGYjkADLDNyrNx18TZmr+3JyDVqFgVu9TWLyp2EdWs4JlHQXGZ769DWznbO9iYHL1yZKHMpz3yvq9XX8Hpozg2Hg75+7scPTyXDq7lpaxfbvPl6b2J42kqp1dfwtD\/nhmN4TW1rbjXQamCmGojyreEITbRhq4FWA31rYEo3R\/M992zEST0bfIfNc7baNVt8W31teiN1PuhEf88XmNLNUULHnrsNu9\/4DN20+ppcR6GrNuyuK+NovkG7VZlvPdLKM7IaWEyCt4ZjMfV229ZWAwPSQGs4BqTIlk2rgcWkgdZwLKbebtvaamBAGmg0HD6G4od56ifJA6pzwbFp9TV5l+YU3fRlvPnoU04713G3c93SJUvAsGWaax30U1+j4YiCviqUn3YHvg2bNdDqq1kv3bB1fUm\/5S1vqd527VZmNvEMhJ9TuOSSSzrfOfGNDzL5Yvxs1j1qvHsajlFrTCvvaGvgG9\/4xiY\/fuSz\/7HyC6WjlXXvIM9DM1k+mgC0PqbNeOVfz\/KJPp\/q810ZNOibPKbcsHhj96qrrup8nSzPU56B0pYAafhRgtZwjFJvLXBZX\/7ylye\/i2qyaipD4KU\/39nk+ZrUXgA00Uxev27nR7bkoUEbk9Qk9\/s64T3U8\/HPQd3SjJcwB4Yk3hVSr5+w8A1Y9QJGQshgqNcbzowNnN+eYXTIjKeQgYKXz6ORVlb+qEBPw0HZYRWFo9KoYck5XX0NS95h11vXl7TJb3KSrf5CpEltwsqrgw85e3nSi2\/yvDnruy8mvbR8X6Lbe++9k8kNl4Nf+3vggQeSnxvI8fU4PuohW+TFzyRGOg990JnRIYd2rVq1KjFm8OgYScbv9a9\/veTIQE\/DwcKzigFNrVq37p60mKBJB4Fr9bXpWAjdNIV1fVl9\/YziG97whgnkvAgLl\/MHhkWmCXzllVdWv7kqz2G+iSkP7LTTTol3Ii\/Al+j8Bqr8QQCPCO+cL4PAEDCC8tBEXX731e\/mRJ584BfggmZUwp6Go59GrFixXVpM0I9OetEsJl1pay9d1POsvj5i5MeE5IXB4Opz7UHucVjFLWphcBiifKL62pz8HKz+Jjf+OfiZTZPa5M7xTXF1mPCMGCOgfr+aFrS8HnWSJ4yXtkQ+vPwccg8m6OZzOGPDMZ8b18o2mhrwA1S8Bz8JYZJ1m+zROgbHqo3W92xtRfAwsfEJul6hbZD8OOsQD3D+4BGtEG9eEWNhy8LzCbp6GIbNGYi2LFmyJNkO2RbVaUctPe8Nx6gptJV3+howMU18ZwbBJSYZA+AwlDGQJ217kq\/kPBXnGjyKz33uc4kHcdxxxyGvAK0yylaI7I8yzh54EA4wI4tMPoSMLwMFb7vznOc8R7Q6L3EYCgfBsDAywUNdjMbNN9+crrnmmmR7xdPAF718MpFNelSgp+GgRC5ZwKg0alhytvqamubr+nJWYPKaoFZyh5kmmfHHm7j22muTCcxA1PPRMCqrV6+uhGAIzj333Oo+hjxgAp988slJ2Yqo9oeHwJNwbwM9IJMnJLGVwJeMIfuaNWuqw05bFV\/1r+eT2\/bK9kV16gi+QvmMSuSjGQVoNBwUyw3TaTmMQoOGIWOrr6lpvZu+jDUTK7gxILYg8MCqbFzGJK7ny8O7W\/l6ftDlYZ2nenOZ0ErDA\/JJ207F5JeWFxDyKgvQRZ5QGn6UoNFwjFIDWllbDbQamKIGBkDeGo4BKLFl0WpgsWmgNRyLrcfb9rYaGIAGWsMxACW2LFoNLDYNTNtweJzk+bST4W7gMGs2FZrLEI+\/muqLR17kdHkHTb9l0Q4C8vrI0QQO1Tyao1f09XrJrpywntdPGk+88Vio+sr7WjsBncL3o6OUEY2SvjKxO1Ft1nZ9ri31dIdwPBKPkulssrk7bcMxXlfPwInzdAd5T8YLNNNjRlelPdq7\/fbbJ7RSR7qFOAG5yBN1fRn455xzTnIXJFeNNLz8HD9K8T33\/FHqBt3a4Rasuywxnvbbb7\/k8lqk83KMSn5PJs9rijcaDkxYKpYnhyYGk+F02nzssPyxm5V+snb0yh+kvoqiSPfdd19yH0CdwZsRlh4WzIW+jDWXp6YyXoqiSI8++mjyJuz73\/\/+5C6HieE+hkedQml4L77Nlf4GqS8y33DD51M30E40ddhtt92Si2luq3p5z6U1aXdhYnxFGRflzNVITxY2Go4o5HIKoQICXw\/rdOi5R+gIqgHivA+Dg1EyIeCA1RReGS4VHDCADCR5AWjldQN88UevLB5NtOpRH7pw2+u4kBcNWvk5r6hL+yn93nvvTTFQ0W3YsEGwCRjIdeRTTz3VQe2yyy5J3S4e4b3jjjumnBevpEkmbdVmeQGjpC9tdR+iPqgn05dVdNmyZR1PoyiK6qIYhbo0tn79etF08MEHT\/hI0Kjoi\/A33rhvuvjirdIf\/MFX0nXX7Z2kTz31+2n58vfK7kDeJpfXzD9jk25dWkPIczW+xIFxbc6K9ws9DUe\/THrR6fS6292LPvI0xq08K0XghFbevNFwASaybyVQlHrdHKwPwqCdLKRkCg46HeDqMbngdBD3V13SYNttt03RWdKDBMbQStGNJ7lmXV\/dKi\/xs6GvzTbbrOScknc8qkiPP0VRVO+BIGFk9ZU4d13fiQcYP26l5m\/bRp7xxejS93bbbRfoKhz2+DIeBz2+tOmII46oPJMbbrhhkw8pVQ1v+DPWgJsyyqCh7Bx0AEZeMZ7q5M0b47qutyJZRG874rly5coJKwcccN3YRGY0PvrRjybuIvx0IK+Xt4GHAehasTi3N4zaZZddVq1wV1xxRV+KxwePHMbGNnbFE088kbQ3v23o4za9dLgQ9cU7CMNRFEWuqioe+uJNnHXWWenhhx+u8PU\/+iloI4\/+4x0Y\/cwrY5TF0Rg\/m2++efqt3\/otyQ6sXr268mrkz+X4YgiN\/5NOOmnS8WWc8NrMSW0iKy84ymqjeIyv2KKg\/exnP9tp62SRjaO1C5XKc2PQhawr+qkHH0wv\/NSn0qfKEKwcd8e3L8M1Dz3Uwe877kouKTm987HH0kde\/OK00\/bbl6mU1l98cXrfl75U0T77a19LeK478cT0xo9\/PKFVBiFZWWTxh8s65asTqEud8sgAl5c99PHHK\/45rjxk6NTxxCIDAAAQAElEQVSrDepVHpio3nsQp3AvLom\/+tWvLl3H5aLTA1ub8nzj5FtvreTZodQbRtuU8r3\/kUdStGFLdGWGtpN5oeiL1wTKpqWvfOUryaAX7wWPlePFmVATDYMQC5j82A5uueWWKYyJ90523XVX2ckCYWI5JPyLv\/iLqi\/DeOXjyxZyJouSyvIF1Qt56oUH9fEFZx7ykJYvXy65Cdhuownw4l1+MOq4gMGM8w4M6JpBomce2P333w\/dF\/Q0HPZFGAf0xTEjGttqq7TiIx9J\/+8P\/zC9vYzfNr6q3l2Gp5QKgAPfLK27Yk+Ufz65dGkC4mUyXb7FFlVZdK87++x04CGHpDfdeGOFy+nQBvz8gAOqfGWAutQpnwxwedmoI8ddctddHR4fKvfPDzesevjpcN9yEKcvnasjpKcMZR2blwbzM6tWVXWTFQ+yf7iUQSgdstARmYG4vGiLNo6avkxGoB39AiMQC0ZeZocddkhhNMJg5Pl5nPfBU\/UVLl6kPgRLy7GY00Xc05yITzeMMTNZeeOrKIrq7Mw8zN8cjrKMhhfzeBZojMODDjqoOii2sPFC4mAUP+\/zME6xRWFspqr3noYjBJssJCiBc+AOEZKV0yGT8RhEvsNJfAwkyhSfM5hCRb0MS1EU1TnJ+eefPwWO0yOdz\/raZ599krGjZbYjwiYoiiK9+c1vTgxI5PMSIm0M3lUuApHXLTTBeBX5GPa07cknn+wUGaa+YmLzxGxdQqjdd989rSoXGh9AQuPszTdMbbXQmAsMg7blaYbRoTIcA4sGjuEMnIN2\/KTrMBDDUWc6yLTVIPhxra666qrUZBScfzgQMwDQUyalis8mUHQuY1j22ayzF+9cllHWlydLMUEm8xjq+iiKokIxGqeddlp6pNzmVYiGP\/Rl9efWW7Xn4\/gKPRDf+CqKje3zdM3hL9mvu+462XMGAzEcrBmLlUNuvXyNSYsi5BbGdyUNblZefoBHaA4EpX02Lqyeg0mrkPrqxoPiuGD2alb0vA58Bgnq8Q0FPNXDSInrSNZevBdoQ698g9fhVa6vqEM5xkoYsNj1dWO5dc0PR8fKrTDdXHDBBcnefo899pDsAFqH0BDG1x133FE9kXGoqG+Mr0984hPphBNO6JyFDHN8kROYB\/n42qrc\/mufvPCqbEve\/e53pwfHz8ecv4X3z5CKm2+HH354tZUTD5CHBj9jkD7wk67DQAxHnWmeJojDHziWXQh0DkPT9HjJxAwDYJIwQmi5VMryKi699FLRTYC7xm2TYbLNltehTdqmHlsxBsThqDTDJZwOGNR4K5vrK+qAL4qNK444WIj6+lp5EK5tkwFdB+0znvGMDnlRFOn444+vtn1FsVFfYVCUcaAqNL58D0P\/mYgY8HAcmHpaJg4XMIzxVRRF9Rst5gE58u2TdB3cELVVI7urEIwLg5gfjNbLTDXdaDgMRB89scebKsOc3gRn\/b7+9a9XaPych1SJ8T+2GKzbeLIT6CCn2zE5IwM92cgYuHqoww0KgyE8mzrNTNMssbZpY\/DSDndHIj3VkEt9zDHHlA90uusrlf9iNSmjnf8LTV\/33HNPCq+g08hahL6OPvro6rKcLYkJlbv1QW4CRVzIm7PidhtfBx54YPqN3\/iNZNKhr8N8H1+2M855iqJI69atS+Gp85J7zZt6O3ulGw1HrwKRZ6DyAMLNaQqbJjjjkdPqRBYfDj98ow6Tk7skLwB95KNVRh6+3fCURRZ0Ub6pbBMOz1wOssKBnC\/eeV59sAbv3B3EgyFUFrzmNa+pPmtnG8bDAjwzxlZ+wCHlkyVxbccXH5DLKR9Ee+WjVQZ+vumLfDnkspK3CUJfykXbTQ7GnN6iDEMgfkD5tA1f9CDKyAuYj\/oiK\/ny8QXXDfStMROGV7l+yuf6UKYbf\/hpGw6FFzN46mFiAxM9dBHWPdziwAvtUb1T4Rm+jmREeEXuG8gHeDmkyx+tSTsLkj+qMJm+eJbxpfHptpHuPEWYbvn5VC7XV+5FGV+8CTjnLuEV8TLq8vO6I7+eN9N0azimqUGdFkWtbgwIsKIHvh66xQgXZxgsvAtIDugYFecxq7JHa2itHrfddltyxiE9qjCZvngJ9DHd9tFffnA4XT7zpVyur6LYeMaRj6\/HH3+82qJ5ec3ZRf1uifRMddpLF63h6KWdHnkmNK+AVc\/JbFFM9Doejacu9c6MVdbveXR7tGYQ8UxMDnxGEbrpS1ucDeVbBLipgicgdGvrN9Wy85G+l76c5Zx55pmV2LbLnpzwtHhckMKVK1cmZzHSswFjrFi\/QIB+aRcDXdMTIVsUneYUO9eXk\/8999wzgVw3Tsqd7L\/tbW9LEc89GLRHHnlkdQtQvvSoQpO+6IiXNpM20a2JE7DjjjumCy+8sHoSMRO+wy7bTV+eOOZnNYyMM40YN8JBXIvXN91gzF67hf2r398YlB7CE7nooos6fI866qh05513pquvvrqDU99J4y8uwStnry+UF4APD6aOj\/zFHJok7rvwWuiBx0HP9C29EIGhqE9ouLyt0nWaQaZHfqvyDw89NEh9TMprruubVKBFTuDtTio4++yzBePQBrOtgXllOKbiGv7g7W9Pdy5blg5\/yUvm1CVVn3p7yRoupi0GutnqRLwXIvSrL0+aHCxz3e31Jyu3EHWlTZO1ezbyB2Y4PBHw8RMHM3VB4TQwQLpOE+nc3eoV\/9jHP564qM+95ZYJrn+vMoPIU596e\/GypbC1sMVAp90Gtm2IA9Joax66JRqPzqbyaA3\/fuEZe+2VhgX9yoiOvnLddIt7NOl8iKFWBjjncJB83nnnNX6zBf+FBtrdTUezhR+Y4Vg9\/pGTuqCMhHsIJpMOc4gjbbWo0y70NINjUOdPRzxN0W5PV2bz0dop4y96XbR0aZpr0L7ZAJeUjKkcnHF4uuJGaX6AOBv1L2aeMzYcJoHXb1n6uiJ5IQv1XkK9rf2k4\/6GR4fo6c7dAxfC3GHglVx55ZWJLhlcNEJPaQb1aG3NsmVpTbnFm0vQjvkAu7zjHemSBx6oYD7IM1MZoi3aNVNeUy0\/I8Nh4LsJ6QLKxz72sU2+2LSQ7yVMVdHoGQfvVPA61q5dmzxetTpaOeUDp+G8Mk8L0Ahn+9GaehcDrN9553THZpulA9evTwvhkPu5Tz1VtUe75rr\/ZmQ4TATvkngPpOnFK2\/laVC88ise4J5D5AduoYRcZHcTGIF6m0Jn4V43XXxSLvKF0nU+bbpZA\/RpPPLe6hR3fuhD6b3Ll6ftVqxIRz72WD17pNK8jYvKbaf2aNdcCz821xW29bUaaDUwcw3wNmw3Z85pehxawzFBb21isWjgq5tvPrJnHbyNry7xqerh9daUrpyvLffl3cAjMdsPe\/Kggas\/LpOHBq186QBqiPhk4Zu+\/e306E03zekdjpBpqvVOpV1RRz\/hVPi2+lpLXZ3xssP3vpdAP3qeDzSV8ON\/nNHYoownhxJM6co5Cffff7DXsxcyv1Zf7VgZxPg2jgIqb6P0liI9rLDdqgxL8229rQamoQFnG4dtvfU0Sg62yBQMx2Arbrm1Gmg1MDUN3LNuXXV5b2qlZoe6NRyzo9eWa6uBgWrAFuWOsbHq8t5AGU+TWWs4pqm4tlirgbnUgC3KPttsM5dV9qyr0XC4Ku6Ftfppck9Oiziz1dfUOr+bvow3V+ynxm2w1G5De4WCLAGzKFPfwg\/7KUpd0EbDEUSuPuenwoFvw2YNtPpq1ks3bF1f0sN8AZKB8BqA78DGuPdyJpnyD0p3a89s4od9b6Petp6Go07cplsNzKYGvCHs0wN5HfnXvnkA0pFf9w7yPDST5aMJQOuFQ8Yrv+Lv9QHvCvnuBxr0TR5Tbli8+e2LZOQFeZ7yDBR8gDT8KEFrOEaptxa4rD4x4Kc\/TVZNZQhcIHRhkAdgUsebwyavH1TyZrE8NGhjkprkXsAM76Gej38O6pZmvIQ5MCTeyfKekXrPOOOMxMCpFzASQgZDvccee2xibOBOOumkxOiEcRAyUPDyeTTSyuZ1zvd4T8NB2WEVhfO9McOWr9XX1Hqgri9pk9\/kTCml+gtrJrUJ21SLl9q83BZvGvspCm8em\/To5ftS2N57751Mbrgcdt555+Qtb99EyfH1OD7qIVvkXX\/99Zu8GR55jA2jQw7t8pkJxgweDSPJ+I3az1\/0NBwsPKsYoKF1WLfunrSYoN7+PN3qa9OxkOunHq\/ry+q7\/fbbp\/rPdvIiLFzOHxgWfExg3y7xFrI8h\/kmpjzgS2u8E3kBXnHwqoP8QQCPCO+cL4PAEDCC8tBEXfGZiciTD7QhaEYl7Gk4+mnEihXbpcUE\/eikF81i0pW29tJFPc\/q6zdp\/JiQvDAYXH2uPcg9Dqu4RS0MDkOUT1RfA5Ofg9Xf5MY\/B59u3HrrrZPJneOb4uow4RkxRkD9PhUZtLwedZInjJe2RD68\/BxyDybo5nM4Y8MxnxvXyjaaGvCJRd7D85\/\/\/GSSdZvs0ToGx6qN1keSbEXwMLHxCbpeoW2Q\/DjrEA9w\/uARrRBvXhFjYcvC8wm6ehiGzRmItixZsqTaDtkW1WlHLd0ajlHrsY3yLsi\/JqaJ78wgGhiTjAFwGMoYyJO2PclXcp6Kcw0ehc808iDi5xOUQauMstI5KOPsgQfhADPyyPSe97wn4ctAwdvuxAelGRKHoXDypBmZ4KEuRuPmm29O11xzTbK94mngi14+mcgmPSrQ03BQIpcsYFQaNSw5W31NTfN1fTkrMHlNUCu5w0yTzPjjTVx77bXVBGYg6vloGJXVq1dXQjAE5557bory8k3gk08+OSlbEdX+8BB4Eu5toAdk8oQkthL4kjFkX7NmTZK2VfHV9Xo+uW2vbF9Up47gK5TPqEQ+mlGARsNBsdwwSs9hFBo0DBlbfU1N6930ZayZWMGNAbEFgQdWZeMyJnE9Xx7e3crX84MuD+s81ZvLhFYaHpBP2nYqJr+0vICQV1mALvKE0vCjBI2GY5Qa0MraaqDVwNxrYCEajrnXYltjq4FFpoHWcCyyDm+b22pgEBpoDccgtNjyaDWwyDTQGo5F1uFtc0dTA3vu+aPUBJ7MzEWL6nW0hqOukTbdamAeauCGGz6fmsBTGTDXIjcajriUwprlMNfCjUp9rb6m1lPd9GWsuTzlEtVkHF2gQitELx6XriYrO4r5y5e\/NzXBsNrSaDhCGJdTWLOAwLdhswZafTXrpRu2ri\/jzH0Il6i6lQm8+xZohYFrw7nTQE\/DMXditDW1GthUAzwIXkgAr4J3gZKnIS2UzsFLaCBwaHJaeX\/\/93+fvEMC5Ne9INfA4YJHr3Ax5rWGYzH2+gi0mdFw9dsVcJ6IN2OJfcIJJwhmDHvttVfy7oubn66y+ziPq9\/qAq6Jx\/X1GVc2AAZhPIV0U2cJJy9Auk4zyHRPwxH38UOYpor91sNigiYdBK7V17pUHwuhm6awrq9Y\/dG6tm1SyCCWiAAAAoJJREFUx1bE9sWLZvIGAXjhiVd8\/+Pss8+WrODMM89M3oLljVSIIf8JA2p7x6DmcjEScL1oBi1+T8NBSNY3oKny7VasSIsJmnQQuFZfm46F0E1TWNdXbiiC3gRhUCxevm0R+EGG3sD1Vi551APyjwYNsq7p8goDyqD6Zkl8Mcx2atWqVQmuG8106+xVrqfh6FWwzWs10I8GpksTBiPeTrV4+TDPdPlNVo4HwgNST0CTIZuMz1zkX3fddYmhc97jw0M+HwCX1y0dNDl+UPHWcAxKky2fgWrAK+pWUZPYKjtQ5jVmU\/n6V63o0JK+\/7HbbrslQIi77rpLMAGCZgJyQInWcAxIkS2bwWvA9zW44jh7pb7frYqvf+WrLbfeJMKnCS699NLqy1z5watzA09irOpNZRY7rjUci30EzNP2x0FlnDv4+LCzjtwgdBNdWV8sd07hvILn4ilJN3rf8PBBHrzRAz9ZcNppp6U4QO1WdrHiGw0HRfroyWy7iAtF6dPV10Jp\/1Tb0Y++gsZWBfgYjg\/euPRlMjsIFBdKi8d4rZc9\/fTTE68DLVnxAuIBwUNdAD+4yG\/DiRpoNBwTSdpUq4FWA\/NNAz5VePvttydAtvgGqnhA0ER6kGFrOAapzZZXq4E50IBvrnoKxCPyA1K2ZXB51dJBk+MHFW8Nx6A02fJpNTCLGnBYi71w5cqV6bLLLpOsPrzsy+kOjuVBCnMauEHDvDUcg25oy6\/VwChrwB0Th7ZCX12P8xptcrbjEFleNxp0g4QxFfULKu6XtqVbS12p1cPaVgdrZ6YDA8mBbQBDAZcDXOQLpfP8QcfHVNLC\/tXvb7R6aPUwX8fAoCf+TPn9fwAAAP\/\/ThwzMgAAAAZJREFUAwBKRkVFvWQsGgAAAABJRU5ErkJggg==","height":108,"width":180}}
%---
