%[text] Init
clear
clc
hold off %[output:789ffc78]

do_graph = 0; % for faster runtime and cleaner output
do_FOS = 1;
%[text] Constant
c = get_constants;
%[text] Shear and Moment
function [reaction_a,reaction_b] = reaction_forces(train_distance,train_load)
    % given the start of the train is x m from the left,
    % return the reaction forces at each support.
    
    % this only concerns vertical forces, since no
    % horizontal load is applied.
    
    % constraints: 0 <= x <= length - length of train
    c = get_constants();
    
    train_moments_a = train_distance .* train_load;
    reaction_b = sum(train_moments_a) / c.LENGTH;
    reaction_a = sum(train_load) - reaction_b;
end

function [V,M] = shear_and_moment(x,train_position)
    c = get_constants();

    train_distance = c.TRAIN_DIM;
    load_factor = c.LOAD_FACTOR;
    load_type = c.LOAD_TYPE;
    shear_load = [1.35 1 1 1 1 1.35] * load_factor; % bypass for edges (literal edge case :D)
    % never mind, i think that edge case is calculated at the other end of
    % the bridge
    if (load_type == 0)
        train_load = load_factor * c.TRAIN_LOAD_1;
    elseif (load_type == 1)
        train_load = load_factor * c.TRAIN_LOAD_2_0;
    else
        train_load = load_factor * c.TRAIN_LOAD_2;
    end

    cumulative_distances = cumsum(train_distance(1:end-1)) + train_position;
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

%[text] Moment of Inertia
function height = h(x, min_height, max_height)
    if 0 <= x && x < 60 || 1200 <= x
        height = min_height;
    elseif 60 <= x && x < 280
        height = min_height + (max_height-min_height)/(280 - 60) * (x - 60);
    elseif 280 <= x && x < 980
        height = max_height;
    elseif 980 <= x && x < 1200
        height = max_height - (max_height-min_height)/(280 - 60) * (x - 980);
    end
end

function thickness = t(x,lower_amnt,upper_amnt)
    c = get_constants();
    if 0 <= x && x < 280 || 980 <= x
        thickness = c.STANDARD_WIDTH * lower_amnt;
    else
        thickness = c.STANDARD_WIDTH * upper_amnt;
    end
end

function I = get_moment_of_inertia(x, instead_centroid)
    % proportional for now
    % define a matrix containing info such that
    arguments
        x double
        instead_centroid = 0
    end
    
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
    
    if instead_centroid == 1 % might be the worst thing I've ever written but oh well
        I = centroid;
    end
end
%[text] Bending Stress
function [bottom_stress,top_stress] = bending_stress(x, train_position, y)
    arguments
        x double
        train_position double
        y = 0
    end
    c = get_constants();

    [~,M] = shear_and_moment(x, train_position);
    
    I = get_moment_of_inertia(x);

    if y == 0
        ys = [get_moment_of_inertia(x,1) abs(h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - get_moment_of_inertia(x,1))];
    else
        ys = [y y];
    end

    
    stresses = M * ys / I;
    bottom_stress = stresses(1);
    top_stress = stresses(2);
end
%[text] Shear Stress
function Q = get_Q(x, y) % please input this from the bottom
    c = get_constants();
    NA = get_moment_of_inertia(x,1); % neutral axis
    
    if y <= c.STANDARD_WIDTH
        % we are in the bottom
        Q = (100 * y) * abs(NA - y / 2);
    elseif h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y <= t(x,1,2)
        % we are in the top
        H = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT);
        Q = (100 * (H - y)) * abs(H - NA - (H - y) / 2);
    elseif y > c.STANDARD_WIDTH && y <= 2*c.STANDARD_WIDTH
        % we are in the bottom with glue tabs
        Q = (100 * c.STANDARD_WIDTH) * abs(NA - c.STANDARD_WIDTH / 2) + 2 * ((y - c.STANDARD_WIDTH) * c.GLUE_TAB_breadth) * abs(NA - (c.STANDARD_WIDTH + (y - c.STANDARD_WIDTH) / 2));
    elseif h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y > t(x,1,2) && (h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y <= c.STANDARD_WIDTH + t(x,1,2))
        % we are in the top with glue tabs
        y_real = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT) - y;
        Q = (100 * (y_real)) * abs(NA - (y_real) / 2) + 2 * (c.GLUE_TAB_breadth * (y_real - t(x, 1, 2))) * abs(NA - (y_real - t(x,1,2))/2);
    else
        if y > NA
            H = h(x, c.MIN_HEIGHT, c.MAX_HEIGHT);
            y = H - y;
            flange_t = t(x,1,2);
            NA = H - NA;
        else
            flange_t = c.STANDARD_WIDTH;
        end
        Q = (100 * flange_t * abs(NA - .5 * flange_t) + 2 * (c.STANDARD_WIDTH*(y-flange_t) * abs(NA - (flange_t + .5 * (y - flange_t))))) + 2 * (c.GLUE_TAB_breadth * c.STANDARD_WIDTH) * abs(NA - (0.5 * c.STANDARD_WIDTH + flange_t));
    end
end

function stress = shear_stress(x, y, train_position)
    c = get_constants();
    V = shear_and_moment(x,train_position); % just first element (shear)
    Q = get_Q(x, y);
    I = get_moment_of_inertia(x);
    if y < c.STANDARD_WIDTH || y > h(x,c.MIN_HEIGHT,c.MAX_HEIGHT) - c.STANDARD_WIDTH
        B = 100;
    else
        B = 2 * c.GLUE_TAB_breadth;
    end
    stress = (V*Q) / (I*B);
end

%[text] Buckling
function stress = standard_buckling(K, t, b)
    c = get_constants();
    slenderness = t/b;
    stress = (K*pi^2*c.E)/(12*(1-c.mu^2)) * slenderness^2;
end

function stress = shear_buckling(K, t, h, a)
c = get_constants();
slenderness = [t/h t/a];
stress = (K*pi^2*c.E)/(12*(1-c.mu^2)) * sum(slenderness.^2);
end
%[text] Tests
steps = 0:2:1260;  
if do_graph == 2
    plot(steps,arrayfun(@get_moment_of_inertia,steps))
    title('Moment of Inertia Along Bridge ')
    xlabel("Bridge Position")
    ylabel("I")
    hold off
end

%get_Q(630, get_moment_of_inertia(630,1)) % at middle of bridge and cross section
%get_Q(0, get_moment_of_inertia(0,1)) % at edge of bridge and middle of cross section
%get_Q(0, 0) % at edge of bridge and cross section
%shear_stress(0, get_moment_of_inertia(0,1),0) 
%[text] Optimization
max_bottom_bending_stress = [0 0 0]; % [i,bridge_position,value]
max_top_bending_stress = [0 0 0]; % [i,value]

max_central_shear_stress = [0 0 0];
max_bottom_shear_stress = [0 0 0];
max_top_shear_stress = [0 0 0];

train_positions = -52:1:352;
for i = train_positions
    %moments
    [bottom_bending_stress, top_bending_stress] = arrayfun(@(x) bending_stress(x, i),steps);
    
    [bottomMax, bottomIdx] = max(bottom_bending_stress);
    [topMax, topIdx] = max(top_bending_stress);

    %shear
    central_shear_stress = arrayfun(@(x) shear_stress(x,get_moment_of_inertia(x,1),i),steps);
    bottom_glue_shear_stress = arrayfun(@(x) shear_stress(x,c.STANDARD_WIDTH,i),steps);
    top_glue_shear_stress = arrayfun(@(x) shear_stress(x,h(x,c.MIN_HEIGHT,c.MAX_HEIGHT)-t(x,1,2),i),steps);
    
    [wallShearMax, wallShearIdx] = max(abs(central_shear_stress));
    [botGlueShearMax, botGlueShearIdx] = max(abs(bottom_glue_shear_stress));
    [topGlueShearMax, topGlueShearIdx] = max(abs(top_glue_shear_stress));
       
    if bottomMax > max_bottom_bending_stress(3)
        max_bottom_bending_stress = [i, steps(bottomIdx), bottomMax];
    end

    if topMax > max_top_bending_stress(3)
        max_top_bending_stress = [i, steps(topIdx), topMax];
    end

    if wallShearMax > max_central_shear_stress(3)
        max_central_shear_stress = [i, steps(wallShearIdx), wallShearMax];
    end

    if botGlueShearMax > max_bottom_shear_stress(3)
        max_bottom_shear_stress = [i, steps(botGlueShearIdx), botGlueShearMax];
    end

    if topGlueShearMax > max_top_shear_stress(3)
        max_top_shear_stress = [i, steps(topGlueShearIdx), topGlueShearMax];
    end

end


if do_graph == 1 %all the testing stuff is locked away here

    disp('bottom bending (T)');
    fprintf('train pos: %g, bridge pos: %g, stress: %g\n', max_bottom_bending_stress(1), max_bottom_bending_stress(2), max_bottom_bending_stress(3));
    disp('top bending (C)');
    fprintf('train pos: %g, bridge pos: %g, stress: %g\n', max_top_bending_stress(1), max_top_bending_stress(2), max_top_bending_stress(3));
    disp('web shear');
    fprintf('train pos: %g, bridge pos: %g, stress: %g\n', max_central_shear_stress(1), max_central_shear_stress(2), max_central_shear_stress(3));
    disp('bottom glue shear');
    fprintf('train pos: %g, bridge pos: %g, stress: %g\n', max_bottom_shear_stress(1), max_bottom_shear_stress(2), max_bottom_shear_stress(3));
    disp('top glue shear');
    fprintf('train pos: %g, bridge pos: %g, stress: %g\n', max_top_shear_stress(1), max_top_shear_stress(2), max_top_shear_stress(3));


    [~,top_bending_stress] = arrayfun(@(x) bending_stress(x, max_top_bending_stress(1)),steps);
    plot(steps,top_bending_stress)
    title('Top Bending Stress')
    xlabel("Bridge Position")
    ylabel("Stress")
    
    bottom_bending_stress = arrayfun(@(x) bending_stress(x, max_bottom_bending_stress(1)),steps);
    plot(steps,bottom_bending_stress)
    title('Bottom Bending Stress')
    xlabel("Bridge Position")
    ylabel("Stress")
    
    central_shear_stress = arrayfun(@(x) shear_stress(x, get_moment_of_inertia(x,1), max_central_shear_stress(1)),steps);
    plot(steps,central_shear_stress)
    title('Central Shear Stress')
    xlabel("Bridge Position")
    ylabel("Stress")
end

if (do_FOS == 1) %[output:group:6d7d5137]
    fprintf('TOTAL LOAD: %g\n', c.LOAD_FACTOR);


    % checking failures
    tensile_failure = 30;
    %disp('tensile failure');
    tensile_actual = max_bottom_bending_stress(3);
    %fprintf('max: %g MPa, actual: %g MPa\n', tensile_failure, tensile_actual);
    fprintf('FOS_tens = %g', tensile_failure/tensile_actual) %[output:33f7fb64]
    
    compressive_failure = 6;
    %disp('compressive failure');
    compressive_actual = max_top_bending_stress(3); 
    %fprintf('max: %g MPa, actual: %g MPa\n', compressive_failure, compressive_actual);
    fprintf('FOS_comp = %g', compressive_failure/compressive_actual) %[output:9b286e82]
    
    shear_failure = 4;
    %disp('shear failure');
    central_shear_actual = max_central_shear_stress(3);
    % fprintf('max: %g MPa, web: %g MPa', shear_failure, central_shear_actual);
    fprintf('FOS_shear = %g', shear_failure/central_shear_actual) %[output:64edae7e]
    
    glue_shear_failure = 2;
    %disp('glue shear failure');
    average_glue_actual = (max_bottom_shear_stress(3) + max_top_shear_stress(3)) * .5;
    %fprintf('max: %g MPa, bottom: %g MPa, top: %g MPa\n', glue_shear_failure, max_bottom_shear_stress(3), max_top_shear_stress(3));
    fprintf('FOS_glue = %g', glue_shear_failure/average_glue_actual); %[output:7c8e3dbd]
    
    % these are at the high moment location VVVV
    flange_bweb_buck_failure = standard_buckling(4,t(max_top_bending_stress(2),1,2),c.WEB_DIST);
    %disp('flange (between web) buckling failure')
    %fprintf('max: %g MPa, actual: %g MPa\n', flange_bweb_buck_failure, max_top_bending_stress(3));
    fprintf('FOS_BUCK1 = %g', flange_bweb_buck_failure/max_top_bending_stress(3)); %[output:988ecc3e]
    
    flange_tip_buck_failure = standard_buckling(0.425,t(max_top_bending_stress(2),1,2),.5*(100-c.WEB_DIST));
    %disp('flange (tip) buckling failure')
    %fprintf('max: %g MPa, actual: %g MPa\n', flange_tip_buck_failure, max_top_bending_stress(3));
    fprintf('FOS_BUCK2 = %g', flange_tip_buck_failure/max_top_bending_stress(3)); %[output:7d1b7f67]
    
    web_bend_buck_failure = standard_buckling(6,c.STANDARD_WIDTH,.5*h(max_top_bending_stress(2),100,160));
    %disp('web buckling failure (bending)')
    %fprintf('max: %g MPa, actual: %g MPa\n', web_bend_buck_failure, bending_stress(max_top_bending_stress(2),max_top_bending_stress(1),(t(max_top_bending_stress(2),2,3)+h(max_top_bending_stress(2),100,160))/2));
    fprintf('FOS_BUCK3 = %g', web_bend_buck_failure/bending_stress(max_top_bending_stress(2),max_top_bending_stress(1),(t(max_top_bending_stress(2),2,3)+h(max_top_bending_stress(2),100,160))/2)); %[output:1758c2ed]
    
    
    web_shear_buck_failure = shear_buckling(5, c.STANDARD_WIDTH, h(max_central_shear_stress(2),100,160), c.PANEL_LENGTH);
    %disp('web buckling failure (shear)')
    %fprintf('max: %g MPa, actual: %g MPa\n', web_shear_buck_failure, max_central_shear_stress(3));
    fprintf('FOS_BUCK4 = %g', web_shear_buck_failure/max_central_shear_stress(3)); %[output:374f941b]
end %[output:group:6d7d5137]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":20.3}
%---
%[output:789ffc78]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAATMAAAC5CAYAAABEBNhUAAANBklEQVR4AezcvU8U2x\/H8ZNbUBEKYiBKgRTyB6CGbIUNlcbEYDChoSJWJJpYUFpSmEBCZaxoSCQaG6ls2GqzovwDFkABBkJFrGzu9TNmltmn2Z2Hu3O+u+9ffoed5\/me18EPu7Mz95\/R0dF\/aRjwO8DvgPXfgX8c\/0MAAQT6QIAw64NBpAsIIOAcYebpbwFlIYBAMgHCLJkXWyOAgKcChJmnA0NZCCCQTIAwS+bF1oMuQP+9FSDMvB0aCkMAgSQChFkSLbZFAAFvBQgzb4eGwhBAoHsBbs1IYsW2CCDgsQDvzDweHEpDAIHuBQiz7q3YEgEEPBYgzLwcHIpCAIGkAoRZUjG2RwABLwUIMy+HhaIQQCCpAGGWVIztB1mAvnssQJh5PDiUhgAC3QsQZt1bsSUCCHgsQJh5PDiUhgAC3QloK8JMCjQEEDAvQJiZH0I6gAACEig8zBYXF93e3p6bnZ1VPTQEEEAglUChYaYAW1lZcUNDQ6mK79ed6BcCCCQXKCzMVldX3ebmphseHk5eNXsggAACDQKFhJmCbGlpyZXL5aA11MQsAgggkFigkDDb2tpypVLJra2tJS6YHRAoTIATey1QSJh5LUJxCCBgUoAwMzlsFI0AAo0CXodZpVJxYWssnHkEEEDgr8Dfn16HmUrUtTU1TdMQQACBdgLeh1m7wlmOAAIIRAUIs6gG0wggYFaAMPNu6CgIAQTSCBQeZrrXbH5+3lWr1TT1sw8CCCAQCBQeZkEV\/EAAAQQyChBmGQHZfWAE6KjnAoSZ5wNEeQgg0J0AYdadE1shgIDnAoSZ5wNEeQggEC8QriXMQgleEUDAtABhZnr4KB4BBEIBwiyU4BUBBEwLEGaeDR\/lIIBAOgHCLJ0beyGAgGcChJlnA0I5CCCQToAwS+fGXoMmQH+9FyDMvB8iCkQAgW4ECLNulNgGAQS8FyDMvB8iCkQAgfYC12sIs2sLphBAwLAAYWZ48CgdAQSuBQizawumEEDAsABh5tXgUQwCCKQVIMzSyrEfAgh4JUCYeTUcFIMAAmkFCLO0cuw3SAL01YAAYWZgkCgRAQQ6CxBmnY3YAgEEDAgQZgYGiRIRQKC1QHQpYRbVYBoBBMwKEGZmh47CEUAgKkCYRTWYRgABswKEmUdDRykIIJBegDBLb8eeCCDgkQBh5tFgUAoCCKQXIMzS27HnoAjQTxMChJmJYaJIBBDoJECYdRJiPQIImBAgzEwME0UigECzQP0SwqzegzkEEDAqQJgZHTjKRgCBegHCrN6DOQQQMCpAmHkzcBSCAAJZBAizLHrsiwAC3ggQZt4MBYUggEAWAcIsix77DoIAfTQiQJgZGSjKRACBeAHCLN6HtQggYESAMDMyUJSJAAL1Ao1zhFmjCPMIIGBSgDAzOWwUjQACjQKEWaMI8wggYFKAMPNk2CgDAQSyCRBm2fzYGwEEPBEgzDwZCMpAAIFsAoRZNj\/27ncB+mdGgDAzM1QUigACcQKEWZwO6xBAwIwAYWZmqCgUAQSuBZqncgmz9fV1V6lUglYul93i4mLzmSJLZmdn3ZcvX4Ltw\/30quNENmMSAQQQ6Fogc5gpgO7evetevHjhSqVSEFArKytOgdWuisnJyWDVxsZGsI\/2U1tbWwuW8wMBBBBIKpApzBRYCrLv37+7arUanPvt27fu6urKPXnyJJhv9WN8fDxYfHJyErzyAwEEEMgqkCnMwndYh4eHtTqOjo7cjx8\/3J07d9zU1FRteXRiYmLCnZ2d1QIwum4wp+k1AghkFcgUZnHvsEZGRtzY2FhTfQo4Bd309HTwkVTXytT0cbVpYxYggAACXQpkCrMuz1G3mQJOQad3ZktLS8E1s\/DaGYFWR8UMAggkEOh5mOna2vz8vFtYWHD6SKpad3d3g3dpuv6m63BaFja9a1ML53lFoIcCnMqQQM\/DrJ3N6empGxoacuF1uHA7fcupFs7zigACCLQSyBRm5+fnwTEbA0gL9Y3mxcWFJmkIIIDA\/y6QKczCWytmZmZqhYYX+PWNZvgxsrbyz4RuqNWNtaurq3\/mrv+vbzgvLy\/dwcHB9UKmEEAAgRYCrRZlCjNd\/9I9ZvoYqJDSCZ4\/f+50gf\/Tp0+abWq6PnZ8fOweP35cu7FWwTY3N+f29\/dr19GadmQBAgggECOQKcx0XN21rwv0L1++DC7iK9jevXtXdw\/Z9va2U9P2asvLy8F9Zpubm8E++lZzZ2fHbW1taTUNAQQQSCyQOcx0RgWaQkxN77D07kvLw6bwUgvn9ap5bR82gkwqNAQQSCuQS5ilPTn7\/RXgJwIIZBcgzLIbcgQEEPBAgDDzYBAoAQEEsgsQZtkNOUK\/CtAvUwKEmanholgEEGgnQJi1k2E5AgiYEiDMTA0XxSKAgHOtDQiz1i4sRQABYwKEmbEBo1wEEGgtQJi1dmEpAggYEyDMCh8wCkAAgTwECLM8FDkGAggULkCYFT4EFIAAAnkIEGZ5KHKMfhSgT8YECDNjA0a5CCDQWoAwa+3CUgQQMCZAmBkbMMpFYNAF2vWfMGsnw3IEEDAlQJiZGi6KRQCBdgKEWTsZliOAgCkBwqzg4eL0CCCQjwBhlo8jR0EAgYIFCLOCB4DTI4BAPgKEWT6OHKXfBOiPOQHCzNyQUTACCLQSIMxaqbAMAQTMCRBm5oaMghEYZIH2fSfM2tuwBgEEDAkQZoYGi1IRQKC9AGHW3oY1CCBgSIAwK3SwODkCCOQlQJjlJclxEECgUAHCrFB+To4AAnkJEGZ5SXKcfhKgLwYFCDODg0bJCCDQLECYNZuwBAEEDAoQZgYHjZIRGFSBuH4TZnE6rEMAATMChJmZoaJQBBCIEyDM4nRYhwACZgQIswKHilMjgEB+AoRZfpYcCQEEChQgzArE59QIIJCfAGGWnyVH6hcB+mFSgDAzOWwUjQACjQKEWaMI8wggYFKAMDM5bBSNwCAKxPeZMIv3YS0CCBgRIMyMDBRlIoBAvABhFu\/DWgQQMCJAmBU2UJwYAQTyFCDM8tTkWAggUJgAYVYYPSdGAIE8BQizPDU5Vj8I0AejAoWF2erqqqtUKrWmeaOGlI0AAh4IFBJmCq6nT5+6jY0NVyqV3M7OjtP84uKiBySUgAACFgV6HmZTU1PuwYMH7vj42O3u7gZmW1tbwfzDhw+DeX4ggAACjQKd5nseZmNjY25kZMR9+\/atrjbN37p1y83OztYtZwYBBBDoRqDnYTY5ORnUdX5+HrxGfwwNDblwfXQ50wgggEAngZ6HWaeCWD8YAvryZzB6Oni9LGpsvQ8zwfRjG\/Q+6Z\/4oBv0a\/81tkU0r8NM33TSSsE3vjjgYOl3YCDC7OTkJOjn+Ph48Br98fv3bxeujy5nGgEEEOgk0PN3ZhcXF+7q6srdu3evrjbNn52duWq1WrecGQR6KsDJzAr0PMyOjo7c\/v6+m56edrp5VnJ6vX37ttvb29MsDQEEEEgs0PMwU4W6SVZ3\/S8tLQWPM+n1w4cPtZtodWPtx48fg3W6SKppLdO+NP8F9MdJ4xY2zXeqent7uzbe4X6Meyc1P9drLNfX13teXCFhpl4q0KIXNDWv5QqtN2\/euF+\/fgUXvhV0Wv769Wu90DwXUHDp0bQkj6ppzIeHh125XA7GPPy9WFhYcHon73mXKS8ioBDTp67IopwmOx+msDBrV9qjR4\/cjRs3ah859cv8\/v17p6cDeHaznZofyxVKD1I8qhY+FXJ6eupHR6gisYDGXu+k5+bmEu+b1w7ehdnExIS7vLx0BwcHtT5qWl8azMzM1JYx4Z9AGEp6NC1aneb1x6jdo2p66kPfZH\/9+jW6G9NGBBRk+jSlxxT1jlyfqooo3bswu3nzZvARU+\/IGkG0rnEZ8\/4IKJRUTdJH1fRHanR01G1ubtaum+mvvP6R6Hg0vwX0b1WXBObn5wu9tcq7MPN72PKqjuNEBfRHSu\/M9Fdd18vC66T6a0+gRaWYjhMgzOJ0WNcTgeXlZadrLeF\/Ekp\/6XWdVNdOdQ21J0VwEvMChJn5IezPDuhJEL1b0zXU\/uwhvcpbwLsw+\/nzp9PX9K0+Xmhd3gAcLz8BBZCOZvhRNZVPMyrgXZjp63l9vLh\/\/36NVNP6puTw8LC2jAn\/BNI8qqY\/WrrYrxstoz0Kv0xgzKMqTMcJeBdmnz9\/Dm7NePbsmdMvupqm9dxmeE0lrkOsK05A17qSPqrWah\/dwrGysuIY8+LG0uKZvQsz\/XK\/evUqsNQjT2qa4QkAKfjf9CSHxkzfSOqxJL1GH1VTD\/QuTE3Tao376BYNBZm+GNB6GgLdCHgXZipagab7VvQ1vZqmtUzraP4LKJw0bmHTfLRqhZRadJm2CbfXa+P66LZM+yug\/+qN7jdbW1vreZFehlnPFTghAgiYFyDMzA8hHUAAAQkQZlLoceN0CCCQvwBhlr8pR0QAgQIE\/gMAAP\/\/1tG2pwAAAAZJREFUAwDv3LRcXpmANwAAAABJRU5ErkJggg==","height":123,"width":205}}
%---
%[output:33f7fb64]
%   data: {"dataType":"text","outputData":{"text":"FOS_tens = 4.55871","truncated":false}}
%---
%[output:9b286e82]
%   data: {"dataType":"text","outputData":{"text":"FOS_comp = 1.17687","truncated":false}}
%---
%[output:64edae7e]
%   data: {"dataType":"text","outputData":{"text":"FOS_shear = 3.80036","truncated":false}}
%---
%[output:7c8e3dbd]
%   data: {"dataType":"text","outputData":{"text":"FOS_glue = 2.98084","truncated":false}}
%---
%[output:988ecc3e]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK1 = 1.20461","truncated":false}}
%---
%[output:7d1b7f67]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK2 = 1.15191","truncated":false}}
%---
%[output:1758c2ed]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK3 = 1.00051","truncated":false}}
%---
%[output:374f941b]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK4 = 3.16823","truncated":false}}
%---
