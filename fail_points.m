%[text] Init
clear
clc
hold off %[output:190b8fb1]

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
    if (load_type == 0)
        train_load = load_factor * c.TRAIN_LOAD_1;
    elseif (load_type == 1)
        train_load = load_factor * c.TRAIN_LOAD_2_0;
    else
        train_load = load_factor * c.TRAIN_LOAD_2_1;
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
    top_glue_area = c.GLUE_TAB_breadth*c.STANDARD_WIDTH;
    bottom_glue_area = top_glue_area*c.IS_BOTTOM_TABS;
    areas = [c.TOP_WIDTH*t(x,1,2), web_area, web_area, c.BOTTOM_WIDTH*c.STANDARD_WIDTH, bottom_glue_area, bottom_glue_area, glue_area, glue_area];
    centroids = [height-.5*t(x,1,2), c.STANDARD_WIDTH + 0.5*(height - t(x,2,3)), c.STANDARD_WIDTH + 0.5*(height - t(x,2,3)), .5*c.STANDARD_WIDTH, 1.5*c.STANDARD_WIDTH, 1.5*c.STANDARD_WIDTH, height - (0.5*c.STANDARD_WIDTH + t(x,1,2)), height - (0.5*c.STANDARD_WIDTH + t(x,1,2))];
    
    centroid = sum(areas.*centroids)/sum(areas);
    distances = abs(centroids-centroid);
    
    parallel_axes = areas .* (distances.^2);
    Is = (1/12) * [c.TOP_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH c.BOTTOM_WIDTH c.GLUE_TAB_breadth*c.IS_BOTTOM_TABS c.GLUE_TAB_breadth*c.IS_BOTTOM_TABS c.GLUE_TAB_breadth c.GLUE_TAB_breadth] .* ([t(x,1,2) height-t(x,2,3) height-t(x,2,3) c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH c.STANDARD_WIDTH].^3);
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
for i = train_positions %[output:group:804cb804]
    %moments
    [bottom_bending_stress, top_bending_stress] = arrayfun(@(x) bending_stress(x, i),steps); %[output:5b7ebe88]
    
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

end %[output:group:804cb804]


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

if (do_FOS == 1)
    fprintf('TOTAL LOAD: %g\n', c.LOAD_FACTOR);


    % checking failures
    tensile_failure = 30;
    %disp('tensile failure');
    tensile_actual = max_bottom_bending_stress(3);
    %fprintf('max: %g MPa, actual: %g MPa\n', tensile_failure, tensile_actual);
    fprintf('FOS_tens = %g', tensile_failure/tensile_actual)
    
    compressive_failure = 6;
    %disp('compressive failure');
    compressive_actual = max_top_bending_stress(3); 
    %fprintf('max: %g MPa, actual: %g MPa\n', compressive_failure, compressive_actual);
    fprintf('FOS_comp = %g', compressive_failure/compressive_actual)
    
    shear_failure = 4;
    %disp('shear failure');
    central_shear_actual = max_central_shear_stress(3);
    % fprintf('max: %g MPa, web: %g MPa', shear_failure, central_shear_actual);
    fprintf('FOS_shear = %g', shear_failure/central_shear_actual)
    
    glue_shear_failure = 2;
    %disp('glue shear failure');
    average_glue_actual = (max_bottom_shear_stress(3) + max_top_shear_stress(3)) * .5;
    %fprintf('max: %g MPa, bottom: %g MPa, top: %g MPa\n', glue_shear_failure, max_bottom_shear_stress(3), max_top_shear_stress(3));
    fprintf('FOS_glue = %g', glue_shear_failure/average_glue_actual);
    
    % these are at the high moment location VVVV
    flange_bweb_buck_failure = standard_buckling(4,t(max_top_bending_stress(2),1,2),c.WEB_DIST);
    %disp('flange (between web) buckling failure')
    %fprintf('max: %g MPa, actual: %g MPa\n', flange_bweb_buck_failure, max_top_bending_stress(3));
    fprintf('FOS_BUCK1 = %g', flange_bweb_buck_failure/max_top_bending_stress(3));
    
    flange_tip_buck_failure = standard_buckling(0.425,t(max_top_bending_stress(2),1,2),.5*(100-c.WEB_DIST));
    %disp('flange (tip) buckling failure')
    %fprintf('max: %g MPa, actual: %g MPa\n', flange_tip_buck_failure, max_top_bending_stress(3));
    fprintf('FOS_BUCK2 = %g', flange_tip_buck_failure/max_top_bending_stress(3));
    
    web_bend_buck_failure = standard_buckling(6,c.STANDARD_WIDTH,.5*h(max_top_bending_stress(2),100,160));
    %disp('web buckling failure (bending)')
    %fprintf('max: %g MPa, actual: %g MPa\n', web_bend_buck_failure, bending_stress(max_top_bending_stress(2),max_top_bending_stress(1),(t(max_top_bending_stress(2),2,3)+h(max_top_bending_stress(2),100,160))/2));
    fprintf('FOS_BUCK3 = %g', web_bend_buck_failure/bending_stress(max_top_bending_stress(2),max_top_bending_stress(1),(t(max_top_bending_stress(2),2,3)+h(max_top_bending_stress(2),100,160))/2));
    
    
    web_shear_buck_failure = shear_buckling(5, c.STANDARD_WIDTH, h(max_central_shear_stress(2),100,160), c.PANEL_LENGTH);
    %disp('web buckling failure (shear)')
    %fprintf('max: %g MPa, actual: %g MPa\n', web_shear_buck_failure, max_central_shear_stress(3));
    fprintf('FOS_BUCK4 = %g', web_shear_buck_failure/max_central_shear_stress(3));
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":38.3}
%---
%[output:190b8fb1]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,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\/D\/ps2bZIRI0aEtT8bIYAAAggggIAdAjEMLtGr4JIlS2TGjBlSW1sreXl5UlpaKkOGDJGsrKywwktGRobZ\/\/Llyw3733fffbJ69Wp54IEHoldQjoQAAggggAACMRWwPrgMHz5cxo8fL9XV1bJ8+XLJzs6WxYsXS35+vvTs2VPmzp3bLFBaWpoJJ2fPng3af9euXZKUlCTTp09vdn9WIoAAAgggkBABTtqogPXBZfTo0SZgHDlyRMrLyxsqsXPnTqmpqZFBgwZJSkpKw\/LQmd69e0unTp3k1KlTQfsfPHhQrly5Iv379w\/dhfcIIIAAAgggYKmA9cGlT58+UldXZ4JHoOGJEydMcElOTpa+ffsGrgqa13By48YN0e20r4x\/ZWpqqnTo0EGuXr3qX8QrAggggEDTAqxBwAoB64NLjx49THCprKwMArt+\/brU19eb8KEhJGhlwBu9sqJXW7RPy49\/\/GPRjrpjx46Vb37zm2b\/vXv3BmzNLAIIIIAAAgjYLGB9cFE8DSgaVHQ+cKqqqhKfzyeBV1IC1+v8pUuXJDMzU44fPy5TpkwRDSq\/+MUvpFu3brJx40Z56aWXdDMmBBBwmgDlRQABTwo4IrhE0jL6yLQ+fTR06FBzu0mfSjp06JA55GOPPSazZs0y8y39o49h+6eWtmU9AggggAACCMRGwNHBpVevXuZ2T2NXY\/xc+tTRZz7zGXnjjTdkwYIF5qkkHRNmzZo15vHqRx99VIYNG+bfvMlXfTrJPzW5ESu8LEDdEUAAAQTiIGB9cLlw4YJ07NhRQjvg6u0hn8\/XaP+XQLd+\/fqZDrj6+HRgwNm\/f7+5fdSlSxfRJ5MC92EeAQQQQAABBOwUsD64nDlzxnTADX1secCAAeYx6YsXL0pFRUWzutpHRh+JbnYjt62kPggggAACCLhQwPrgov1RdLwWHYhO+6v422Dq1KkmuJSVlYkOLudfHvqqwUevqkyaNCmoE++4cePM6Ls6mq4+dRS6H+8RQAABBBBAwD6BeAWXNtf86NGjcvjwYdH+LOvWrRMdvn\/Dhg1mxNvz58\/L5s2bG449atQo2b17t5l0Xle8+OKL8t5774k+Ar1lyxZZuXKlrF27VlatWiVdu3Y1TxnpOXRbJgQQQAABBBCwW8D64KJ8+lRQbm6uuWWkjzQPHjxYTp48KZmZmUGj4eq2oZOOtrts2TITfnQQOv3Oo5EjR8r7778vv\/nNb0TDUOg+vEcAAQQQQMAuAUrjF3BEcNFOtRowJk+eLPpkT3p6uixcuFBKSkr89TCvxcXFMnHiRDPpvFl485\/Tp0+LPkk0YcIEs\/+DDz4oM2fOlG3btt1cy38IIIAAAggg4BQBRwQXp2BSTgQQQMArAtQTgUQJEFwSJc95EUAAAQQQQKDVAgSXVpOxAwII2CdAiRBAwCsCBBevtDT1RAABBBBAwAUCBBcXNCJVsE+AEiGAAAIIxEaA4BIbV46KAAIIIIAAAjEQILjEANW+Q1IiBBBAAAEE3CFAcHFHO1ILBBBAAAEEPCGQkODiCVkqiQACCCCAAAJRFyC4RJ2UAyKAAAIIIBBTAU8fnODi6ean8ggggAACCDhLgODirPaitAgggIB9ApQIgTgKEFziiM2pEEAAAQQQQCAyAYJLZH7sjQAC9glQIgQQcLEAwcXFjUvVEEAAAQQQcJsAwcVtLUp97BOgRAgggAACURMguESNkgMhgAACCCCAQKwFCC6xFrbv+JQIAQQQQAABxwoQXBzbdBQcAQQQQAAB7wkkPrh4z5waI4AAAggggEAbBQgubYRjNwQQQAABBGwQ8FoZCC5ea3HqiwACCCCAgIMFCC4ObjyKjgACCNgnQIkQiK0AwSW2vhwdAQQQQAABBKIoQHCJIiaHQgAB+wQoEQIIuEuA4OKu9qQ2CCCAAAIIuFqA4OLq5qVy9glQIgQQQACBSAQILpHosS8CCCCAAAIIxFWA4BJXbvtORokQQAABBBBwkgDBxUmtRVkRQAABBBDwuIBlwcXjrUH1EUAAAQQQQKBZAYJLszysRAABBBBAwEECHigqwcUDjUwVEUAAAQQQcIsAwcUtLUk9EEAAAfsEKBECURcguESdlAMigAACCCCAQKwECC6xkuW4CCBgnwAlQgABxwsQXBzfhFQAAQQQQAAB7wgQXLzT1tTUPgFKhAACCCDQSgGCSyvB2BwBBBBAAAEEEifgiODSvn17Wbp0qRQUFEhRUZEUFhZKTk6ODBw4MGy5adOmSW5urrz55ptm0nldFvYBvLAhdUQAAQQQQMByAUcElyVLlsiMGTOktrZW8vLypLS0VIYMGSJZWVlhhZfHH39cli9fLnfeeae8\/vrrcuDAAUlOTpZly5bJI488YnkTUTwEEEAAAQQQ8AvYHFxMGYcPHy7jx4+X6upqEz6ys7Nl8eLFkp+fLz179pS5c+ea7Zr6Z9iwYTJhwgS5fPmyPPPMM\/LUU0\/Jk08+KX\/84x\/NLrpOr+iYN\/yDAAIIIIAAAlYLWB9cRo8eLUlJSXLkyBEpLy9vwNy5c6fU1NTIoEGDJCUlpWF56MyoUaOke\/fu5krL\/v37G1br7ab\/\/Oc\/cvfdd0v\/\/v0bljODAAIIIICAOwTcWYt2tlerT58+UldXJ6dOnQoq6okTJ0xw0Vs+ffv2DVoX+Ob+++83t5iOHTsWuFjeeecdmTlzpnzjG98ICkRBG\/EGAQQQQAABBKwSsD649OjRwwSXysrKILjr169LfX29dOjQQVJTU4PWBb7x79+tWzfZtGmT6dh76NAh01dm\/vz5gZsyjwACCCAQQwEOjUA0BKwPLlpJDSgaVHQ+cKqqqhKfzydN9VHRqzVdunQx4eYHP\/iB6ROzd+9e82SSBpmFCxfKokWLAg\/JPAIIIIAAAghYLOCI4NJWvzvuuMMEm65du8qZM2dk3rx58vTTT5tHqzMzM+Xq1asyffr0sJ5M0sew\/VNby8N+CCBgkwBlQQABJwo4Orj06tXL3C5q7GqMNsbFixdN\/5Zr166ZR6C1M68u10k76p4+fVruuusuGTp0qC5qdkpLSxP\/1OyGrEQAAQQQQACBmAlYH1wuXLggHTt2lNAOuHp7yOfzNdr\/xa916dIlc1VF31+5ckVfgiYNMj6fr8lbTUEb8waBGAtweAQQQACBlgWsDy56i0c74IY+sjxgwABJSkoSvapSUVHRZE39+4c+Mq3BR8eB0asxOkZMkwdgBQIIIIAAAghYI2B9cNEngPTKiA5EFzjE\/9SpU01wKSsrk7NnzzYJevDgQdGrLQ8++GBQX5aHHnpIevfubQa2O378eJP7e3cFNUcAAQQQQMA+AeuDy9GjR+Xw4cOi\/VnWrVsnGRkZsmHDBtOp9vz587J58+YGVR1sbvfu3aKTzuuKffv2me8m0qsr\/v31Vb8CQK\/kGob7pwAAEABJREFU7Nixo9ngo8dgQgABBBBAAAE7BKwPLsqk30mUm5trHmueMmWKDB48WE6ePCn6ZFDgaLq6bWPTmjVr5E9\/+pNZpVdaRowYIefOnZO1a9fK1q1bzXL+QQABBBBAAAH7BRwRXPSpIb1KMnnyZPNkT3p6uugYLCUlJUHCxcXFMnHiRDPpvH+l7v\/888+bqzRjxowRvW00e\/ZsefXVV\/2b8IoAAggggICbBVxTN0cEF9doUxEEEEAAAQQQiEiA4BIRHzsjgAACCLRJgJ0QaKMAwaWNcOyGAAIIIIAAAvEXILjE35wzIoCAfQKUCAEEHCJAcHFIQ1FMBBBAAAEEEBAhuPApQMBGAcqEAAIIINCoAMGlURYWIoAAAggggICNAgQXG1vFvjJRIgQQQAABBKwQILhY0QwUAgEEEEAAAQTCEXBmcAmnZmyDAAIIIIAAAq4TILi4rkmpEAIIIIAAAs0LOHktwcXJrUfZEUAAAQQQ8JgAwcVjDU51EUAAAfsEKBEC4QsQXMK3YksEEEAAAQQQSLAAwSXBDcDpEUDAPgFKhAAC9goQXOxtG0qGAAIIIIAAAiECBJcQEN4iYJ8AJUIAAQQQ8AsQXPwSvCKAAAIIIICA9QIEF+ubyL4CUiIEEEAAAQQSJUBwSZQ850UAAQQQQACBVgu4ILi0us7sgAACCCCAAAIOFSC4OLThKDYCCCCAAAJREXDYQQguDmswiosAAggggICXBQguXm596o4AAgjYJ0CJEGhWgODSLA8rEUAAAQQQQMAmAYKLTa1BWRBAwD4BSoQAAlYJEFysag4KgwACCCCAAALNCRBcmtNhHQL2CVAiBBBAwNMCBBdPNz+VRwABBBBAwFkCBBdntZd9paVECCCAAAIIxFGA4BJHbE6FAAIIIIAAApEJuC24RKbB3ggggAACCCBgtQDBxermoXAIIIAAAgjEU8D+cxFc7G8jSogAAggggAACtwQILrcgeEEAAQQQsE+AEiEQKkBwCRXhPQIIIIAAAghYK0BwsbZpKBgCCNgnQIkQQCDRAgSXRLcA50cAAQQQQACBsAUcEVzat28vS5culYKCAikqKpLCwkLJycmRgQMHhl3RwA1Xrlwphw4dkscffzxwMfMIOE6AAiOAAAJeE3BEcFmyZInMmDFDamtrJS8vT0pLS2XIkCGSlZXV6vDy8MMPy8SJE8Xn83mtrakvAggggAACjhewPrgMHz5cxo8fL9XV1bJ8+XLJzs6WxYsXS35+vvTs2VPmzp0bdiP06tVLvvWtb0mnTp3C3ocNWyPAtggggAACCMRWwPrgMnr0aElKSpIjR45IeXl5g8bOnTulpqZGBg0aJCkpKQ3Lm5vRKzcado4dO9bcZqxDAAEEEEAAAUsFrA8uffr0kbq6Ojl16lQQ4YkTJ0xwSU5Olr59+wat878JfJ0zZ46MHDlSDh48KCdPngxcxTwCCCCAAAIIOETA+uDSo0cPE1wqKyuDSK9fvy719fXSoUMHSU1NDVoX+kY78c6cOVPOnz8vGzZsCF3NewQQQAABBBC4XcDKJdYHF1XTgKJBRecDp6qqKtPJVp86ClweOK\/rFi1aJN27d5ctW7aI7hO4nnkEEEAAAQQQcI6AI4JLJJzf\/va3zS2i3bt3y44dOyI5FPsigAACCCRSgHMjcFPA0cFFnxJq6mrMzbrJAw88ILNmzZJ333034ltEOn6Mf9JjMyGAAAIIIIBA\/AWsDy4XLlyQjh073tYBV28B+Xy+Rvu\/+BnHjBljbhH1799fdu3aZQav0\/Chj0TrNvqqg9lpuNH3zU1paWnin5rbjnUIIOAZASqKAAIJELA+uJw5c8Z0wNXwEegzYMAASUpKkosXL0pFRUXgqob5o0ePyvbt22+bdLlupK+vvPKKHD9+XN8yIYAAAggggIDlAtYHFx2aX8dr0YHo9Okgv+fUqVNNcCkrK5OzZ8\/6Fwe96tWVdevWSejkHw9GX5977jkpKSkJ2o83CDhSgEIjgAACHhCwPrjoVZHDhw+L9mfRAJKRkWH6q0yfPt083rx58+aGZho1apRoJ1yddL5hBTMIIIAAAggg4AoB64OLKut3EuXm5ppbRlOmTJHBgwebQeQyMzODRtPVbZmsEaAgCCCAAAIIRF3AEcFFx3DRqy2TJ082HWTT09Nl4cKFt93iKS4uNl+gqF+iqPNNaa1fv94cR1+b2oblCCCAAAIIIGCfgCOCS1TYOAgCCCCAAAIIOF6A4OL4JqQCCCCAAAIIxF7AljMQXGxpCcqBAAIIIIAAAi0KEFxaJGIDBBBAAAH7BCiRVwUILl5teeqNAAIIIICAAwUILg5sNIqMAAL2CVAiBBCIjwDBJT7OnAUBBBBAAAEEoiBAcIkCIodAwD4BSoQAAgi4U4Dg4s52pVYIIIAAAgi4UoDg4spmta9SlAgBBBBAAIFoCBBcoqHIMRBAAAEEEEAgLgIeDS5xseUkCCCAAAIIIBBlAYJLlEE5HAIIIIAAAq4XSGAFCS4JxOfUCCCAAAIIINA6AYJL67zYGgEEEEDAPgFK5CEBgouHGpuqIoAAAggg4HQBgovTW5DyI4CAfQKUCAEEYiZAcIkZLQdGAAEEEEAAgWgLEFyiLcrxELBPgBIhgAACrhEguLimKakIAggggAAC7hcguLi\/je2rISVCAAEEEECgjQIElzbCsRsCCCCAAAIIxF+A4CISf3XOiAACCCCAAAJtEiC4tImNnRBAAAEEEEDgI4H4\/ktwia83Z0MAAQQQQACBCAQILhHgsSsCCCCAgH0ClMjdAgQXd7cvtUMAAQQQQMBVAgQXVzUnlUEAAfsEKBECCERTgOASTU2OhQACCCCAAAIxFSC4xJSXgyNgnwAlQgABBJwsQHBxcutRdgQQQAABBDwmQHDxWIPbV11KhAACCCCAQPgCBJfwrdgSAQQQQAABBBIsQHAJaQDeIoAAAggggIC9AgQXe9uGkiGAAAIIIOA0gZiXl+ASc2JOgAACCCCAAALREiC4REuS4yCAAAII2CdAiVwnQHBxXZNSIQQQQAABBNwrQHBxb9tSMwQQsE+AEiGAQIQCjggu7du3l6VLl0pBQYEUFRVJYWGh5OTkyMCBA8Oqfq9evSQ7O1v27Nlj9j9w4IC8\/PLLMm3atLD2ZyMEEEAAAQQQsEPAEcFlyZIlMmPGDKmtrZW8vDwpLS2VIUOGSFZWVovh5d5775X169fL2LFj5dy5c2b\/t956S+6++25Zvny5PProo3a0BKVAIBECnBMBBBBwmID1wWX48OEyfvx4qa6uNkFDr5wsXrxY8vPzpWfPnjJ37txmyR966CFJSUmRQ4cOyYIFC8yVF716o6Hn2rVrMnXqVNErMs0ehJUIIIAAAgggYIWA9cFl9OjRkpSUJEeOHJHy8vIGtJ07d0pNTY0MGjTIBJOGFSEz\/fr1M1dq9CrL9evXG9bu27dPqqqqzLH79OnTsJyZhApwcgQQQAABBJoVsD64aKioq6uTU6dOBVXkxIkTJrgkJydL3759g9YFvlm5cqW5YrNt27bAxXLPPfdIp06dgpbxBgEEEEAAAQTsFrA+uPTo0UM0uFRWVgZJ6tWT+vp66dChg6SmpgatC+eN3n5KuXkLSa+6lJWVNb4LSxFAAAEEEEDAKgHrg4tqaUDRoKLzgZOGDp\/PJ\/rUUeDylubHjRtn+sbocXft2iWXLl1qaRfWI4AAAggggEArBWKxuSOCSzQrPmLECHniiSeka9eupoPv1q1bo3l4joUAAggggAACMRRoF8Njx\/zQ+jSQXjVp7GpMYyefNGmSrF692vRv2bFjh\/zqV79qbLNGl+n4Mf6p0Q1YiAACCCBguQDFc4OA9cHlwoUL0rFjx9s64OrtIZ\/P12j\/l8YaRh+bXrFihXTu3FlefPFFWbt2rYQbePR4aWlp4p\/0PRMCCCCAAAIIxF\/A+uBy5swZ0wG3f\/\/+QToDBgwQfUz64sWLUlFREbQu9M2cOXNk0aJF8uGHH5rB6DZu3Bi6Ce8RQACBuAtwQgQQaL2A9cFFB47T8Vp0ILrAIf514DgNLvpE0NmzZ5usuXbEnTdvnnzwwQfm1pAO9d\/kxqxAAAEEEEAAAasFrA8uR48elcOHD5vRbdetWycZGRmyYcMGmT59upw\/f142b97cADxq1CjZvXu3mXRebyfNnj1bunfvbq62fO1rX5NNmzYFTfp1ADqIXcNBmEHAswJUHAEEELBfwPrgooQ6PH9ubq65ZTRlyhQZPHiwnDx5UjIzM4NG09VtAycdmE478OoyDS\/6\/Uahk4aWbt266SZMCCCAAAIIIGC5gCOCi3ai1astkydPNh1k09PTZeHChVJSUhLEW1xcLBMnTjSTzv\/73\/+Wr371q2Yff8fa0FfdXrcNOhBvrBCgEAgggAACCIQKOCK4hBaa9wgggAACCCDgTQGCS9jtzoYIIIAAAgggkGgBgkuiW4DzI4AAAggg4AWBKNWR4BIlSA6DAAIIIIAAArEXILjE3pgzIIAAAgjYJ0CJHCpAcHFow1FsBBBAAAEEvChAcPFiq1NnBBCwT4ASIYBAWAIEl7CY2AgBBBBAAAEEbBAguNjQCpQBAfsEKBECCCBgpQDBxcpmoVAIIIAAAggg0JgAwaUxFZbZJ0CJEEAAAQQQuClAcLmJwH8IIIAAAggg4AwBgkvb2om9EEAAAQQQQCABAgSXBKBzSgQQQAABBLwt0PbaE1zabseeCCCAAAIIIBBnAYJLnME5HQIIIICAfQKUyDkCBBfntBUlRQABBBBAwPMCBBfPfwQAQAAB+wQoEQIINCVAcGlKhuUIIIAAAgggYJ0AwcW6JqFACNgnQIkQQAABWwQILra0BOVAAAEEEEAAgRYFCC4tErGBfQKUCAEEEEDAqwIEF6+2PPVGAAEEEEDAgQIElyg0GodAAAEEEEAAgfgIEFzi48xZEEAAAQQQQKBxgVYtJbi0iouNEUAAAQQQQCCRAgSXROpzbgQQQAAB+wQokdUCBBerm4fCIYAAAggggECgAMElUIN5BBBAwD4BSoQAAgECBJcADGYRQAABBBBAwG4Bgovd7UPpELBPgBIhgAACCRQguCQQn1MjgAACCCCAQOsECC6t82Jr+wQoEQIIIICAhwQILh5qbKqKAAIIIICA0wUILtFuQY6HAAIIIIAAAjETILjEjJYDI4AAAggggEBrBVranuDSkhDrEUAAAQQQQMAaAYKLNU1BQRBAAAEE7BOgRLYJEFxsaxHKgwACCCCAAAJNCngiuLRv316WLl0qBQUFUlRUJIWFhZKTkyMDBw5sEoYVCCCAgI0ClAkBrwt4IrgsWbJEZsyYIbW1tZKXlyelpaUyZMgQycrKIrx4\/f8B1B8BBBBAwFECrg8uw4cPl\/Hjx0t1dbUsX75csrOzZfHixZKfny89e\/aUuXPnOqrBKCwCdglQGgQQQCC+Aq4PLqNHj5akpCQ5cuSIlBcMsJQAAAvcSURBVJeXN+ju3LlTampqZNCgQZKSktKwnBkEEEAAAQQQsFfA9cGlT58+UldXJ6dOnQpqhRMnTpjgkpycLH379g1ax5v4CGh\/o2ifieOJ6ceFQ2wE+MziGhuB2BzVrZ9X1weXHj16mOBSWVkZ9Mm4fv261NfXS4cOHSQ1NTVoHW8QQAABBBBAwE4B1wcXZdeAokFF5wOnqqoq8fl8ok8dBS6P3jxHQgABBBBAAIFoCngiuEQDTC+5MRWZ2xDRctB2idaxOM7HbYPrxxbR\/lxgGxtbXGPnqraOnhopvKeDS69evcztosauxgRapaWlCRMGfAb4DPAZ4DPgtM9A4O8yt8y7PrhcuHBBOnbseFsHXL095PP5Gu3\/4pbGpR4IIIAAAlEV4GAWCLg+uJw5c8Z0wO3fv38Q94ABAyQpKUkuXrwoFRUVQet4gwACCCCAAAJ2Crg+uBw6dMg89qwD0QUO8T916lQTXMrKyuTs2bN2tg6lQgABBJoTYB0CHhRwfXA5evSoHD58WLQ\/y7p16yQjI0M2bNgg06dPl\/Pnz8vmzZs92OxUGQEEEEAAAWcKuD64aLPodxLl5uaaW0ZTpkyRwYMHy8mTJyUzMzNoNF3dlgkBBNoswI4IIIBAzAU8EVz0qSG92jJ58mTzdFB6erosXLhQSkpKYg7MCRBAAAEEEEAgegKeCC7R4+JIjhKgsAgggAACrhMguLiuSakQAggggAAC7hUguMSvbTkTAggggAACCEQoQHBpAlD7w2zbtk3efPNNM2nn3mnTpjWxNYv9ApG46aCA3\/nOdyQ\/P9+Y66Psr732mqxYsUI6d+7sP4VnXyOxDUWbNGmS7N69W1544YXQVZ57H6mrDrOQk5MjhYWF5isx9uzZw2f21qcoUlv9mas\/e\/0\/h\/Py8mT+\/Pm3js5LSwL6MzU7O1u2b98u9957b0ubO2D9R0UkuHzkEPTvuHHj5IknnpCePXvKgQMH5PXXX5c777xTli1bJnPmzAnaljcfC0Tq9rOf\/Uwee+wxueOOO2Tv3r1SUFAgtbW1MmPGDHnmmWdE\/0\/48dm8NRepbaCWDg2gzl27dg1c7Mn5SF3HjBkjzz33nAwZMkRKS0tFf7FevnzZfGZ16AVPot6qdKS2jzzyiPmZm5yc3PBzWP+A0T9uvvvd7946Cy9NCegAqz\/\/+c9l7Nix4vP5mtrMkcsJLiHNpr8cNZx06dJFNm7cKE8++aQ89dRT5hfnBx98YH4g6Q\/+kN08\/zZSNx0gcNiwYWYwwB\/+8IdmvJ2nn35a5s2bJ++88458\/vOfl6985SuedI7UNhRt8eLF8ulPf9p8T1foOi+9j9RV9589e7ZoANyxY4eoq\/51+5Of\/ET0q0b086yfay+Z+uuqNpH8HNX9degKn88X9HP42WefNX\/MjB8\/XlJSUvynS9irjSdWu7lz55qrqaNHj5Z27dz3a959NYrwkzRixAhzSa2yslJeffXVhqPt37\/fjPmiV2G+8IUvNCxn5iOBSN30Kxk6dOhgjMvLyz866M1\/a2pq5NixY9KpU6fbvm\/q5mpP\/BepbSCS\/hWrf4H985\/\/FL0yELjOa\/ORun72s5+V++67T06fPi3PP\/98A98\/\/vEPc\/VFrw7oV4s0rPDQTKS2vXv3lm7dusl\/\/\/tfM4Con27fvn1SVVUlehWmb9++\/sW8Bgh8\/etfF70i1aNHD\/PZrK6uDljrjlmCS0g79uvXz\/yS1O84unTpUtBa\/QH1iU98wgSboBW8kUjdtD\/RxIkTZeXKlbdp6m262xZ6aEGktn4q7YuhVwh0xOiXX37Zv9izr5G6Dho0SPTK7PHjxyX0Z4V+jvVWydatW+Poa8+pIrW9evWq6PhbGv70j0V\/zTTQqHldXZ1cu3bNv5jXAIH6+npz5fq3v\/2t\/PSnP3WlU7uA+jJ7U+Cee+6Rjh07mq8DuPk26D\/9P4su+NSnPqUvTAECsXLTX7af+9znzNWBt99+O+CM3pmNhq1ePtZ+LUlJSbJlyxb53\/\/+5x3AJmoaqavur\/2x3n\/\/fVmzZo1op9yioiLTP0vfq3UTp3b9YrWJ5Oeofn+cdsj9v\/\/7P\/n+978v+nNAb9Fr30O9RaRXtf72t7+53rEtFXzppZdE\/0DRr7Px\/85qy3Fs3ofg0kTrNNbg586dM+nV53NXR6cmCNq0OJpu+oNfnyjSH1T6nVPaUbpNhXLJTpHY6g+yL37xi+ZpLe2PEQ8Sp5yjra76B8yNGzdEn3zR229\/\/\/vfZdeuXXLlyhXRPhj6VSMaGJ3iEItyttVWy\/K73\/3OdHbu06eP6a+hTxeNHDlSDh48KNr\/Tbdh8qYAwcWb7W59rTW06GVO\/V4pfVpDOz3qpWPrC25hAbWT6KxZs0T7bf3yl7+0sITOLJLP5zNXZ7XzY2ZmpixdutT8QtUO5WVlZeZJIw2MzqxdYkutgU+fynr44YdNENRH9zUUan+NL33pS6bzvm6T2FJy9kQJtEvUiZ143k9+8pPmB5XeQ3Ri+RNV5ta66SVh\/W6pUaNGmU6O+lSXdtKNrPzu3LslW\/3hrpfata\/ACy+8IDiG9zloyVWP4rfUzuTaeV+X6aTL9ZaR2g8dOlQXMQUIhGOrTxDqo+b6dFbgU4YLFiyQf\/3rX6JPy+h8wGGZ9ZAAwSWksTXRa6ev1NTUkDUi+tSLLnzvvff0hSlAIFpu+oP+17\/+teiVluLiYvNXrD5FEHAqz81GYqtPwOmTL\/rI7urVq80AafpLVcce0WXad0Df6xUtr8FG4qpW2rdF\/4jRW0P6PnDSzrp6G8nn8+Zt5Uht9YkhDds6CKUGQ7+thkLtS6TuXn1iy2\/h5dd2Xq58Y3XXJ4d00DO9r6qP4wVuoz3ltbe7jisSuLwt827bJxpu+ktUL7nrX2Q6AN3y5cu5QnDzgxKJrT4d98orr5iRM3X0TP+kl931c66hUJe98cYbN8\/krf8icVUptdWxnfSpF726osv8k\/bL0j909Betf5mXXiO19VtpB1\/\/PK8I+AUILn6JW69vvfWWGfBMO97p5cpbi0UfbdRfrPooqY4r4l\/O60cCkbppnxbtiKu\/BHSYf706QJ+WyG01mGgnR731Fjj99a9\/Fe04qU8X6fLAMYs+Oqv7\/430M6udRN99913RMYh0fBy\/mN7q1I7QeiVGO+z6l3vpNVLbiooKM9CcDuCnP3f9dvpzYsKECWZ0bQ1H\/uW8ekvgVnDxVqWbq63+stTvytEf6t\/73vdEf6jrUPSrVq0SfTRPh\/TWXwbNHcOL61rjpn1XtLOdTjqvXtp5VC\/9fvjhh2ZQr9\/\/\/veyadOmoGnmzJm6qeemSG09BxZmhSN11dtBejUr8GeFdij9wx\/+IHp1Vp+E0894mMVx1WaR2v7lL38xA8\/pH5B661h\/BqutDvSnt5G1n8uf\/\/xnV5lRmfAFCC6NWOlfnxpY9OqK\/uX05S9\/2fRs1wF9vDqgVCNMty2KxE3\/qtJL6zpC7v3332+eyNDvfwmc9IfYbSf1yIJIbD1C1KZqRuqqwUUfzdXbRnp1QL9UUMd20QH+dLn+Am9TwVywUyS26qad8v1jkejPYLW96667REONPsFl3W04F7SZU6pAcGmipfQL\/vQqgPZs10m\/6E8H9mlicxbfEgjHTTvd6ii5Oum87qpfYJmWlibNTevXr9dNPTu11bYxMHVXf57MEInUVW8ZzZ8\/X9LT083TLnqLWf\/w0VtFjdl7aVkkthpe9I\/F6dOni\/4M1ieJJk2aJHr1hdAS3qdI+2PqlWqddD68vezfiuBifxtRQgQQQKC1AmyPgGsFCC6ubVoqhgACCCCAgPsECC7ua1NqhIB9ApQIAQQQiJIAwSVKkBwGAQQQQAABBGIvQHCJvTFnsE+AEiGAAAIIOFSA4OLQhqPYCCCAAAIIeFGA4GJDq1MGBBBAAAEEEAhLgOASFhMbIYAAAggggIANAo0FFxvKRRkQQAABBBBAAIHbBAgut5GwAAEEEEAAgUgE2DeWAgSXWOpybAQQQAABBBCIqgDBJaqcHAwBBBCwT4ASIeAmgf8HAAD\/\/w8z2JUAAAAGSURBVAMA1qoiRLexljQAAAAASUVORK5CYII=","height":224,"width":372}}
%---
%[output:5b7ebe88]
%   data: {"dataType":"error","outputData":{"errorType":"runtime","text":"Unrecognized field name \"TRAIN_LOAD_2\".\n\nError in <a href=\"matlab:matlab.lang.internal.introspective.errorDocCallback('fail_points>shear_and_moment', 'C:\\Users\\Ender\\Documents\\Fall '26\\CIV102\\Bridge Project\\matlab_analysis\\fail_points.m', 37)\" style=\"font-weight:bold\">fail_points>shear_and_moment<\/a> (<a href=\"matlab: opentoline('C:\\Users\\Ender\\Documents\\Fall '26\\CIV102\\Bridge Project\\matlab_analysis\\fail_points.m',37,0)\">line 37<\/a>)\n        train_load = load_factor * c.TRAIN_LOAD_2;\n\nError in <a href=\"matlab:matlab.lang.internal.introspective.errorDocCallback('fail_points>bending_stress', 'C:\\Users\\Ender\\Documents\\Fall '26\\CIV102\\Bridge Project\\matlab_analysis\\fail_points.m', 127)\" style=\"font-weight:bold\">fail_points>bending_stress<\/a> (<a href=\"matlab: opentoline('C:\\Users\\Ender\\Documents\\Fall '26\\CIV102\\Bridge Project\\matlab_analysis\\fail_points.m',127,0)\">line 127<\/a>)\n    [~,M] = shear_and_moment(x, train_position);\n\nError in <a href=\"matlab:matlab.lang.internal.introspective.errorDocCallback('fail_points>@(x)bending_stress(x,i)', 'C:\\Users\\Ender\\Documents\\Fall '26\\CIV102\\Bridge Project\\matlab_analysis\\fail_points.m', 224)\" style=\"font-weight:bold\">fail_points>@(x)bending_stress(x,i)<\/a> (<a href=\"matlab: opentoline('C:\\Users\\Ender\\Documents\\Fall '26\\CIV102\\Bridge Project\\matlab_analysis\\fail_points.m',224,0)\">line 224<\/a>)\n    [bottom_bending_stress, top_bending_stress] = arrayfun(@(x) bending_stress(x, i),steps);"}}
%---
