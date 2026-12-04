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

if (do_FOS == 1) %[output:group:34d0b084]
    fprintf('TOTAL LOAD: %g\n', c.LOAD_FACTOR); %[output:51849e58]


    % checking failures
    tensile_failure = 30;
    %disp('tensile failure');
    tensile_actual = max_bottom_bending_stress(3);
    %fprintf('max: %g MPa, actual: %g MPa\n', tensile_failure, tensile_actual);
    fprintf('FOS_tens = %g', tensile_failure/tensile_actual) %[output:8920d87a]
    
    compressive_failure = 6;
    %disp('compressive failure');
    compressive_actual = max_top_bending_stress(3); 
    %fprintf('max: %g MPa, actual: %g MPa\n', compressive_failure, compressive_actual);
    fprintf('FOS_comp = %g', compressive_failure/compressive_actual) %[output:5eeedf73]
    
    shear_failure = 4;
    %disp('shear failure');
    central_shear_actual = max_central_shear_stress(3);
    % fprintf('max: %g MPa, web: %g MPa', shear_failure, central_shear_actual);
    fprintf('FOS_shear = %g', shear_failure/central_shear_actual) %[output:6ba06daa]
    
    glue_shear_failure = 2;
    %disp('glue shear failure');
    average_glue_actual = (max_bottom_shear_stress(3) + max_top_shear_stress(3)) * .5;
    %fprintf('max: %g MPa, bottom: %g MPa, top: %g MPa\n', glue_shear_failure, max_bottom_shear_stress(3), max_top_shear_stress(3));
    fprintf('FOS_glue = %g', glue_shear_failure/average_glue_actual); %[output:63973257]
    
    % these are at the high moment location VVVV
    flange_bweb_buck_failure = standard_buckling(4,t(max_top_bending_stress(2),1,2),c.WEB_DIST);
    %disp('flange (between web) buckling failure')
    %fprintf('max: %g MPa, actual: %g MPa\n', flange_bweb_buck_failure, max_top_bending_stress(3));
    fprintf('FOS_BUCK1 = %g', flange_bweb_buck_failure/max_top_bending_stress(3)); %[output:1e5fc3ce]
    
    flange_tip_buck_failure = standard_buckling(0.425,t(max_top_bending_stress(2),1,2),.5*(100-c.WEB_DIST));
    %disp('flange (tip) buckling failure')
    %fprintf('max: %g MPa, actual: %g MPa\n', flange_tip_buck_failure, max_top_bending_stress(3));
    fprintf('FOS_BUCK2 = %g', flange_tip_buck_failure/max_top_bending_stress(3)); %[output:8c875f30]
    
    web_bend_buck_failure = standard_buckling(6,c.STANDARD_WIDTH,.5*h(max_top_bending_stress(2),100,160));
    %disp('web buckling failure (bending)')
    %fprintf('max: %g MPa, actual: %g MPa\n', web_bend_buck_failure, bending_stress(max_top_bending_stress(2),max_top_bending_stress(1),(t(max_top_bending_stress(2),2,3)+h(max_top_bending_stress(2),100,160))/2));
    fprintf('FOS_BUCK3 = %g', web_bend_buck_failure/bending_stress(max_top_bending_stress(2),max_top_bending_stress(1),(t(max_top_bending_stress(2),2,3)+h(max_top_bending_stress(2),100,160))/2)); %[output:3200f731]
    
    
    web_shear_buck_failure = shear_buckling(5, c.STANDARD_WIDTH, h(max_central_shear_stress(2),100,160), c.PANEL_LENGTH);
    %disp('web buckling failure (shear)')
    %fprintf('max: %g MPa, actual: %g MPa\n', web_shear_buck_failure, max_central_shear_stress(3));
    fprintf('FOS_BUCK4 = %g', web_shear_buck_failure/max_central_shear_stress(3)); %[output:90d0f8db]
end %[output:group:34d0b084]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":38.3}
%---
%[output:190b8fb1]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAA0gAAAH6CAYAAAA9emyMAAAQAElEQVR4AezdC7RV5X0g8D8BBMQAEiQCCQZIScykxomEFCKPpmQWZaxRqSQkxRmUaV1NMyZgG1mxTOrYYhN1YTNDHKqZZakFqejSMsRJSIaHgcRXk2lGU5QQSPFBgQBVAgIy+e+Gm3sv98K5r3PP48fy3LP399rf9\/u2997\/3ft8+02DBw8+4cXAOeAccA44B5wDzgHngHPAOeAccA4MPvGm8I9AzQoYGAECBAgQIECAAIG2CQiQ2ualNAECBCpDQC8IECBAgACBLhEQIHUJq0YJECBAgACB9gqoR4AAge4UECB1p75jEyBAgAABAgQI1JOAsVaBgACpCiZJFwkQIECAAAECBAgQKI+AAKm9zuoRIECAAAECBAgQIFBzAgKkmptSAyLQcQEtECBAgAABAgTqVUCAVK8zb9wECBCoTwGjJkCAAAECpxUQIJ2WRyYBAgQIECBAoFoE9JMAgc4QECB1hqI2CBAgQIAAAQIECBDoOoEytixAKiO2QxEgQIAAAQIECBAgUNkCAqTKnp9a7J0xESBAgAABAgQIEKhYAQFSxU6NjhEgUH0CekyAAAECBAhUu4AAqdpnUP8JECBAgEA5BByDAAECdSIgQKqTiTZMAgQIECBAgACBlgWkEmgsIEBqrGGbAAECBAgQIECAAIG6FqixAKmu59LgCRAgQIAAAQIECBDooIAAqYOAqhMom4ADESBAgAABAgQIdLmAAKnLiR2AAAECBM4kIJ8AAQIECFSKgACpUmZCPwgQIECAAIFaFDAmAgSqTECAVGUTprsECBAgQIAAAQIEKkOgNnshQKrNeTUqAgQIECBAgAABAgTaISBAagdaLVYxJgIECBAgQIAAAQIEIgRIzgICBGpdwPgIECBAgAABAiULCJBKplKQAAECBAhUmoD+ECBAgEBnCwiQOltUewQIECBAgAABAh0X0AKBbhIQIHUTvMMSIECAAAECBAgQIFB5AuUIkCpv1HpEgAABAgQIECBAgACBFgQESC2gSCJQuoCSBAgQIECAAAECtSQgQOrG2Xz\/+98fa9eujdtuu60be+HQBAgQaEVAMgECBAgQqEMBAVI3TfqgQYPiU5\/6VJx77rnd1AOHJUCAAAEC9Stg5AQIEGhNQIDUmkwXpg8bNiwWL14cF154YRceRdMECBAgQIAAAQJ1KGDIHRQQIHUQsK3VL7vssrj77rvjfe97X+zZsyf8I0CAAAECBAgQIECgcgQESGWci1GjRsXcuXOL2+q+9a1vxTe\/+c3TH10uAQIECBAgQIAAAQJlFRAglZU74pVXXokvfvGLcfPNN8cbb7xR5qM7HIHKEdATAgQIECBAgEAlCgiQyjgr27dvj9\/\/\/d+PNWvWlPGoDkWAAAECZRZwOAIECBCoYgEBUhVPnq4TIECAAAECBMor4GgEal9AgFSFc7xly5Zo6VWFQ9FlAgQIECBAgAABApUh8IteCJB+AVFtbxMmTIjmr2obg\/4SIECAAAECBAgQqDQBAVKlzYj+dIaANggQIECAAAECBAi0S0CA1C42lQgQINBdAo5LgAABAgQIdKWAAKkrdbVNgAABAgQIlC6gJAECBCpAQIBUAZOgCwQIECBAgAABArUtYHTVIyBAqp650lMCBAgQIECAAAECBLpYQIDUZuDOq\/DlL3+5WInupptu6rxGtUSAAAECBAgQIECAQLsFBEjtplORQA0KGBIBAgQIECBAoM4FBEh1fgIYPgECBOpFwDgJECBAgEApAgKkUpSUIUCAAAECBAhUroCeESDQiQICpE7E1BQBAgQIECBAgAABAp0pUP62BEjlN3dEAgQIECBAgAABAgQqVECAVKETU4vdMiYCBAgQIECAAAEClS4gQKr0GdI\/AgSqQUAfCRAgQIAAgRoRECDVyEQaBgECBAgQ6BoBrRIgQKC+BARI9TXfRkuAAAECBAgQIHBSwDuBFgQESC2gSCJAgAABAgQIECBAoD4FaiVAqs\/ZM2oCBAgQIECAAAECBDpVQIDUqZwaI9AVAtokQIAAAQIECBAol4AAqVzSjkOAAAECpwpIIUCAAAECFSYgQKqwCdEdAgQIECBAoDYEjIIAgeoUECBV57zpNQECBAgQIECAAIHuEqjp4wqQanp6DY4AAQIECBAgQIAAgbYICJDaolWLZY2JAAECBAgQIECAAIEGAQFSA4UNAgRqTcB4CBAgQIAAAQJtFRAgtVVMeQIECBAg0P0CekCAAAECXSQgQOoiWM0SIECAAAECBAi0R0AdAt0rIEDqXn9HJ0CAAAECBAgQIECgggS6NECqoHHqCgECBAgQIECAAAECBM4oIEA6I5ECBFoUkEiAAAECBAgQIFCDAgKkGpxUQyJAgEDHBNQmQIAAAQL1KyBAqt+5N3ICBAgQIFB\/AkZMgACBMwgIkM4A1Di7V69eMW\/evFi7dm1s3rw5Nm7cGMuXL49JkyY1Lnba7bFjx8ZXvvKV2LBhQ2zZsiXWrVsX\/\/W\/\/tcYNGjQaevJJECAAAECBAgQIHA6AXmdIyBAaoPjDTfcENdcc00cP348HnvssXjqqadi5MiRsXDhwpg6deoZW8oyS5Ysife9732xY8eOeOSRR2LXrl3x4Q9\/OO644w5B0hkFFSBAgAABAgQIECDQtQICpBJ9L7300pg2bVrs2bMnFixYELfcckvMnz8\/li1bFv3794\/Zs2dHXmFqrbnM+9jHPlYEQXnl6dprr43bbrstrrvuuti0aVO8+93vjs9+9rO\/qO6NAAECBAgQIECAAIHuEHhTdxy0Go85YcKEGDhwYDzxxBOxdevWhiGsWbOmuAo0ZsyYmDx5ckN6842LL744Ro0aFXv37o0VK1bEsWPHiiL5\/sADD8SBAwfive99b1GmyPCFQK0KGBcBAgQIECBAoIIFBEglTk4GQEePHi1ujWtcJQObnTt3Rt++fSPLNM5rvD169Ojo169f7Nu3L77\/\/e83zop\/+Id\/KK5MDRgwQIDURMYOAQIEqktAbwkQIECg+gUESCXMYV45yuAlA6QMhppX2b17d\/Ts2TOGDx\/ePKtN+2eddVYMGTKkTXUUJkCAAAECBAiUQcAhCNSNgACphKkePHhw9OnTJ06cONFwa1zjahk45X5eIcr3ll65GEOWO+ecc065SvQrv\/IrxWeTWqonjQABAgQIECBAgACBrhRo2rYAqalHl+394Ac\/iBdffDHOO++8uOqqq5oc59\/\/+38fGYQ1SbRDgAABAgQIECBAgEDZBQRIZSLPzyp99atfjVdffbUIkO6777646aabIt9\/67d+Kw4ePNimnuQzlJq\/2tRAjRY2LAIECBAgQIAAAQIdERAglaCXCyscOXIkevTo0eJS3r179y5a2b9\/f\/He2pf169fH4sWL40c\/+lFxm10GRm9+85vjS1\/6Ujz77LOt3sLXUnu5ql7zV0vlpBEgUDMCBkKAAAECBAiUQUCAVAJyXv3JKzwZCI0YMeKUGkOHDi0eHptLeJ+S2Swhn3k0Z86cYknwD33oQ8XVpEzLBR4OHToU27dvb1bDLgECBAgQqHUB4yNAgEDlCAiQSpyLbdu2RQZIuVx34yq5wt3IkSPj8OHDkWUa5zXezjL5\/KNHHnkkLrzwwsZZcckll0QGWS+\/\/HKx5HeTTDsECBAgQIAAAQLVK6DnVScgQCpxyvLzPnklafz48TF27NiGWldeeWWxvHcGRxs3bmxIb76Ry4Nn\/XPPPTcmTZrUkD1o0KC4+uqri1v3sv6xY8ca8mwQIECAAAECBAgQIFBeAQFSid6PP\/54rFu3rnhO0ZIlS2LRokVx5513xty5cyNvjcurQyeDm1GjRsXq1atjw4YNMWvWrIYjrFy5slik4ROf+ETccccdxSIN99xzT1x00UXxne98J\/76r\/+6oawNAgQIECBAgAABAgTKLyBAaoP5XXfdFRnkZJXp06fHuHHjIq8M5cILuQBDpp\/ulWW++MUvxksvvRQf+MAH4vLLL4+zzz47Hnroobj55ptbfMbS6dqTR6DzBLREgAABAgQIECCQAm\/KL16lCeQVoqVLl8aMGTNi4sSJxUILueBCLrLQuIVcaGHmzJkxZcqUWLVqVeOsyCBp9uzZRd1sI9vKq0nZdpOCdggQIECgcwS0QoAAAQIE2iAgQGoDlqIECBAgQIAAgUoS0BcCBDpfQIDU+aZaJECAAAECBAgQIECgYwLdVluA1G30DkyAAAECBAgQIECAQKUJCJAqbUZqsT\/GRIAAAQIECBAgQKBKBARIVTJRukmAQGUK6BUBAgQIECBQWwICpNqaT6MhQIAAAQKdJaAdAgQI1KWAAKkup92gCRAgQIAAAQL1LGDsBFoXECC1biOHAAECBAgQIECAAIE6E6j6AKnO5stwCRAgQIAAAQIECBDoQgEBUhfiappABwVUJ0CAAAECBAgQKLOAAKnM4A5HgAABAingRYAAAQIEKlNAgFSZ86JXBAgQIECAQLUK6DcBAlUtIECq6unTeQIECBAgQIAAAQLlE6iHIwmQ6mGWjZEAAQIECBAgQIAAgZIEBEglMdViIWMiQIAAAQIECBAgQKC5gACpuYh9AgSqX8AICBAgQIAAAQLtFBAgtRNONQIECBAg0B0CjkmAAAECXSsgQOpaX60TIECAAAECBAiUJqAUgYoQECBVxDToBAECBAgQIECAAAEClSDQNQFSJYxMHwgQIECAAAECBAgQINBGAQFSG8EUJ0CAAAECBAgQIECgdgUESLU7t0ZGgACBtgooT4AAAQIE6l5AgFT3pwAAAgQIECBQDwLGSIAAgdIEBEilOSlFgAABAgQIECBAoDIF9KpTBQRIncqpMQIECBAgQIAAAQIEqllAgNSG2evVq1fMmzcv1q5dG5s3b46NGzfG8uXLY9KkSSW3Mnbs2PjKV74S69evjy1bthTvuZ\/pEVFyOwoSIECAAAECBAgQIND5AgKkNpjecMMNcc0118Tx48fjsccei6eeeipGjhwZCxcujKlTp56xpQyC\/uzP\/iwuuuii2LFjRzzyyCPFe+5neuafsREFCFStgI4TIECAAAECBCpfQIBU4hxdeumlMW3atNizZ08sWLAgbrnllpg\/f34sW7Ys+vfvH7Nnz468wnS65rLMiBEjiqtP1113Xdx2222R73k1KtMz\/3T15REgQIBAhQroFgECBAjUjIAAqcSpnDBhQgwcODCeeOKJ2Lp1a0OtNWvWxK5du2LMmDExefLkhvSWNvJq0+uvvx5PPvlkHDt2rCiS77mf6aNHjy7SfCFAgAABAgQIVIqAfhCoNwEBUokzngHQ0aNHi1viGlc5cOBA7Ny5M\/r27VsESY3zmm\/\/8z\/\/c\/Tu3TvOP\/\/8JlmDBw+Onj17RrbVJMMOAQIECBAgQIAAAQJdJdBiuwKkFlmaJuaVowEDBkQGSBkMNc2N2L17dxHgDB8+vHlWk\/3HH388XnvttZgxY0bMnDmzuCXvyiuvx+NAwAAAEABJREFUjMsvv7y4orRp06Ym5e0QIECAAAECBAgQIFBeAQFSCd55hadPnz5x4sSJIpBpXiUDp0zr169fvrX6ytvxFi9eHG+88UbceOONkQHRH\/3RHxXlv\/SlL8Xf\/u3fFtu+tENAFQIECBAgQIAAAQKdICBA6gTEUpvIle4yMMpFHb7\/\/e\/Hgw8+GPme+5\/61KdKWgmv1GMpR4BA7QgYCQECBAgQIFA+AQFSmayHDRsW119\/fZxzzjnx6KOPFtt33HFH8X7vvfcWK+FlfpYrpUv5DKXmr1LqKUOAAAECBCpIQFcIECBQcQICpBKmZN++fXHkyJHo0aNH8bmh5lVy4YVM279\/f761+Lrkkkti6NCh8dJLL8X999\/fpEw+DylXwsvFG3K1vCaZrexkueavVopKJkCAAAECBAgQKLuAA1argACphJnL1eUOHjxYrECXzytqXiUDn+PHj8fevXubZzXsn3322cVCDocPH46XX365IT03sv1c\/KFHj5YDsCzjRYAAAQIECBAgQIBA1wsIkEowziLbtm0rAqTmzyrKFe7y+UYZ+GSZLNvSa8+ePZHPOspAqfltdL169YpcAa+1RSBaak8aAQIECBAgQIAAAQKdLyBAKtE0P++TV3rGjx8fY8eObaiVy3RncJPB0caNGxvSm288\/fTTxe11b33rW+MTn\/hEk+yrr746MsjKK0t5nCaZdgh0rYDWCRAgQIAAAQIEGgkIkBphnG4zn2G0bt26GDJkSCxZsiQWLVoUd955Z8ydOzcOHToUK1asaFgCfNSoUbF69erYsGFDzJo1q2g2g6uvfvWr8eqrr8ZHP\/rRuO+++4qlvu++++5ioYa8Re+hhx4qgqiigi8ECBAg0EEB1QkQIECAQNsFBEhtMLvrrrti5cqVRY3p06fHuHHjIj87lM82Wr9+fZF+ui9ZJss+\/\/zzccEFFxQPi73wwgvjhRdeiC984QuxatWq01WXR4AAAQIECBD4VwFfCRDoMgEBUhtojx07FkuXLo0ZM2bExIkTY\/LkyTFnzpzYtGlTk1a2b99eBD9Tpkw5JejJstddd13xzKNchS7L5H6mN2nEDgECBAgQIECAAIE6FOjuIQuQunsGHJ8AAQIECBAgQIAAgYoRECBVzFTUYkeMiQABAgQIECBAgEB1CQiQqmu+9JYAgUoR0A8CBAgQIECgJgUESDU5rQZFgAABAgTaL6AmAQIE6llAgFTPs2\/sBAgQIECAAIH6EjBaAmcUECCdkUgBAgQIECBAgAABAgTqRaB6A6R6mSHjJECAAAECBAgQIECgbAICpLJROxCB0gWUJECAAAECBAgQ6B4BAVL3uDsqAQIE6lXAuAkQIECAQEULCJAqenp0jgABAgQIEKgeAT0lQKAWBARItTCLxkCAAAECBAgQIECgKwXqqG0BUh1NtqESIECAAAECBAgQIHB6AQHS6X1qMdeYCBAgQIAAAQIECBBoRUCA1AqMZAIEqlFAnwkQIECAAAECHRMQIHXMT20CBAgQIFAeAUchQIAAgbIICJDKwuwgBAgQIECAAAECrQlIJ1BJAgKkSpoNfSFAgAABAgQIECBAoFsFOjlA6taxODgBAgQIECBAgAABAgQ6JCBA6hCfynUlYLAECBAgQIAAAQI1LyBAqvkpNkACBAicWUAJAgQIECBA4F8FBEj\/6uArAQIECBAgUJsCRkWAAIE2CQiQ2sSlMAECBAgQIECAAIFKEdCPrhAQIHWFqjYJECBAgAABAgQIEKhKAQFShUybbhAgQIAAAQIECBAg0P0CAqTunwM9IFDrAsZHgAABAgQIEKgaAQFS1UyVjhIgQIBA5QnoEQECBAjUmoAAqQ0z2qtXr5g3b16sXbs2Nm\/eHBs3bozly5fHpEmTztjKBz\/4wfjGN74RW7ZsafW1YcOGmDVr1hnbUoAAAQIECBAg0OUCDkCgTgUESG2Y+BtuuCGuueaaOH78eDz22GPx1FNPxciRI2PhwoUxderU07Z04MCB+OEPfxjPPvvsKa8dO3bEG2+8EUePHo1\/+Zd\/OW07MgkQIECAAAECBAgQ6JjA6WoLkE6n0yjv0ksvjWnTpsWePXtiwYIFccstt8T8+fNj2bJl0b9\/\/5g9e3bkFaZGVZpsZnD06U9\/Oq677romr2wrA658fe1rX4t8NalohwABAgQIECBAgACBsgkIkEqknjBhQgwcODCeeOKJ2Lp1a0OtNWvWxK5du2LMmDExefLkhvRSN66\/\/voYNWpU0eY999xTajXlGgRsECBAgAABAgQIEOg8AQFSiZYZAOUtcHk7XOMqeevczp07o2\/fvkWQ1DjvTNvvf\/\/7i6Dqtddei1WrVkW2daY68gkQqCMBQyVAgAABAgTKLiBAKoE8rxwNGDCg+IxQBkPNq+zevTt69uwZw4cPb5512v1ckOHcc8+Np59+Or7+9a+ftqxMAgQIECBQSwLGQoAAgUoVECCVMDODBw+OPn36xIkTJ+LYsWOn1MgrS5nYr1+\/fCvpNW7cuLjoooti\/\/79kbfplVRJIQIECBAgQIAAgUoX0L8qFxAgddME\/vqv\/3oMGjSoWNnu8ccfb3MvWlouvM2NqECAAAECBAgQIECAQBMBAVITjmY7XbR7\/vnnR15ByitPGei05zC5aETzV3vaUYcAAQIECBAgQIAAgV8KvOmXm7ZaE9i3b18cOXIkevTo0eJS3r179y6q5u1yxcYZvmRwdN555xVLhj\/55JNnKC2bQNcIaJUAAQIECBAgQOBUAQHSqSanpOTqcgcPHowMhEaMGHFK\/tChQ4uHx+7du\/eUvJYSxo4dG\/l5peeffz62b9\/eUhFpBAgQINB+ATUJECBAgEC7BQRIJdJt27atCJBGjx7dpEaucDdy5Mg4fPhwZJkmma3sZICUD4YttXwrzUgmQIAAAQIE6k7AgAkQ6GoBAVKJwvlZobySNH78+MgA52S1K6+8sljeO4OdjRs3nkxu9T2DqSFDhsTPfvazkgOqVhuTQYAAAQIECBAgQKBWBCpkHAKkEiciV5pbt25dZHCzZMmSWLRoUdx5550xd+7cOHToUKxYsaJhCfBRo0bF6tWrY8OGDZHPOmp8iLe85S1x9tlnFwHSSy+91DjLNgECBAgQIECAAAEC3SwgQGrDBNx1112xcuXKosb06dOLlejywbGLFy+O9evXF+ln+nLWWWcVt+rlCnZ5W96Zyldpvm4TIECAAAECBAgQqEoBAVIbpi0fErt06dKYMWNGTJw4MSZPnhxz5syJTZs2NWklF16YOXNmTJkyJVatWtUk77vf\/W585CMficzPck0y7RAgUAUCukiAAAECBAjUsoAAqZZn19gIECBAgEBbBJQlQIAAgRAgOQkIECBAgAABAgRqXsAACZQqIEAqVUo5AgQIECBAgAABAgRqXqAKA6SanxMDJECAAAECBAgQIECgmwQESN0E77AEWhSQSIAAAQIECBAg0K0CAqRu5XdwAgQI1I+AkRIgQIAAgWoQECBVwyzpIwECBAgQIFDJAvpGgEANCQiQamgyDYUAAQIECBAgQIBA5wrUX2sCpPqbcyMmQIAAAQIECBAgQKAVAQFSKzC1mGxMBAgQIECAAAECBAicXkCAdHofuQQIVIeAXhIgQIAAAQIEOkVAgNQpjBohQIAAAQJdJaBdAgQIECingACpnNqORYAAAQIECBAg8EsBWwQqUECAVIGToksECBAgQIAAAQIECHSPQGcFSN3Te0clQIAAAQIECBAgQIBAJwoIkDoRU1O1KmBcBAgQIECAAAEC9SIgQKqXmTZOAgQItCQgjQABAgQIEGgiIEBqwmGHAAECBAgQqBUB4yBAgEB7BARI7VFThwABAgQIECBAgED3CThyFwoIkLoQV9MECBAgQIAAAQIECFSXgACpu+fL8QkQIECAAAECBAgQqBgBAVLFTIWOEKg9ASMiQIAAAQIECFSbgACp2mZMfwkQIECgEgT0gQABAgRqVECAVKMTa1gECBAgQIAAgfYJqEWgvgUESPU9\/0ZPgAABAgQIECBAoH4EShipAKkEpJNFevXqFfPmzYu1a9fG5s2bY+PGjbF8+fKYNGnSySJnfD\/77LNjwYIFTdp44IEHYvr06WesqwABAgQIECBAgAABAl0rIEBqg+8NN9wQ11xzTRw\/fjwee+yxeOqpp2LkyJGxcOHCmDp16hlbygBr0aJFMXPmzDh06FA8+uij8b3vfS\/OP\/\/8Imj68Ic\/fMY2FGgQsEGAAAECBAgQIECg0wUESCWSXnrppTFt2rTYs2dPEczccsstMX\/+\/Fi2bFn0798\/Zs+eHRkAna653\/md34lf+7Vfi+eee664EnXbbbfFf\/7P\/zn+7u\/+Lvr16xcf+9jHztjG6dqXR4BArQgYBwECBAgQINBdAgKkEuUnTJgQAwcOjCeeeCK2bt3aUGvNmjWxa9euGDNmTEyePLkhvflGBk+Zf+zYsbj\/\/vtj\/\/79DUX+1\/\/6X7Fv3754y1veEqNHj25It0GAAAECBGpOwIAIECBQ4QJvqvD+VUz3MgA6evRo7Nixo0mfDhw4EDt37oy+ffsWQVKTzEY7v\/qrvxp5K93u3bvj6aefbpQTxRWlyy+\/PH77t3+7SfDVpJAdAgQIECBAgACBihbQudoQECCVMI955WjAgAGRAVIGQ82rZNDTs2fPGD58ePOshv0RI0YUQdSLL74YH\/3oR+ORRx6Jb3\/72+1a6KGhURsECBAgQIAAAQIECHSqgACpRc6miYMHD44+ffrEiRMnIm+Ra5obReCUafk5onxv6ZWr12UQ9Z73vCeuu+66yCtPDz\/8cDz77LPFQg+5eMOVV17ZUlVpBAgQIECAAAECBAiUSUCAVCbok4cZNGhQbNmyJa699tq4\/fbb4\/rrry9Ws8sALAOkvFp1suzp3rON5q\/TlZdHoEHABgECBAgQIECAQKsCAqRWabomIxdnePDBB5tcifqbv\/mbeOWVV2LYsGFxySWXRCn\/ctGI5q9S6ilDgACBWhYwNgIECBAg0FEBAVIJgrnC3JEjR6JHjx4tLsPdu3fvopUMfoqN03z52c9+Fnv37m1S4qWXXiqei3TWWWfFkCFDmuTZIUCAAAECBAhEBAQCBMokIEAqATo\/L3Tw4MHIQCgXW2heZejQoXH8+PFTAp\/G5XIp8FzkoXGabQIECBAgQIAAAQIEKktAgFTifGzbtq0IkJo\/pyg\/MzRy5Mg4fPhwZJnWmsu8vHKUq+GNGjWqSbHcP+eccyKvUv3kJz9pkmeHAAECBAgQIECAAIHyCQiQSrTOBRHyStL48eNj7NixDbVyYYVc3jsDoI0bNzakN994+eWX4+\/\/\/u+jf\/\/+8clPfjJysYaTZa666qo477zzigDrySefPJlcle86TYAAAQIECBAgQKCaBQRIJc7e448\/HuvWrSs+I7RkyZLIZbnvvPPOmDt3bvH5oRUrVjQsvJBXhFavXtMl5WkAABAASURBVB0bNmyIWbNmNRzh7rvvLh4Ke+GFF8Y999wTN910U2RaPiT21VdfjQceeKChjYZKNggQqBQB\/SBAgAABAgTqQECA1IZJvuuuu2LlypVFjenTp8e4ceMiHxy7ePHiWL9+fZF+ui+5iMOCBQvim9\/8ZnEFKR8Ym8HSCy+8EP\/lv\/yXkto4XfvyCBAgQIBA+wTUIkCAAIGTAgKkkxIlvOdDYpcuXRozZsyIiRMnxuTJk2POnDmxadOmJrW3b98eM2fOjClTpsSqVaua5GWQ9Md\/\/Mcxbdq0yGW6s0w+ONatdU2Y7BAgQIAAAQIEOkdAKwTaKCBAaiOY4gQIECBAgAABAgQI1K5ANQVItTsLRkaAAAECBAgQIECAQEUICJAqYhp0ggABAgQIECBAgACBShAQIFXCLOgDAQIEalnA2AgQIECAQBUJCJCqaLJ0lQABAgQIEKgsAb0hQKD2BARItTenRkSAAAECBAgQIECgowJ1W1+AVLdTb+AECBAgQIAAAQIECDQXECA1F6nFfWMiQIAAAQIECBAgQKAkAQFSSUwKESBQqQL6RYAAAQIECBDoTAEBUmdqaosAAQIECHSegJYIECBAoBsEBEjdgO6QBAgQIECAAIH6FjB6ApUrIECq3LnRMwIECBAgQIAAAQIEyizQ4QCpzP11OAIECBAgQIAAAQIECHSZgACpy2g1XAMChkCAAAECBAgQIFBnAgKkOptwwyVAgMC\/CvhKgAABAgQItCQgQGpJRRoBAgQIECBQvQJ6ToAAgQ4ICJA6gKcqAQIECBAgQIAAgXIKOFbXCwiQut7YEQgQIECAAAECBAgQqBIBAVK3TZQDEyBAgAABAgQIECBQaQICpEqbEf0hUAsCxkCAAAECBAgQqFIBAVKVTpxuEyBAgED3CDgqAQIECNS2gACptufX6AgQIECAAAECpQooR4DAzwUESD9H8B8BAgQIECBAgAABArUsUPrYBEilWylJgAABAgQIECBAgECNCwiQanyCa3F4xkSAAAECBAgQIECgqwQESG2Q7dWrV8ybNy\/Wrl0bmzdvjo0bN8by5ctj0qRJJbfyF3\/xF7Fly5YWX\/fdd1\/J7ShIgEBNChgUAQIECBAg0M0CAqQ2TMANN9wQ11xzTRw\/fjwee+yxeOqpp2LkyJGxcOHCmDp16hlbGjhwYAwZMiRef\/312Lp1azz77LNNXtu2bTtjGwoQIECAAIHqFNBrAgQIVIeAAKnEebr00ktj2rRpsWfPnliwYEHccsstMX\/+\/Fi2bFn0798\/Zs+eHXmF6XTNDR8+PM4555x4+eWX43Of+1xcd911TV7Z5unqyyNAgAABAgQIEKhAAV2qKQEBUonTOWHChMgrQE888URx9edktTVr1sSuXbtizJgxMXny5JPJLb5nmQyQfvrTnxZBUouFJBIgQIAAAQIECBAg0G0CAqSm9K3uZXBz9OjR2LFjR5MyBw4ciJ07d0bfvn2LIKlJZrOdYcOGxVlnnRUvvfRSsxy7BAgQIECAAAECBAhUgoAAqYRZyCtHAwYMiAyQMhhqXmX37t3Rs2fPyFvomuc13s\/8Hj16FJ9DeuSRR+Lb3\/52sdDDAw88ENOnT29c1DaBLhDQJAECBAgQIECAwJkEBEhnEvp5\/uDBg6NPnz5x4sSJOHbs2M9Tmv6XgVOm9OvXL99afeWCDm9605vioosuKq4iPfzww\/H888\/H+eefHzfddFPxOaZWK8sgQIAAgdYF5BAgQIAAgU4SECB1EuSZmnnb294WvXv3jkOHDsXdd98d119\/fdx+++3FIg2PPvpoZOCUCz2MHTv2TE3JJ0CAAAECBOpIwFAJECivgACpTN7\/9E\/\/VCwR\/hu\/8RuxYsWKJke95557IvPzVr5LLrmkSV5rOy09S6m1stIJECBAgAABAgQIVKBARXZJgFTCtOzbty+OHDkSPXr0aHEp77wylM3s378\/39r8yoUeXnzxxWIBh3xOUikN5Kp6zV+l1FOGAAECBAgQIECAAIHWBQRIrds05GQAc\/DgweIWuREjRjSkn9wYOnRo8fDYvXv3nkxq8f3ss89udaW7XN0uP+OUD6FtsXKlJ+ofAQIECBAgQIAAgRoQECCVOInbtm0rAqTRo0c3qZG3xeXiC4cPH44s0ySz0c5ll10W+cykL37xizFq1KhGORG5\/He+XnvttfjhD3\/YJM8OAQLdL6AHBAgQIECAQP0ICJBKnOv8zE9eSRo\/fnw0XkjhyiuvLJb3zuBo48aNrbb29NNPR15hOu+88+Kqq65qUu6Tn\/xkESTlEuJZrkmmHQIECBAg0HUCWiZAgACBZgICpGYgre0+\/vjjsW7duuIZRkuWLIlFixbFnXfeGXPnzi1WpsuFF04uAZ5XiFavXh0bNmyIWbNmFU3mw2EfeuiheOONN+Lyyy8vVrK78cYb47777osMsvIWvuXLl0cGYUUFXwgQIECAAAECBDogoCqB9gm8qX3V6rPWXXfdFStXriwGP3369Bg3blzkVZ\/FixfH+vXri\/TTfckg6o\/\/+I\/jhRdeiAsvvDBmzpwZF1xwQTzzzDPxmc98pqQ2wj8CBAgQIECAAAECBLpMoCoCpC4bfRsbzitES5cujRkzZsTEiRNj8uTJMWfOnNi0aVOTlrZv314EP1OmTIlVq1Y1ycuy1113XWRerkI3derU+PSnPx1bt24N\/wgQIECAAAECBAgQ6F4BAVL3+js6AQIECBAgQIAAAQIVJCBAqqDJ0BUCBAjUloDRECBAgACB6hMQIFXfnOkxAQIECBAg0N0Cjk+AQM0KCJBqdmoNjAABAgQIECBAgEDbBeq9hgCp3s8A4ydAgAABAgQIECBAoEFAgNRAUYsbxkSAAAECBAgQIECAQFsEBEht0VKWAIHKEdATAgQIECBAgEAXCAiQugBVkwQIECBAoCMC6hIgQIBA9wkIkLrP3pEJECBAgAABAvUmYLwEKl5AgFTxU6SDBAgQIECAAAECBAiUS6D9AVK5eug4BAgQIECAAAECBAgQKJOAAKlM0A5TXQJ6S4AAAQIECBAgUJ8CAqT6nHejJkCgfgWMnAABAgQIEDiNgADpNDiyCBAgQIAAgWoS0FcCBAh0XECA1HFDLRAgQIAAAQIECBDoWgGtl01AgFQ2agciQIAAAQIECBAgQKDSBQRI5Z8hRyRAgAABAgQIECBAoEIFBEgVOjG6RaA6BfSaAAECBAgQIFDdAgKk6p4\/vSdAgACBcgk4DgECBAjUhYAAqS6m2SAJECBAgAABAq0LyCFA4JcCAqRfWtgiQIAAAQIECBAgQKC2BNo8GgFSm8lUIECAAAECBAgQIECgVgUESLU6s7U4LmMiQIAAAQIECBAg0MUCAqQuBtY8AQIEShFQhgABAgQIEKgMAQFSZcyDXhAgQIAAgVoVMC4CBAhUlYAAqQ3T1atXr5g3b16sXbs2Nm\/eHBs3bozly5fHpEmT2tDKL4tme1\/60pdiw4YNMWvWrF9m2CJAgAABAgQIEKgCAV2sRQEBUhtm9YYbbohrrrkmjh8\/Ho899lg89dRTMXLkyFi4cGFMnTq1DS39a9GPfexjMX78+H\/d8ZUAAQIECBAgQIAAgW4XECD9YgrO9HbppZfGtGnTYs+ePbFgwYK45ZZbYv78+bFs2bLo379\/zJ49O\/KK0JnaOZk\/duzYmDlzZpx11lknk7wTIECAAAECBAgQINDNAgKkEidgwoQJMXDgwHjiiSdi69atDbXWrFkTu3btijFjxsTkyZMb0k+3kYHUtddeG4MHD46dO3eerqg8Ap0hoA0CBAgQIECAAIESBQRIJUJlAHT06NHYsWNHkxoHDhwogpy+ffsWQVKTzFZ2rr766vi1X\/u1ePLJJ+PHP\/5xK6UkEyBAgMCZBZQgQIAAAQKdKyBAKsEzrxwNGDAgMkBq6YrP7t27o2fPnjF8+PAztjZq1Kji1roMrHKBhxMnTpyxjgIECBAgQIBAHQoYMgEC3SIgQCqBPW+F69OnT2Qwc+zYsVNqZOCUif369cu3075+7\/d+L84777x4+OGH4\/\/+3\/972rIyCRAgQIAAAQIECNSiQCWPSYBUxtm5\/PLL4wMf+EA8++yz8dd\/\/ddlPLJDESBAgAABAgQIECBQioAAqRSlTigzbNiw+MQnPhFHjhyJv\/zLv4yWrkS15TBbtmyJ5q+21O+8sloiQIAAAQIECBAgUDsCAqQS5nLfvn1FYNOjR48Wl\/Lu3bt30cr+\/fuL95a+XH\/99ZFBUj4\/6ZlnnmmpSJvSclW95q82NaAwAQJnFlCCAAECBAgQqDsBAVIJU54LKhw8eDAyEBoxYsQpNYYOHVo8PHbv3r2n5GVCLszw3ve+t3jmUT4vqfGVnylTphTpn\/3sZ2PDhg0xa9asrOJFgAABAgS6VEDjBAgQINCygACpZZdTUrdt21YESKNHj26SlyvcjRw5Mg4fPhxZpknmL3byCtTatWvjwQcfPOX1\/PPPx+uvv14ER7lwQ34+6RfVvBEgQIAAAQIECLRdQA0CHRIQIJXIl1d98krS+PHjY+zYsQ21rrzyymJ57wyONm7c2JDeeCPr3XvvvXHHHXec8nrxxReLonnb3ZIlS+IHP\/hBse8LAQIECBAgQIAAAQLlF6jsAKn8Hq0e8fHHH49169bFkCFDIgOZRYsWxZ133hlz586NQ4cOxYoVKxoWXshb6lavXl1cFXLLXKukMggQIECAAAECBAhUnIAAqQ1Tctddd8XKlSuLGtOnT49x48ZFPjh28eLFsX79+iLdFwKlCihHgAABAgQIECBQeQICpDbMSS7NvXTp0pgxY0ZMnDgxJk+eHHPmzIlNmzY1aWX79u0xc+bMyAUYVq1a1SSv+c5NN91UUrnm9ewTIECgggV0jQABAgQIVK2AAKlqp07HCRAgQIAAgfILOCIBArUuIECq9Rk2PgIECBAgQIAAAQKlCChTCAiQCgZfCBAgQIAAAQIECBAgECFAqs2zwKgIECBAgAABAgQIEGiHgACpHWiqECDQnQKOTYAAAQIECBDoOgEBUtfZapkAAQIECLRNQGkCBAgQ6HYBAVK3T4EOECBAgAABAgRqX8AICVSLgACpWmZKPwkQIECAAAECBAgQ6HKBdgRIXd4nByBAgAABAgQIECBAgEC3CAiQuoXdQStWQMcIECBAgAABAgTqWkCAVNfTb\/AECNSTgLESIECAAAECZxYQIJ3ZSAkCBAgQIECgsgX0jgABAp0mIEDqNEoNESBAgAABAgQIEOhsAe2VW0CAVG5xxyNAgAABAgQIECBAoGIFBEhlnBqHIkCAAAECBAgQIECgsgUESJU9P3pHoFoE9JMAAQIECBAgUBMCAqSamEaDIECAAIGuE9AyAQIECNSTgACpnmbbWAkQIECAAAECjQVsEyBwioAA6RQSCQQIECBAgAABAgQIVLtAe\/svQGqvnHoECBAgQIAAAQIECNScgABYQTQrAAAQAElEQVSp5qa0FgdkTAQIECBAgAABAgTKIyBAKo+zoxAgQKBlAakECBAgQIBARQkIkCpqOnSGAAECBAjUjoCRECBAoBoFBEjVOGv6TIAAAQIECBAg0J0Cjl3DAgKkGp5cQyNAgAABAgQIECBAoG0CAqQ2ePXq1SvmzZsXa9eujc2bN8fGjRtj+fLlMWnSpJJbybL33ntvbNiwIbZs2RLr1q2LW2+9NYYNG1ZyGwoSIECAAAECBAgQINA1AgKkNrjecMMNcc0118Tx48fjsccei6eeeipGjhwZCxcujKlTp56xpSyTZd\/5znfGc889F6tXr44XX3wxPvzhDxdB0qBBg8I\/Ap0poC0CBAgQIECAAIG2CQiQSvS69NJLY9q0abFnz55YsGBB3HLLLTF\/\/vxYtmxZ9O\/fP2bPnh15ham15jIvy5xzzjnx6KOPxvXXXx+33357XHvttfH9738\/3vWud8XHP\/7x1qpLJ0CAAIGmAvYIECBAgECXCAiQSmSdMGFCDBw4MJ544onYunVrQ601a9bErl27YsyYMTF58uSG9OYbo0ePjgEDBsS+ffuKW\/RO5h87diyeffbZ6NmzZ7zjHe84meydAAECBAgQqFsBAydAoDsFBEgl6mcAdPTo0dixY0eTGgcOHIidO3dG3759iyCpSWajnQyq8grSFVdcUdxe1ygrhg4dWuzu37+\/ePeFAAECBAgQIECAQE0KVMGgBEglTFJeOcqrPxkgZTDUvMru3buLK0DDhw9vnnXa\/fPPP7\/4\/FJeecpb977+9a+ftrxMAgQIECBAgAABAgS6VkCAVILv4MGDo0+fPnHixInIW+KaV8nAKdP69euXbyW9\/uIv\/iIefvjhuPzyy+O1116LP\/\/zP49nnnmmpLoVUkg3CBAgQIAAAQIECNScgACpm6b0+eefjwcffLBYoCEXefiTP\/mTmDVrVjf1xmEJEGgqYI8AAQIECBCoVwEBUjfN\/Je\/\/OW44447itXs8llKuUjD7\/zO78TYsWNL6lE+Q6n5q6SKChEgQIBAfQsYPQECBAicVkCAdFqef83MleeOHDkSPXr0aHEp7969excF9+\/fX7y39UuuhPfKK68Uq+RdfPHFJVXPVfWav0qqqBABAgQIECBAoEYFDItAZwgIkEpQzJXqDh48GBkIjRgx4pQauQrd8ePHY+\/evafklZLw8ssvx+HDh0spqgwBAgQIECBAgAABAl0oUKEBUheOuJ1Nb9u2rQiQ8nlGjZvIFe5GjhxZBDhZpnFe4+3LLruseP7R\/fffX1wpapw3atSoOOecc+L111+PXM2ucZ5tAgQIECBAgAABAgTKJyBAKtE6P++TV5LGjx\/f5HNCV155ZeTy3hkcbdy4sdXWnn766WK1ure97W2RwVLjgjNnzoy3vvWtxfOUslzjPNs1KGBIBAgQIECAAAECFSsgQCpxah5\/\/PFYt25dDBkyJJYsWRKLFi2KO++8M+bOnRuHDh2KFStWNCwBnleEVq9eHRs2bGhYme6ll16Khx56qFgq\/Hd\/93fj7rvvjhtvvDHuu+++yCArb+HLxRoyCCuxS4oRIECg4gR0iAABAgQIVLuAAKkNM3jXXXfFypUrixrTp0+PcePGFVd9Fi9eHOvXry\/ST\/clg6hbb701\/umf\/ikuvPDCyCtHF1xwQfH8o8985jMltRH+ESBAgAABAt0h4JgECNSJgACpDRN97NixWLp0acyYMSMmTpwYkydPjjlz5sSmTZuatLJ9+\/Yi+JkyZUqsWrWqSV5ehfrkJz8ZmZer0E2dOjU+\/elPx9atW8M\/AgQIECBAgAABAuUXcMTGAgKkxhq2CRAgQIAAAQIECBCoawEBUo1Nv+EQIECAAAECBAgQINB+AQFS++3UJECgvAKORoAAAQIECBDocgEBUpcTOwABAgQIEDiTgHwCBAgQqBQBAVKlzIR+ECBAgAABAgRqUcCYCFSZgACpyiZMdwkQIECAAAECBAgQ6DqBtgRIXdcLLRMgQIAAAQIECBAgQKACBARIFTAJulAJAvpAgAABAgQIECBAIEKA5CwgQIBArQsYHwECBAgQIFCygACpZCoFCRAgQIAAgUoT0B8CBAh0toAAqbNFtUeAAAECBAgQIECg4wJa6CYBAVI3wTssAQIECBAgQIAAAQKVJyBAKsecOAYBAgQIECBAgAABAlUhIECqimnSSQKVK6BnBAgQIECAAIFaEhAg1dJsGgsBAgQIdKaAtggQIECgDgUESHU46YZMgAABAgQI1LuA8RMg0JqAAKk1GekECBAgQIAAAQIECFSfQAd7LEDqIKDqBAgQIECAAAECBAjUjoAAqXbmshZHYkwECBAgQIAAAQIEyiogQCort4MRIEDgpIB3AgQIECBAoBIFBEiVOCv6RIAAAQIEqllA3wkQIFDFAgKkKp48XSdAgAABAgQIECivgKPVvoAAqfbn2AgJECBAgAABAgQIEChRoI4DpBKFFCNAgAABAgQIECBAoG4EBEh1M9UGWlcCBkuAAAECBAgQINAuAQFSu9hUIkCAAIHuEnBcAgQIECDQlQICpDbo9urVK+bNmxdr166NzZs3x8aNG2P58uUxadKkkluZNm1a3H\/\/\/bFhw4bYsmVL8f5Xf\/VXbWqj5IMpSIAAAQIECFSTgL4SIFABAgKkNkzCDTfcENdcc00cP348HnvssXjqqadi5MiRsXDhwpg6deoZW5o9e3bcfPPN8ba3vS2ee+65ePDBB4v3Cy64IL7whS\/EVVdddcY2FCBAgAABAgQIECBQfQLV02MBUolzdemll0Ze\/dmzZ08sWLAgbrnllpg\/f34sW7Ys+vfvHxn85BWm1po7\/\/zz4\/LLL48ePXoUda6\/\/vq44447It\/\/5\/\/8n9GzZ8+44oorYuDAga01IZ0AAQIECBAgQIAAgS4WECCVCDxhwoQieHniiSdi69atDbXWrFkTu3btijFjxsTkyZMb0ptvDB8+PM4555zIACtvz2ucn7fb7d27N4YNGxbvfve7G2dV5LZOESBAgAABAgQIEKhVAQFSiTObAdDRo0djx44dTWocOHAgdu7cGX379i2CpCaZjXaeeeaZ+K3f+q2YOXNmbN++vVGOTQIEKkhAVwgQIECAAIE6FxAglXAC5G1vAwYMiAyQMhhqXmX37t3FLXJ5lah5Xin7v\/qrvxpvectb4uDBg5FtlVJHGQIECBAg0DYBpQkQIECgFAEBUglKgwcPjj59+sSJEyfi2LFjp9TIwCkT+\/Xrl29teg0aNCiuuOKKOOuss+IHP\/iBq0tt0lOYAAECBAgQIBAREAh0ooAAqRMx29rU2WefHZ\/\/\/OeLzx3llam777675CZyifDmr5IrK0iAAAECBAgQIECAQIsClRYgtdjJWkzMK0d\/+qd\/Gh\/60IfixRdfjEWLFsVLL71U8lBz0Yjmr5IrK0iAAAECBAgQIECAQIsCAqQWWZom7tu3L44cOVIs0d3SUt69e\/cuKuzfv794P9OXXK0ul\/j+4Ac\/WKyAl89Aarwy3pnqy69WAf0mQIAAAQIECBCodAEBUgkzlCvV5QIKGQiNGDHilBpDhw4tHh6bS3WfktksYezYsXH77bfHe97znnjhhRfiD\/\/wD4vPHjUrZpcAAQLVJaC3BAgQIECgRgQESCVO5LZt2yIDpNGjRzepkSvcjRw5Mg4fPhxZpklms50Mjm699dYYNWpUPPvss\/G5z30ufvzjHzcrZZcAAQIECBCoJAF9IUCgvgQESCXOdy6IkFeSxo8fHxnonKx25ZVXRi7vncHRxo0bTyaf8p635v3BH\/xBvP3tb4\/nnnsuFixY0KbPHIV\/BAgQIECAAAECBDpXQGstCAiQWkBpKenxxx+PdevWxZAhQ2LJkiXFogp33nlnzJ07Nw4dOhQrVqxoWAI8rxCtXr06NmzYELNmzSqa+8hHPlLcVnf8+PHI1evyM0j33ntvNH59+ctfLla0Kyr4QoAAAQIECBAgQIBA2QUESG0gv+uuu2LlypVFjenTp8e4ceMil+devHhxrF+\/vkhv7cs73\/nO6N+\/f\/FA2Xe84x1FsJSfQ2r8eve73x15y15rbZw2XSYBAgQIECBAgAABAh0WECC1gTAfErt06dKYMWNGTJw4MSZPnhxz5syJTZs2NWll+\/btMXPmzJgyZUqsWrWqyMurQ82X5W6+n1eZvvvd7xblfSFA4JcCtggQIECAAAEC5RIQIJVL2nEIECBAgMCpAlIIECBAoMIEBEgVNiG6Q4AAAQIECBCoDQGjIFCdAgKk6pw3vSZAgAABAgQIECBAoAsESgqQuuC4miRAgAABAgQIECBAgEDFCQiQKm5KdKjMAg5HgAABAgQIECBAoEFAgNRAYYMAAQK1JmA8BAgQIECAQFsFBEhtFVOeAAECBAgQ6H4BPSBAgEAXCQiQughWswQIECBAgAABAgTaI6BO9woIkLrX39EJECBAgAABAgQIEKggAQFSl06GxgkQIECAAAECBAgQqCYBAVI1zZa+EqgkAX0hQIAAAQIECNSggACpBifVkAgQIECgYwJqEyBAgED9CgiQ6nfujZwAAQIECBCoPwEjJkDgDAICpDMAySZAgAABAgQIECBAoBoEOqePAqTOcdQKAQIECBAgQIAAAQI1ICBAqoFJrMUhGBMBAgQIECBAgACB7hAQIHWHumMSIFDPAsZOgAABAgQIVLCAAKmCJ0fXCBAgQIBAdQnoLQECBKpfQIBU\/XNoBAQIECBAgAABAl0toP26ERAg1c1UGygBAgQIECBAgAABAmcSqMcA6Uwm8gkQIECAAAECBAgQqFMBAVKdTrxh16qAcREgQIAAAQIECHREQIDUET11CRAgQKB8Ao5EgAABAgTKICBAKgOyQxAgQIAAAQIETicgjwCByhEQIFXOXOgJAQIECBAgQIAAgVoTqLrxCJDaMGW9evWKefPmxdq1a2Pz5s2xcePGWL58eUyaNKkNrfyy6Pvf\/\/6irdtuu+2XibYIECBAgAABAgQIEOg2AQFSG+hvuOGGuOaaa+L48ePx2GOPxVNPPRUjR46MhQsXxtSpU9vQUsSgQYPiU5\/6VJx77rltqtethR2cAAECBAgQIECAQI0LCJBKnOBLL700pk2bFnv27IkFCxbELbfcEvPnz49ly5ZF\/\/79Y\/bs2ZFXmEppbtiwYbF48eK48MILSymuDAECZRBwCAIECBAgQIBACgiQUqGE14QJE2LgwIHxxBNPxNatWxtqrFmzJnbt2hVjxoyJyZMnN6S3tnHZZZfF3XffHe973\/uKYCv8I0CAAAECXSugdQIECBBog4AAqUSsDICOHj0aO3bsaFLjwIEDsXPnzujbt28RJDXJbLYzatSomDt3bnFb3be+9a345je\/2ayEXQIECBAgQIAAgdIFlCTQ+QICpBJM88rRgAEDIgOkDIaaV9m9e3f07Nkzhg8f3jzrlP1XXnklvvjFL8bNN98cjp3E8wAAEABJREFUb7zxxin5EggQIECAAAECBAgQ6D6BigmQuo\/gzEcePHhw9OnTJ06cOBHHjh07pUIGTpnYr1+\/fGv1tX379vj93\/\/9yNvyWi0kgwABAgQIECBAgACBbhMQIHUbfccOvGXLlmj+6liLanehgKYJECBAgAABAgSqRECAVCUT1bybuWhE81fzMvYJECDQ9QKOQIAAAQIEaktAgFTCfO7bty+OHDkSPXr0aHEp7969exet7N+\/v3j3hQABAgQIEKgBAUMgQKAuBQRIJUx7rlR38ODByEBoxIgRp9QYOnRoHD9+PPbu3XtKngQCBAgQIECAAAEClSagP60LCJBat2mSs23btiJAGj16dJP0XOFu5MiRcfjw4cgyTTLtECBAgAABAgQIECBQVQICpBKnKxdEyCtJ48ePj7FjxzbUuvLKK4vlvTM42rhxY0N6+TYciQABAgQIECBAgACBzhIQIJUo+fjjj8e6detiyJAhsWTJkli0aFHceeedxYNfDx06FCtWrGhYAjwfCLt69erYsGFDzJo1q8QjKEaAwCkCEggQIECAAAECZRYQILUB\/K677oqVK1cWNaZPnx7jxo2LfHDs4sWLY\/369UW6LwQIECBAoBQBZQgQIECgMgUESG2Yl3xI7NKlS2PGjBkxceLEmDx5csyZMyc2bdrUpJV8IOzMmTNjypQpsWrVqiZ5jXe+\/OUvRy7VfdNNNzVOtk2AAAECBAgQqGYBfSdQ1QICpKqePp0nQIAAAQIECBAgQKAzBU4fIHXmkbRFgAABAgQIECBAgACBChcQIFX4BOle1wlomQABAgQIECBAgEBzAQFScxH7BAgQqH4BIyBAgAABAgTaKSBAaiecagQIECBAgEB3CDgmAQIEulZAgNS1vlonQIAAAQIECBAgUJqAUhUhIECqiGnQCQIECBAgQIAAAQIEKkFAgNQ1s6BVAgQIECBAgAABAgSqUECAVIWTpssEulfA0QkQIECAAAECtSsgQKrduTUyAgQIEGirgPIECBAgUPcCAqS6PwUAECBAgAABAvUgYIwECJQmIEAqzUkpAgQIECBAgAABAgQqU6BTeyVA6lROjREgQIAAAQIECBAgUM0CAqRqnr1a7LsxESBAgAABAgQIEOhGAQFSN+I7NAEC9SVgtAQIECBAgEDlCwiQKn+O9JAAAQIECFS6gP4RIECgZgQESDUzlQZCgAABAgQIECDQ+QJarDcBAVK9zbjxEiBAgAABAgQIECDQqkBdBUitKsggQIAAAQIECBAgQIDAzwUESD9H8B+BGhAwBAIECBAgQIAAgU4QECB1AqImCBAgQKArBbRNgAABAgTKJyBAKp+1IxEgQIAAAQIEmgrYI0Cg4gQESBU3JTpEgAABAgQIECBAoPoFqnUEAqRqnTn9JkCAAAECBAgQIECg0wUESJ1OWosNGhMBAgQIECBAgACB+hAQIJV5nocNGxa33XZbrF+\/PrZs2VK8536ml7krDkeAQAp4ESBAgAABAgQaCQiQGmF09eagQYPi1ltvjUmTJsWOHTvikUceiZ07d8bkyZOL9Mzv6j5onwABAgTqR8BICRAgQKDtAgKktpu1u8a1114b73rXu2Lz5s1x3XXXFVeSMu3b3\/52kf7xj3+83W2rWH8CeQWy\/kZtxM0FnAfNRepz33lQn\/PefNR1dh40H779Xwg4D34B0YE3AVIH8NpSdeDAgXHxxRfHz372s\/ja174Wx44dK6rne+5n+sSJEyPLFRm+ECBAgAABAgQIECBQdoHuD5DKPuTuOeDo0aNjyJAh8dprrxW31zXuxfbt2+PgwYNFfpZrnGebAAECBAgQIECAAIHyCQiQymR97rnnRu\/evYtAKD9\/1PiwP\/nJT4rAqW\/fvjFixIjGWbarXED3CRAgQIAAAQIEqktAgFSm+cqrR2eddVacOHGi4fa6k4fO2+wyvWfPnnH22WefTPZOgACBShbQNwIECBAgUJMCAqQqndb8AJ7XlmKp9Hp1yFO3Xsdu3L88950Hv7So5\/PCedDZ50F1tuc8qM556+zvXXkeeHVMQIDUMb9uqT1hwoTwYuAccA44B5wDzgHngHPAOdDSOXDaX1BlnlFAgHRGos4psGfPnnj99dejR48e0atXryaN5n6PHj2K\/CzXJNMOAQIECBAgQIAAAQJlExAglYn6pz\/9aRw9ejT69+8fb3\/725scNfczPfOzXJPM1nfkECBAgAABAgQIECDQyQICpE4Gba25H\/3oR5FXhwYMGBCjRo1qUiz3Mz3zs1yTTDsE6lLAoAkQIECAAAEC3SMgQCqT+4EDB+J73\/te9OvXL37zN3+z4Ta7vL3uiiuuKNI3b94cWa5MXXIYAgQIEOgOAcckQIAAgYoWECCVcXq++tWvxj\/+4z\/Ghz70ocjtm266qXgfN25ckb5y5coy9sahCBAgQIAAAQKdK6A1ArUgIEAq4yzu378\/br755vjOd74TI0eOjI9+9KPF+8aNG4v0zC9jdxyKAAECBAgQIECAAIFmAq0ESM1K2e00gZdeeinmz58fU6dOLZbqzve8kpTpnXYQDREgQIAAAQIECBAg0C4BAVK72FSqagGdJ0CAAAECBAgQINCKgACpFRjJBAgQqEYBfSZAgAABAgQ6JiBA6pif2gQIECBAgEB5BByFAAECZREQIJWFueMHueyyy+Khhx6Kb3\/728UrtzOt4y1roVIEhg0bFrfddlusX78+tmzZUrznfqaX2sdZs2bF6tWrIxf+ONnGV77ylRg7dmz4Vx0COd857x05DxqPdNCgQcVqmd\/4xjfigx\/8YOMs2xUu0BnnQrZx6623xrp164rvKxs2bIh77703PvCBD1T46HXvpEDOYUe\/J0yaNCn+6q\/+KnL+82dDng\/ZZrZ98jjeu1ugc4\/\/J3\/yJ\/H1r3\/d9\/12sgqQ2glXzmqzZ8+OG2+8Md785jfH\/\/k\/\/6d45XamZV45++JYXSOQv8TmLzH5Q2zHjh3xyCOPxM6dO2Py5MmR6Zl\/piMvWLAg\/uAP\/iDe8pa3xJNPPlkEStnWRRddFEuWLCmWlz9TG\/K7VyDnOee7I+dB8xHMmzdPgNwcpQr2O+NcONnGhz\/84XjxxReL7wkvvPBCvPvd747Pf\/7zkd8bqoCirrt4cg478j1h6tSpsXDhwrjgggviueeeK36+5Kq5bfn5UteTUIWDz98Np0yZEj169KjC3ldGlwVInTwPnd3cqFGj4rd\/+7fj8OHD8ad\/+qfFcuC5VHhuZ9pVV10V\/gLU2erlb+\/aa6+Nd73rXbF58+a47rrriitJmZZXDDP94x\/\/+Gk7lb\/o\/MZv\/EYcOnQovvCFL0QGS7fffnv8h\/\/wH+Lv\/u7vIn\/I5nl02kZkdrtAznnOd3vPg+YDyF+Mpk2bFj179myeZb\/CBTrjXLj++uuLYCivKGd7+T3h937v94rvM29961vj6quvrnAF3ct56+j3hPz5MWDAgOJnQZ4TeeUo\/3Dywx\/+sPi54zyorfMsg6M8b\/r06VNbAyvzaARIZQZv6+EmTpxYXBHYunVrrF+\/vqF6bmfaeeedF\/nXwYYMG1UnMHDgwLj44ovjZz\/7WXzta1+LY8eOFWPI99zP9DwPslyR0cKXMWPGxFlnnRWvvPJKk\/Mki+ZVx9dee6145lYG3JnWzpdqXSiQ89vR86Bx9wYNGhRz5swpknbv3l28+1IdAp1xLuT\/63kb3d69e4tbLPP7SY4+3\/P7yquvvhojRoyIs88+O5O9KlCgM86DfObikCFDip8vmzZtahhlXkH6+7\/\/++KPJ\/nzoyHDRtUK5B\/LM\/jNILhHjx6R\/49X7WAqoOMCpAqYhNN14Z3vfGfkXwF+\/OMfn1Ls+eefL\/KyzCmZEqpGYPTo0ZE\/wDKIyVviGnd8+\/btcfDgwSI\/yzXOa7z98MMPR14pyCtGjdNtV49Azm9Hz4PGo80rkfmLT37WIH8ZapxnuyWByknrjHPh3\/ybfxPnnntu5M+O\/GNa49F961vfio985CORf2XOq86N82xXjkBnnAd5a2X+DMk\/oOUtdo1HN3To0GLX94eCoeq\/5F0ieVvdgQMH4r\/\/9\/9e\/O5Q9YPqxgEIkLoRv5RD5+dJXn\/99WjpQbJ79uyJzMu\/GpTSljKVKZC\/xPTu3bv4ZtY8QPrJT34SGTj17du3+Gtve0bwb\/\/tv41+\/fpFftPM9trThjpdL9CZ58GHPvShyFsud+3aFffcc0\/Xd94ROlWgM86F\/LmQvxTn95S85Xbt2rXFrXX5IX0Lt3TqdHVZY51xHuQVw1yUIX7ey7zVLu846dWrV\/zu7\/5u5J0JP\/3pT6PxlaWfF\/NflQrkxy7y\/++8jfZ73\/telY6icrotQKqcuWixJ3mJPTOOHz+eb01eJ9Pyl98mGXaqSiCvGuQvMidOnGi4ve7kAPKHW6bnZ0jacytMrl737\/7dv4s33ngjvvOd75zS\/snjeO9+gc46D\/J7xty5cyOD7vvuuy\/8dbj757atPeiMcyH\/qJLfN\/Ivypdffnmx6EuufppXlPIzi1\/60pesbtXWiSlz+c44D7LLf\/mXfxnLli2L\/N6Qn1\/OgCi\/R2RwtGjRomJl3CznVd0COc833XRTi39Qr+6Rnbn3XVFCgNQVqtokUAEC+Rfkz33uc8UiHv\/v\/\/2\/4nMIFdAtXehigY997GPxK7\/yK8XVglzitYsPp\/kKF8jPoj366KORn0vIRRry1sv8BTk\/v5pXFCq8+7rXCQL5+Ie8nTID5lwAJh8Fkbdd5s+IP\/qjP7LKZScYa6L2BARItTenVToi3e5MgXe84x3x53\/+5\/Ge97wnnn322WKJ17wa1ZnH0FblCbz\/\/e+PK664ovgL4t133115HdSjsgvkwi1\/8zd\/03Dc\/D7w4IMPRl5ZzM+oXXjhhQ15NmpPIL8n\/Mf\/+B+LxRj+x\/\/4Hw0rnGagnIHz8OHD47Of\/WzkbXe1N3ojItB+AQFS++3KUjM\/N5IHyr\/85Hvj18m0k2Ua59muHoGTnyXr0aPHKT+k8odWjx49is+aZblSRvXe97438vaZXLwjg6NcFj5\/GSqlrjJdJFBCszm\/+ZnCHj3adx7kufKf\/tN\/KlYly78Qt\/S5xRK6oUgFCHT0XGg8hFyEofm5kCvb5eqYeXt2Lv\/cuLztyhHojPPgkksuiZzjXNJ7xYoVDYPLQDkDpH379sWoUaPi4osvbsizQYBAhACpws+C\/EGWn0\/Je5GbdzXTMi\/LNM+zXz0CeR\/40aNHo3\/\/\/vH2t7+9ScdzP9MzP8s1yWxhJz+c\/2d\/9mfFgg7f\/e53i78WNv\/lqIVqkipAIOc35znnO+e9cZdyP9MzP8s1zju5nb8IZVCcq17Onz8\/8oPZJ1\/5WbRzzjmneGDwN77xDZ89OYlWoe85xznXOec59427mfuZnvlZrnFe4+2Tv1w3Tuuqbe12jUDOb85zznfOe+Oj5H6mZ36Wa5zXePvkZ9Fa+mFLPvMAAAZdSURBVCPZc889F1k3\/9iar8b1bBOodwEBUoWfAS+88EIcOXKk+ExB867m5wwyL8s0z7NfPQI\/+tGPIn+Zyb\/y5V\/yGvc89zM987Nc47zm21OnTo3Pf\/7zxXOz8sGQud3SD8Xm9exXhkDOb85zznfOe+Ne5X6mZ36Wa5x3cnvnzp2Ry73n7VPNXxkk5\/eKfP5NlsmyJ+t5rzyBnOOc65zznPvGPcz9TM\/8LNc4r\/F2XjHIFTBzJbTmt9Gdf\/758eY3v7lYOdMzshqrVdZ2zm\/Oc853znvj3uV+pmd+lmuc13j7X\/7lX4o7EPI8yKvMjfPyFstcuCEXfMpX4zzbDQI26lRAgFThE58fqMwrRPkX4PwF+GR3c2Wy\/KH3z\/\/8z5HPtDiZ7r36BPIWyVySM293+c3f\/M2G2+zyh9kVV1xRLNGd50GWa210gwYNiry9Kt\/zA9h5W13eWtNaeemVJ5Dz25HzIIOgpUuXxh133HHKK39Jyr80\/+\/\/\/b8jy2TZyhPQo5MCHT0Xsp1\/+Id\/iPzjWd5pkM9Hy+8nmZ7vH\/3oR4sr1j\/4wQ8in7WW6V6VJ9AZ58HJnx3vete74uqrr24yyPz5Mnjw4OIcyO89TTLtEKhzgfoIkKp4kvOHV\/41OC+T5xWBW2+9NfL1h3\/4h8Uyvrlsq192qniCf9H1r371q\/GP\/\/iPkbfI5XYu1Znv48aNK9JXrlz5i5JR3C+enzHZsGFD5OpEmTFz5szi9rz8DEt+6DY\/jHvvvfdG49dtt90W+ZfjLO9VmQI55x05DypzVHrVHoGOngv5GZP\/9t\/+W+SDQidNmlR8L8jvK\/k9Iffz58b999\/fnq6pU0aBjp4HuVrdyc8e5UqG+QysG2+8MfIRAFdddVW8+uqr8cADD3gERBnn1KGqQ0CAVAXzlN\/c8qnIeUXg13\/91yNf+RfhXLI186pgCLp4BoG8FS6v+uSzikaOHBn5F958z1vlMj3zW2si0\/N2y3zuTX7+JLdz9brmr0zPq1RZ3qsyBXKec77bex5U5qj0qj0CnXEu5C\/H+cvwM888ExdccEHxfSXfcz\/TM789fVOnfAKdcR7k7wn5+0IGxflzIf+gdvI8+MxnPhPr168v34AciUCVCAiQqmSi\/vZv\/7b44ZZXGPKVf\/lZs2ZNlfReN0sRyB9e+eH6qVOnxoQJEyLf8y++md64fl5VzB9w+QDIVatWFVlZLuuc7pV1sm5RwZeKFcj5bu950Nqg8harj3zkI5ELd7RWpkLT67pbnXEu\/PjHP45Pf\/rTxfeT\/P6Q31dyP9PrGreKBt8Z50H+vpDPvcqfG43PA0FyFZ0Ibehq\/qzPn\/m+77cBrVlRAVIzELsECBAgQIAAga4XcAQCBCpVQIBUqTOjXwQIECBAgAABAgSqUaDK+yxAqvIJ1H0CBAgQIECAAAECBDpPQIDUeZa12JIxESBAgAABAgQIEKgrAQFSXU23wRIg8EsBWwQIECBAgACBUwUESKeaSCFAgAABAtUtoPcECBAg0G4BAVK76VQkQIAAAQIECBAot4DjEehqAQFSVwtrnwABAgQIECBAgACBqhHoxgCpaox0lAABAgQIECBAgACBOhEQINXJRBtmmQUcjgABAgQIECBAoCoFBEhVOW06TYAAge4TcGQCBAgQIFDLAgKkWp5dYyNAgAABAgTaIqAsAQIEQoDkJCBAgAABAgQIECBQ8wIGWKqAAKlUKeUIECBAgAABAgQIEKh5AQFSFU6xLhMgQIAAAQIECBAg0DUCAqSucdUqAQLtE1CLAAECBAgQINCtAgKkbuV3cAIECBCoHwEjJUCAAIFqEBAgVcMs6SMBAgQIECBAoJIF9I1ADQkIkGpoMg2FAAECBAgQIECAAIGOCTQPkDrWmtoECBAgQIAAAQIECBCoYgEBUhVPnq63VUB5AgQIECBAgAABAqcXECCd3kcuAQIEqkNALwkQIECAAIFOERAgdQqjRggQIECAAIGuEtAuAQIEyikgQCqntmMRIECAAAECBAgQ+KWArQoUECBV4KToEgECBAgQIECAAAEC3SMgQOosd+0QIECAAAECBAgQIFD1AgKkqp9CAyDQ9QKOQIAAAQIECBCoFwEBUr3MtHESIECAQEsC0ggQIECAQBMBAVITDjsECBAgQIAAgVoRMA4CBNoj8P8BAAD\/\/\/lST3sAAAAGSURBVAMATnDan4I\/j3AAAAAASUVORK5CYII=","height":506,"width":840}}
%---
%[output:51849e58]
%   data: {"dataType":"text","outputData":{"text":"TOTAL LOAD: 400\n","truncated":false}}
%---
%[output:8920d87a]
%   data: {"dataType":"text","outputData":{"text":"FOS_tens = 13.8368","truncated":false}}
%---
%[output:5eeedf73]
%   data: {"dataType":"text","outputData":{"text":"FOS_comp = 3.63223","truncated":false}}
%---
%[output:6ba06daa]
%   data: {"dataType":"text","outputData":{"text":"FOS_shear = 12.0415","truncated":false}}
%---
%[output:63973257]
%   data: {"dataType":"text","outputData":{"text":"FOS_glue = 9.44485","truncated":false}}
%---
%[output:1e5fc3ce]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK1 = 3.71787","truncated":false}}
%---
%[output:8c875f30]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK2 = 3.55522","truncated":false}}
%---
%[output:3200f731]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK3 = 3.08793","truncated":false}}
%---
%[output:90d0f8db]
%   data: {"dataType":"text","outputData":{"text":"FOS_BUCK4 = 10.0386","truncated":false}}
%---
