%[text] init
clc; clear; close all;

c = get_constants() %[output:90ec31c8]

if (c.LOAD_TYPE == 0)
    train_load = c.LOAD_FACTOR * c.TRAIN_LOAD_1;
elseif (c.LOAD_TYPE == 1)
    train_load = c.LOAD_FACTOR * c.TRAIN_LOAD_2_0;
else
    train_load = c.LOAD_FACTOR * c.TRAIN_LOAD_2;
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
        train_load = load_factor * c.TRAIN_LOAD_2;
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

function Q = get_Q(x, y) % please input this from the bottom
    c = get_constants();
    [~, NA] = get_moment_of_inertia(x);
    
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

function stress = shear_stress(bridge_positions, y, shear)
    c = get_constants();
    Qs = arrayfun(@(x) get_Q(x, y),bridge_positions);
    I = arrayfun(@get_moment_of_inertia,bridge_positions);
    stress = NaN(1,length(bridge_positions));
    for bpi = 1:length(bridge_positions)
        if y < c.STANDARD_WIDTH || y > h(bridge_positions(bpi),c.MIN_HEIGHT,c.MAX_HEIGHT) - c.STANDARD_WIDTH
            B = 100;
        else
            B = 2 * c.GLUE_TAB_breadth;
        end
        stress(1,bpi) = (shear*Q) / (I*B);
    end
    
end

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
% bending

tensile_failure = 30;
compressive_failure = 6;


[bottom_bending_stress, top_bending_stress] = bending_stress(bridge_positions,BME(1,:),BME(1,:));
%[text] Graphs
figure(name='Envelopes') %[output:0a13cea3]
    subplot(2,2,1) % SFE %[output:0a13cea3]
        plot(bridge_positions,SFE(1,:),'r'); %[output:0a13cea3]
        hold on %[output:0a13cea3]
        plot(bridge_positions,SFE(2,:),'b'); %[output:0a13cea3]
        yline(0,'Black') %[output:0a13cea3]
    subplot(2,2,2) % BME %[output:0a13cea3]
        plot(bridge_positions,BME(1,:),'r'); %[output:0a13cea3]
        hold on %[output:0a13cea3]
        plot(bridge_positions,BME(2,:),'b'); %[output:0a13cea3]
        yline(0,'Black') %[output:0a13cea3]
figure(name='Safety Factors') %[output:1cb36989]
    subplot(2,3,1) % Bottom bending stress %[output:1cb36989]
        plot(bridge_positions,top_bending_stress,'b'); %[output:1cb36989]
        hold on %[output:1cb36989]
        yline(compressive_failure,'r') %[output:1cb36989]
        title('Top (Compressive) Stress') %[output:1cb36989]
        legend('','Failure') %[output:1cb36989]
        hold off %[output:1cb36989]
    subplot(2,3,2) % Top bending stress %[output:1cb36989]
        plot(bridge_positions,bottom_bending_stress,'b'); %[output:1cb36989]
        hold on %[output:1cb36989]
        yline(tensile_failure,'r') %[output:1cb36989]
        title('Bottom (Tensile) Stress') %[output:1cb36989]
        legend('','Failure') %[output:1cb36989]
        hold off %[output:1cb36989]

%[text] 

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":27.2}
%---
%[output:90ec31c8]
%   data: {"dataType":"textualVariable","outputData":{"header":"struct with fields:","name":"c","value":"              LENGTH: 1260\n           TRAIN_DIM: [52 176 164 176 164 176 52]\n        TRAIN_LOAD_1: [0.1667 0.1667 0.1667 0.1667 0.1667 0.1667]\n      TRAIN_LOAD_2_0: [0.1500 0.1500 0.1500 0.1500 0.2000 0.2000]\n      TRAIN_LOAD_2_1: [0.1570 0.1570 0.1430 0.1430 0.2000 0.2000]\n      STANDARD_WIDTH: 1.2700\n          MIN_HEIGHT: 100\n          MAX_HEIGHT: 160\n         LOAD_FACTOR: 400\n           LOAD_TYPE: 0\n    GLUE_TAB_breadth: 4.5000\n                   E: 4000\n                  mu: 0.2000\n        PANEL_LENGTH: 220\n            WEB_DIST: 60\n"}}
%---
%[output:0a13cea3]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAXsAAADkCAYAAAB5eYQpAAAQAElEQVR4AeydX6wVRZ7Ha1AvGvWGYQz4JwomipmHiSPyJ2dnsrIPZB8wTAhEA5sNviAGxgQSwpIJm5AsD6whC4lKRH2QFwkGQiTysOFhL8nO3IiA4WEzM2AiOkEGwjAEMAgI7vk0t459+\/bp26dP\/6nq\/hLq9umu6qpffar629VV1dUTJk+e\/IOcGKgOqA6oDtS7Dkww+icCIiACIlB7AhL72hexMigCfRLQ6bUgILGvRTEqEyIgAiKQTEBin8xHviIgAiJQCwIS+1oUo6uZkF0iIAKuEJDYu1ISskMEREAECiQgsS8QrqIWAREQAVcIuCr2rvCRHSIgAiJQCwIS+1oUozIhAiIgAskEJPbJfOQrAiLgKgHZ1RMBiX1PuBRYBPwhsGvXLoPzx2JZWiQBiX2RdBW3CGQk8NJLL5mDBw+auXPnjolhy5YtZnh4OHCHDx82hI0Gev31182MGTOih7XfYAIS+wYXfnOz7nbOEfgVK1aYgYGBMYYi9M8\/\/7xZs2aNabVageATlnNsYH7PmzfPnDhxwh7SVgSMxF6VQAQcIkCLfPv27eaBBx4YYxUijtAfO3bMfPrpp4H\/zp07zeXLl82iRYuCff6sWrXKDA0NmUuXLrErJwIBAYl9gEF\/RKA4Ak8++WTQd45Y21Q4tm\/fPkNL3R5D6JctW2bomsHZ43Y7bdq04Ofx48eDLX++\/PJLc+rUKfP0008b4iQOjr\/55pts5ESgQ0Bi30GR6ocCiUDPBBBkTnrjjTeC\/nVEeevWrYFIb9iwAa\/AIdB0zYSPBR4jf6ZOnRr8+uqrr4Jt+M\/g4KCZMmWKmTVrVtBXT5\/+Cy+8EPzWIG2YVHN\/S+ybW\/bKeYkEli9fbk6fPm1Wr15t3n33XXP16lXTTdT7MYt0uGHgeDo4efKk4Vg\/cercehCQ2NejHJULDwggugj+N998IwH2oLwym+joiRJ7RwtGZtWPAN0p06dPN48++mjQh190Dnly4AZTdDqK3w8CEns\/yklWek4AoUfk169fb1599dVgtk14cDZN9s6dOxcEswO1wc7IH2bknD9\/fmRPGxEYS0BiP5aJjohArgTsLBxEnimTDNiuW7cumEEzWvCTk7UDszNnzuwEZLCXmTjMyCHejod+iECEgMQ+AkS7IpA3AQSe7pSwGPN78eLFPQ3SEg9z7Bl8tW\/Nrly50jATZ\/\/+\/XmbrfhqRkBiX7MCVXbqTYB+eKZVrl27Nnh7FuF\/7733Oi9Z1Tv3yl0\/BCT2\/dBz51xZUjMCiPr8+fNjRRw\/RB7HXPqPPvqoZrlXdoogILEvgqriFAEREAHHCEjsHSsQmSMCIiACRRCYUESkilMEREAERMAtAmrZu1UeskYEREAECiEgsS8EqyIVgToRiM\/L0uvXzVvffhs4G2L9tWv2Z7ANh7Fho2GCgPpTOAHvxZ5paH+97z7zt4sXDVv25e58xajuHAq\/OvpMoG78\/2\/9evOXp54KrjWut22TJpnfPPts4GxeX\/\/FLzr+0TA2bDgM1+zJZcuCaaQ2jjps+6w6hZxeiNjzVmC4wHhVPGo9bxUeOnSoU8hxYVibOxwP+9F42H+43Zr42eTJ5r\/agj\/jmWfMvT\/\/udn\/y1+aVqvllSMvvtkcZ29Z+aBukJbLLo6Pb8ce3rDBcF3d+N3vzMcnThiuNRzX3eNffGFwNk\/8xs+6cBj8rLP+XLN\/euedIP5729etjaeILfWkiHjj4nSxbuYu9gg9md+2bZthy+fTWBMkLOYI\/ebNm419G9CG4VwKBIewL1myxNh4PvzwQ8O+fXOQMFH3RruFTyXaPXGiWdp+xKRl8fmlS9Fgzu632jcnZ43rwbBQPno4S0FdI0B3C9fQpY8\/DgT+uXZL\/rf335+rmVyzCwcHg\/i5bkmvqGu26fUyV7G363QMDw8b+6IHr3gfOHDATJ8+PfhwAzXFfkLNvuJtw\/DJNW4ExDNv3rxg\/W8bDx92YHnYBQsWEEWiowJRMa3wU4FwVN7EE+UpAiJguE64Xpa2G0xcQ1xLZWDhuiW93e3GGukfuHy5jGQbk0auYt9tvQ9W67tx40YH6iOPPGJY0xuRtwePHDkS\/JwzZ07wxR3W+zh69GhwzP5hn6cEbgj22HhbW4GoRE\/cvh30JxbVchjPFvmLgOsEEPqyRT7KxF6zHEf02cr1TyBXse9mjl2lj1X7aLXzMeWzZ8\/GBn\/ssccMS7jiyU2CbdgNDAx0\/MPH0\/zmERTRp+WA4FOR2KY5V2FEoM4EaAhxLSD0ZbXkx+NJ985\/trtmuU7HCyv\/8QkULva0wumeibbkxzetuBC0HKjQVvipTFR0WjXFpaqY60KA8aThdleldeGxJh\/ziMBT\/7kmcC7lgWt14YMPBk\/kLtnloy2Fij2teD7WAJgdO3awKcRx0WWNmMpkRZ9Kb4U\/a3w6rxwC\/ZR5PxYi9MuWLTNMGGi1B9TtBAKfBZ\/571wD\/XAp8tzf33OP4SbEtYn7MS396oVAYWKP0G\/dujVYa3vjxo2xq\/f1YmhSWC66JP80fog+FYpKv3tkgIiKxYWQ5nyFKZdAHmXeq8XUaSYOHD582DBhgPOZQDDcbuXzARH8OeaD4ymW+o2t1Hm2LruvJ0wIZuzYbh2eRFy210XbChF7Kn03oWcQ9+rVq4ZB2jggZ86cMfTt4zd16lQ2oxwDvdZ\/lEeOOwg\/FwCOaLkoVLkg0Ww3e\/bsoPFy\/PjxUSBYcpgPkVC3R3k4uIPIU5eXjsy0cdDERJPstbl7pEGmGTuJuEZ55i72SUJvU2ZwNjqrhlk4+DMrh29p8k3NWbNmcajj2C+771+Duh38dfqRKS\/hxkf4hUBfunAQ+n+7di3oEuEpNhMER06yov\/47duGm5cjZjltRu5iv2nTpqD1k9R1Y+fXr1q1KoDDIO7ChQuDl6yYjkkLaWhoyMyYMcPQR0ogttOnTzcHDx5kt3RH5eICobVvWxVUMi6g0o1RgpUQYKYYM8lWrFhhqN8tj\/rsqatLPW3NJxU21yR9+jx9J4WTnzG5ij1vtyLIXBDbt283w+2+zLBDsIGOoHOx0LrHn7C02Hkcxh9HnyiDYAyGEYbt3r17Oy9rEaYqh\/Aj+lQ0LiAqGhdTVfYo3fII0I0Y\/gyg7bNnxhmNlvIsSZ+SrZvU1\/Rn+ROSp28c16E\/Vpdvaa5iT8XnM2mtdosnziHgNosIPp9ds+H4ILP1s1vCW3+27Fu\/qrbRdLmAEP7dI32IVDj1I0Yp1WcfsY+OGTHO1M\/7H0XRsXPnqaO4otJxIV6uPxemaA6PNHBdYBK1IVexj0bepH3b2kf4v77rrmBesG1RNYlDnfOKqPuSv7DQ+2Jzv3bSnVO14NMoxfWblyLOl9gXQJVHSkR\/d7u1j+DT2mdbQFKKskQCTB4gOTuZgN84+vLjWvz4VeWob9TBqtKvKl0En6cYrrnqnrCryn1yuhL7ZD59+dLap+Jx0UWFXwO7faGt5GS6HlmplckEtn+ecSi6LjmOfyWGRRJF6KhvkcON2bVz8n\/1\/fejPqzSGABdMiqx7wIm78NR4V96\/Xqnq0fCnzft4uJjEgGruDKpYLjdP8vEASYScLy4VNPHTIsesePpMv1Z9QxJI4vrTNfXnfKV2N\/hUOrfqPD\/+uZNCX+pJdBfYkwUaIUmIbDfX4yds\/v6YbsteJrsK6IanYzg827Br9rXWI2ylSkrEvtM2PI7CeFndT8qJRepFX4exfNLRTE1gQAvGFGHmpDXXvLItXXgypVeTqllWIm9Y8VqhZ8KimmIPo7Hc\/blRCCOAPVDQh9H5s4xricY3dlr5l+JvePlTiXF7Z44MejqscIfXaDN8WzIvAIJUCeoHwUmUYuo\/zJhgrFdXbXIUI+ZkNj3CKyq4HT3IPo4WnBP3Lol8a+qMBxKl9YqQk\/9cMgsJ03hqZkZOk0dsJXYO1ktxzeKiovw47jYo+Lf1Ao9Prl8Q+zatcvs27fPsABgvjGnj00zb9Kz4nphwDb9GfUJOcHUJy+NzQmtuqj4hwd6af1J\/POvHsyxZ7G+\/GNOFyPlylNeutAKZQn8\/u67G7lSptMtey6m4eHhzoJq7NsC07Y7gTTij1DoBtCd4Xg+vFTFy1XjhSvKn3563hYtKv46x0vDiOUkmjbu5azYI+xLliwx9rNvvLjCPitr1rkiFpG3qPjTGtzdHvANt\/4RD90A0tNneW5Waj158mT6k3IKySBjyS9O5WS5O9HQnbP0+nXTpPn3Too9\/Z98\/u306dOdJY15cYX9BQsWuFNjPLYkegOg8ne7ATStBTResdIQYSnvqr6toPn045VQOn\/qfJPqtpNiP2XKlOADKEePHh1VauyzBj6P0KM8tJMLgW43gPDgr30C4CmAC6VpXUG2ITLc7l5kSe9cwPcQCdx3t5\/KejhFQcch0JQ67KTYT5s2LSiec+fOBdvwHxfXDQ\/bV7ffcTcA2w3ETSDaFWRvBnQ1cDOoG4+VK1cGWdq5c2ewLfMPQk96lAlbuf4JUJeZndMEwXdS7PsvQsVQNAEEh4EuHI\/DYUfL83\/vucdwM0CguAGEHcdw1kZuCj5cbIwX8UWqPXv2GD6dae0vc4s4lZleE9Ki7iL4efTfD7ef+HAucvNe7F977TUzMDDHXLo0re2mmCtXrshVzODfv\/\/e4P7pJz8xT911lxloC3\/Y\/bMxBmfL6q0bN8yh774zz\/397+YfLl5MdITBzb19ux1Luf9nzpxp+OTm2rVrOzPEmHpJ1+IHH3xguBkUZRE3x98MDhYVfePjRfBZP6dfwW+NLJDnIlB3xT4lrXfeecdcuLDRTJjwZvuM\/za3bn1hbt68kegIg\/vhh\/8xDz74YODuvvs\/gq3d1\/YOlyI4nJ80yeBs3H\/66U\/N5yPuD5MnmyRHuPn33mv+9do188wzM9plXt5\/ljG2F7PdMhuHWTmvvPJKZzJB3hYh9Lw4xQycvONWfD8SQPB5yvzxSL1+OSn29hufU6dOHUM77otAg4ML2wO6C82kSc+ZSW03efLPTJIjzMSJu81dd33dif\/mzV+bixf\/NspduvR5+2nhc3P58gFz7dr6Tlj9qJYAXUiIX7VWlJM63V+7J040mlNfDm9SYbyJbd2ck2J\/\/vz5tsBeNrNmzRrFm31aUXl8Eei++94w99\/\/20783DCiNwh7UyBQ0s0Af90MoCCXJ4HPL10yvO3JzS3PeGsUV+5Zea791FnX9XOcFHsGv4aGhgz9ocxppkTZVjG3mZsCNwJcLzcDngp0A6Dk6u2WL19uFi9eXNiALQPg9SboXu7ozslrwNal3Dkp9gDiJSreml22bFkwGMZ27969hfWLkmYWx82A86I3A7qJok8D3AC+\/fYtgsuJQCIBum+a0lWVCKIiT56o6tZ\/76zYU8YIvh0IY8s+x31w3ATibgC3bj0xZlyAMQEf8lQnG13OC0KvfvpqS4gnqrqtn+O02Fdb3Pmn3u0GwEBxgVZp6AAAEABJREFUeHCYJwB1AeXP34cYGRxk1o1a9dWXFt05S2u0fo7EvuI6xQ2AgeLweEC0C0jiX3EhlZi81r0pEXaKpOjOof8+RVDng0jsey2iEsJzAwh3AUn8S4CeMgnWxuFjJcMjb0qyZfJAytMTgwWzb+65JzGMPMslQHdOXWbnSOzLrTuZUpP4Z8KW+0kI\/datW4N4mTDQarWMnUSQl+Cr+ybA69QfunPq0LqX2DtVrdIZk0b808WkUL0QmD17thkcHDThtXGYNMBbtPPmzTPcDHqJLxyWQVkJfZiIW7\/pzmE8JaVVTgaT2DtZLL0ZFSf+dsCX\/v7eYlPobgRY0nj+\/Pljpv+ePXu22ympjiMiiInekk2Fq5JAtjunksRzSlRinxNIl6JB\/O2AL\/39Ev7iSofW\/NNPP22uXr2a+cUqBmURk+KsVMx5EKA7h3GVPOKqIg6JfRXUS0wzKvy09BF\/tpre2X9BvPjii4ZVL\/mwTpbYEI9wiz5LHDqnPALMvfdhOe44IhL7OCo1PYbws94PrX5a\/PYNXwl\/tgJnSeMlS5YY+uzpu88WizHqq89KrvzzaN37OlgrsS+\/vjiRIsJvp3dGhV9v9I5fRAj96tWrDd9FZn2c8c8YG4JBWS1yNpaL60d46a3bUgpMxcW5mAeJvYulksWmPs4JCz8tf6JSVw8U4l0eQs+gLKKxe+LE+ER01FkCz02aZJZevx5rX6vVMrhYz4oPFiL2W7ZsCRYvGx558WTXrl1jsjl37lxz6NChTri4MMxdtnGwZX9MRDqQOwHb4kf4w109uSfkYYR5CD3Z5kUddd9Awk\/H7Clu2D5Zn7vYI\/Tc2bZt2xbc4dasWRMMYIXFHKHfvHmzOXbs2KgwnGvhIez0h9p4eHmFfS42G0bb4glY4aerh9Y+rvhU3UyBertixQrTT9cNOUMkEAsNzELDT8fsKW7Y\/X7GsMzcTzAmv+TsNDRa4cxJJmY+NHLgwAHDWvRWqBctWoSX2b9\/f7C1YZ5\/\/nnDBUU8vKTCRWXjYQCM\/QULFgTn6E+5BOjqYWAXR8qIPgO7\/G6Ko94+8MADwXcWqONhx1MqdTcNC0QCsUgTVmHcJcAN26fB2lxb9nx0hA858K3OcBGdO3fO8DlBe+yRRx4x0S9OHTlyJPCeM2eOmTJlSvCmYnQ6G\/tMc0t7UQUR6k8hBBB9WvsIflOEn3rNU2uc42UrGi3jwbat+vHCyd99AtywuXH70rrPVey7Fc\/MmTMDL74tS6ud1lG3tw4fe+wxM23atCA8N4ngR+jPwMBAxz90WD8rIEBrn359K\/yIPk7z97sXBuKASHQP4aaPrIon4FPrvnCxpxVO90y0JR+PTkd9JYDwI\/o4DerGl6Ja9fFcfD7KjZsb+NIus3NcyluhYk8rfv369UF+d+zYEWz1p\/4E4gZ16e6pf86Tc4goIA7JoeTrGwFa940We4Se5WBZJXDjxo0mTX9m1kJmoCzruTqvOAJBa3\/yzwytffr36eJB9PPo5vGtzNWqL66eVR0zN3Bu5K733Wdu2TNNkgvOOj7ogMADnm03oWcQl0WjGKQlbNSdOXPG0LfP8alTp7IZ5Rjotf7Wo9Vq2Z\/aOkrACj+if\/36UmOFP6u5VZY504JtvWfL\/nj5QAwQhfHCyd9PArTuXZ+Zk1nsozMTmIWDkCcJvS1GBmejs2qYhYM\/s3LOnz9vLl++bGbNmsWhjmNfff8dHF7+QPR9HtRF2Hnfo5f3P9Sq97Kq9mQ0N3Ju6C637jOLfTcSmzZtCqZNJnXd2Pn1q1atCqJhEHfhwoXBS1Z093DTGBoaCuYzc3ERiC1z9Q8ePMiuXA0IIPx08eB8GNSlIZPl\/Q9EADGoQZEpCwkEXG\/d5yr2vDSFIDO1cvv27Z2lEHjUxSHYsELQuRnQuuc4YWmx87SAP46XqHhrls+\/EYbt3r17x3w4grBy\/hMID+rSr99vN08RRLK8\/6FWfREl4Wac3NC5sbtpnTG5ij1vu77wwgvBEgj0qUYdAm5BIPi8iGLDxK0cSHjrz5Z9e7629SRAaz\/azYP45zGo2y+xLO9\/cPEjAv2mrfPjCbh2lNZ9txUxq7Y1V7GvOjNKv14EEH66eBD\/PAZ1y6bz8IYNhpUty05X6VVHgBv70uvXqzMgIeVaiD3dPHLDY7rN6sTkj3\/8zvz5zyfNqlX3BzN56OZJqNdOeP3L\/v2mNfiP5tlnnx3lBgbmmKxOcfXGrgpej5tnDTd6JyphyAjvxb7VurN+tLbN4PDhhzOCefu0+HGhutzbzxJC\/2HyZHP+6mZz4sSJUe7ChY0mq1NcvbGrgtdf737bPHn4cAk1rLckvBf73rKr0CKQnYB9vyPt+x+kxMAz27DjWFYXjoffWePhPM4PO45ldeF4+J01Hs7j\/LDjWFYXjoffWePhPM4PO451c+FwrvyW2LtSErLDeQJ6\/8P5IpKBCQQk9glw4r10tKkE9P5HU0u+Hvn2Vux5wYUlGuwgJL855lKx8N7B4XbfnbXRbu37BtiKzdhu\/fjNMfysY5\/jSWFs2Dy3Nt2wvTZ+jll72LJv\/eyWY\/hZx771s1uOWX+27Fs\/F7dM\/016\/8MyIy84yo1jruVFdfP1URMa4uodxyhD69h3rRx7scdLsefiYe0d1thhYJYXrsg0b++ydcXRt8taPnyaETutQzCwMU0+0oQhriIcPHnxLRo3lX68JQPyChNN24V9ys+WJVv2savKsiL9Xpzq5hKTtORFmvqbxNtFPy\/F\/sUXXzQPPfSQsUsn8Hi9Z88egzDRYnEFNB9iYY0f+nrjbEqTjzRh4uLu5xjLV\/CZvRkzZoyJBkEbb8mAvMKMSdzxA1WUVVYkqpunO2\/jc7M+ffq0sZ88TVN\/s3Kv8jwvxZ6KeuHCBfPZZ5912PEbYbVfxep4VPiDlT1PnTpluBnFmZEmH2nCxMWd9RhCv3nz5mAhuvfff3\/U5ySJc0qKT0bmFYb0fHJll1U\/bFQ3j47CF\/7kaZr6O+pkT3a8FHsqKl04cSKKnwvsEU2eNFg+wvb5seXx0NqHrePlI00YG18eW7uMBauYXrlyZUyUaZYMyCvMmMQdP5BLWZWQR9VNY86dOzeG9MDAgKHu4vBMCoO\/b85LsfcBMhWGynPy5MnOWkF2YC8s+D7kRTbWi4DqZr3KM21uJPZpSfUYzi4KF17gjb5BxJ8+b\/oFe4xSwUUgFwKqm7lg9C4SiX3JRcaHW\/hUI\/2C+Sat2ESgPwKqm\/3xc\/1sL8WeSsma+XGtY\/xch27tw9bx8pEmjI2vjG2aJQPyClNGfvJMw7Wy6idvafKSJkw\/NvR6bl71Lk08vdrmQngvxZ7v1DL1cvbs2R2G\/KbFfPz48c6xKn\/QL88LVdGpoAzi8aEWBkLT5CNNmDLzyTRSZj3xichwuuzbfOUVJhy\/D79dK6tuzFQ3kz95mqb+dmPr8nHE3mX7Ym375JNPDFMvX375ZUPrHsdvxIb+yNiTSj4YtZHkt2zZYviSl30\/IBomLh9pwhB3WY4ZUENDyZ+MzCtMWXnKKx3XyqpbvqJ2Ek51c\/qo93bGq+Mw8815KfaIybp16wLWzHDBsbNp0yY2TriojUy75G3Lt99+u\/MyRzRMXD7ShCk7www0YytvLpMvttFPRuYVpuy89ZOei2UVl5+onZSh6ubeznUJszT1l3A+OS\/FHsBUWOaCU0lx\/OYYfq447MEu7MMx5z765BENQ3iOhfPAPseJA8dvjoXDFPEbW7GZih+Nn2PYYh37RYWJxuvyPuVC+Vgu\/OaYazZjE7ZZOylnyjts56gwrZYhPMd6DRMOn9dvbMXmIusdcVs+bNnPy\/4q4vFW7KuApTRFQAREwFcCEntfS052i4AIiEAPBCT2PcBS0CwEdI4IiIALBCT2LpSCbBABERCBgglI7AsGrOhFQAREwAUCLou9C3xkgwiIgAjUgoDEvhbFqEyIgAiIQDIBiX0yH\/mKgAi4TEC2pSYgsU+NSgFFQAREwF8CEnt\/y06Wi4AIiEBqAhL71KgUsF4ElBsRaBYBiX2zylu5FQERaCgBiX1DC17ZFgERaBYBiX3v5a0zREAERMA7AhJ774pMBouACIhA7wQk9r0z0xkiIAIikEzAQV+JvYOFIpNEQAREIG8CEvu8iSo+ERABEXCQgMTewUKRSU0moLyLQDEEJPbFcFWsIiACIuAUAYm9U8UhY0RABESgGAIS+2K4VhGr0hQBERCBrgQk9l3RyEMEREAE6kNAYl+fslROREAERKArgUDsu\/rKQwREQAREoBYEJPa1KEZlQgREQASSCUjsk\/nIVwREICCgP74TkNj7XoKyXwREQARSEJDYp4CkICIgAiLgOwGJve8l6L79slAERMABAhJ7BwpBJoiACIhA0QQk9kUTVvwiIAIi4AABp8XeAT4yQQREQARqQUBiX4tiVCZEQAREIJmAxD6Zj3xFQAScJiDj0hKQ2KclpXAiIAIi4DEBib3HhSfTRUAERCAtAYl9WlIKVzcCyo8INIqAxL5Rxa3MioAINJWAxL6pJa98i4AINIqAxD5DcesUERABEfCNgMTetxKTvSIgAiKQgYDEPgM0nSICIiACyQTc85XYu1cmskgEREAEcicgsc8dqSIUAREQAfcISOzdKxNZ1GwCyr0IFEJAYl8IVkUqAiIgAm4RkNi7VR6yRgREQAQKISCxLwRrNZEqVREQARHoRkBi342MjouACIhAjQhI7GtUmMqKCIiACHQjcEfsu\/nquAiIgAiIQC0ISOxrUYzKhAiIgAgkE5DYJ\/ORrwiIwB0C+us5AYm95wUo80VABEQgDQGJfRpKCiMCIiACnhOQ2HtegD6YLxtFQASqJyCxr74MZIEIiIAIFE5AYl84YiUgAiIgAtUTcFvsq+cjC0RABESgFgQk9rUoRmVCBERABJIJSOyT+chXBETAbQKyLiUBiX1KUAomAiIgAj4TkNj7XHqyXQREQARSEpDYpwSlYPUjoByJQJMISOybVNrKqwiIQGMJSOwbW\/TKuAiIQJMISOyzlLbOEQEREAHPCEjsPSswmSsCIiACWQhI7LNQ0zkiIAIikEzAOV+JvXNFIoNEQAREIH8CEvv8mSpGERABEXCOgMTeuSKRQU0noPyLQBEEJPZFUFWcIiACIuAYAYm9YwUic0RABESgCAIS+yKoVhWn0hUBERCBLgQk9l3A6LAIiIAI1ImAxL5Opam8iIAIiEAXAiNi38VXh0VABERABGpBQGJfi2JUJkRABEQgmYDEPpmPfEVABEYIaOM3AYm93+Un60VABEQgFQGJfSpMCiQCIiACfhOQ2Ptdfn5YLytFQAQqJyCxr7wIZIAIiIAIFE9AYl88Y6UgAiIgApUTcFzsK+cjA0RABESgFgQk9rUoRmVCBERABJIJSOyT+chXBETAcQIyLx0BiX06TgolAiIgAl4TkNh7XXwyXgREQATSEZDYp+OkUMhL7LEAAAFZSURBVHUkoDyJQIMISOwbVNjKqgiIQHMJSOybW\/bKuQiIQIMISOwzFbZOEgEREAG\/CEjs\/SovWSsCIiACmQhI7DNh00kiIAIikEzANV+JvWslIntEQAREoAACEvsCoCpKERABEXCNgMTetRKRPSIgAiJQAAGJfQFQFaUIiIAIuEZAYu9aicgeERABESiAgMS+AKjVRamURUAERCCegMQ+nouOioAIiECtCEjsa1WcyowIiIAIxBOwYh\/vq6MiIAIiIAK1ICCxr0UxKhMiIAIikExAYp\/MR74iIAKWgLZeE5DYe118Ml4EREAE0hGQ2KfjpFAiIAIi4DUBib3XxeeL8bJTBESgagIS+6pLQOmLgAiIQAkEJPYlQFYSIiACIlA1AdfFvmo+Sl8EREAEakFAYl+LYlQmREAERCCZgMQ+mY98RUAEXCcg+1IRkNinwqRAIiACIuA3gf8HAAD\/\/5CR+pcAAAAGSURBVAMAFD8mqF39ofUAAAAASUVORK5CYII=","height":152,"width":253}}
%---
%[output:1cb36989]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAXsAAADkCAYAAAB5eYQpAAAQAElEQVR4Aeydb8wVxb3H5zwqhorUIAXBWvBFqaZJm4uosdrCG180UBoD0VyapkmTtomVRBPL9YVJSUqaXmKqUWti64vaRm40qFFBTXwDGjUIeluNf4r\/wBtA8V8FFAX\/3OczD7\/jnH327LN7nt1zZvd8jfPM7MxvZn7z+e38dnZ2zzIyY8aMLxTEQOeAzgGdA80+B0ac\/hMBERABEWg8ATn7xptYAxSBSRJQ9UYQkLNvhBk1CBEQARHIJiBnn81HpSIgAiLQCAJy9o0wY6yDkF4iIAKxEJCzj8US0kMEREAEKiQgZ18hXDUtAiIgArEQiNXZx8JHeoiACIhAIwjI2TfCjBqECIiACGQTKNXZ\/+EPf3BPPvmkI052Sx5lYbj99tuTYkN9DI+QTzL9yCOPuPPPP9+tXr3ac966dau79NJLczOjLm1QP6yUzKdN2r777rvdmWeeGYp2TdNmN32TlZL9Jcvt2HjQNnnEyT7SjovoTbtlBdM37D8tL09\/Nl+I88gjg2ySR6gLMhZgybmALSyvdrEULkSgNGfPSXPOOee4I0eOuGeeeaatBPmcVIsXL27nWWLBggWOMmQsT3F3AtOmTXPr16933\/rWt7oLdSnBgVOXNkKRtPzt27e7d955x82dO9ctW7YsFE9N49BWrVo1roy+6JM+rJA0eZRZXlqM3Pz5892hQ4fcU089lSbS6DzmEHOJOTXR\/OCCjFNPm2PY8M9\/\/rNfJBgwLgpp9rJyxc0kUJqzP++88xwTGCeBswAXJ+GaNWt8PsdpgTrIIJtWrrxOAlOmTPEO8IILLnBM7rvuuqtToISj119\/3b388su+pUWLFvm42x9zyt3K0feyyy7LfYdg7SxcuNBRd+\/evW7btm2WHXX8s5\/9zGGXFStWOBhORlnmEHOJ+cHcymqLCzJOvZsMbVx++eXdipU\/JAS8s2fCctvOLeA111zjWCWQJuRZeeOolyxZ4pHhJOxED09CVmhXXnmlnwxMiOuvv97fBVBp5syZ7txzzyXZDqwW6d8COtGPCYQ6c0sayptsKEM7rGisPmnyGB\/1bfzk0ZbJEXNMPu3eeOONfguFY9qgPNkPbSZXYxyTTz0LHJNPG2H4\/PPP3RdffNHO2rlzp4MdDMn8zne+43VAZ\/q++eab\/bG1S8yYkEX3xx9\/3F111VXeeZLHqg6ZtHxr01aW3\/zmNzvahkFohx\/84Aftdl988UWHrvRBYGXKOGbNmuX+\/ve\/+3bQ4\/jjj6fYoYf1h57oRPt\/\/etf\/YUMoalTpxL57aqVK1f6NH9g8eyzz5L0Fz\/4EMjH8d1xxx2+P9ok0K7pvXr16o6yJ554wm3ZsqWdZzr5xo\/9wda0EwbyjhX7KByD9eULUv5gn7CtUD\/EmUPMJdJLlizJvFiefvrpiPn5xLxifhHgy8WSQpj8+Mc\/9nObRQJ5XARuuOEGn0cZ5yM6cY6jD+mQxUQ602ZShjbgQlkYYEdZGMgLZZQul4B39mGTGJ0Tw\/I4IbjtxqlYXjLGUeOwyd+zZw+RD7YqZAJee+21HSs0VqQbN270J+if\/vQnxzGVcH6cdGzxcGwBnXACaXpwUofyyHLr+utf\/7rtiGiHk5yTkbQFxkd9VpGWR1uc7MkJS7uMFTkcGQ6R9nBgYX3aDJkxpnXr1o27w0GOfMpp82tf+xrRuIA+V199dTsfnnbwox\/9yHGrb8cWMyb4orPlFYlxsieccIJrtVod1Wivmx3OPvtsh65WASYffvih4+J13HHHWbYbGRnpuJi1C0YTtB+28eqrr\/pnFGmMv\/3tb4\/WGPv\/rLPOcrCEKf21WuP15pz4\/e9\/7y8yY7XG\/rZaLXfiiSeOHYz+RW\/OHTvXcEKcO6NFHf+TR1lHZo4D6mCfUJRxo5+dC5TZXGJu2XlHfreA3kuXLm0Xc8HgLgPHf\/HFFzu7OLYFuiToC30o5u6Cu4w8OjMXkuOiDewZOnzagh1lYSCPsjBP6fIIjCQdGk7MVgfEHCdPomT3s2fP9k4V2bfeessX0y4TjwNWF2m34jfddJNfwZmjR5bbTerRFv1zotqKDT3StgRwfshwotEX7dDGrl27\/J0E7dAe+bYKIm2BOtSlL1Yy5HOyc2dCOgyUI8eJuXv3brd8+XJfzIqWfNqhPXS1icdtOPqgA7ogR8wx+Zdccolv4ytf+YqPcYatVqez+vrXv+4vFoz1lVdeacvBmYNPPvmEyNH3jh07fJqxnnTSSe6jjz5y99xzj\/v00099Pqtt9L3wwgvd3\/72t7bjfe+999r2+OEPf9h29Pv37\/ccYUz\/jM3s8Pzzz7fr+8ZH\/9A+Dnc06XUO7fDZZ5+R7ets2LCh3Z\/PPPYHB0OSvl566aWujFutLxnxHAOWjJH+qQ8nGJMmn3JbgHzwwQfu6NGjFLW5IEsdMhkjW0nw5e6GPJhhOwJp8rjQhg6avKzABYT6yNi5ZFzRz84FyplL6IQuzDHy0sK9997r724ow7HaaplFU6ibOX\/6RRa+9M0F4c033yTLB\/rk\/ERPynD+pCmkLmnqUT\/U2dhyDjIPkEOeevNHn78w9rJ50rZCPgIjGDIU5UQx50vMMeU4v\/DEIc8CToU0JwkOkHQvgfbph7r0S\/+kuVDcf\/\/9JF3aKufpp5\/2dw2czHbriy6bN2\/2dViZmAOZM2eOz7M\/yN15553tPdZbb73VO0zK7eQlTTh06JBjYpEmhE7c+kIHtgQoZyyMiTSBSfuLX\/zCPyxjbFwwmBBsnVGeJzDWffv2edFWq+VYMTPp2Ipwo\/\/BBweMgx499A6byYddWq0x54jDNX3fffddv\/JGlomLvoRTTz2VLF+Go2SSptmB+rSHsDn4VmusH\/IIBw8eJHLYAV054IJGnAyUYxPyDxw44M444wx\/wSDPdA4ZIwcDYgLtcnz48GHH9pYxZsuKclbwXAy++tWvOttOogw7IEsddEA2GXCktvK0\/XlWzHBJynY75gLCeUAfdi5RH7tShwsLrEljM8ZN2uYY6WSg\/l\/+8hd\/lxyWYU+2aXC4ONqwLCvNxZnz02SK6Ewdzvu1a9eSdJzbxjZsk8IyeNKOQj4CI8kVg906WnU75gSdN2+eZXfE5kCZnOZkOgRyHtA+\/SBu\/ZImZK1ykrLIM0mYLKSzQlIOR8JEpA6TxSYex8nx2QREZ7YZuEARWNUgTz5j2rRpU\/sCQptMQOTMcSBLoH3irIBDYtWNDI6NmHoPPvig74M+WUW1WmMOFwdsF8BWaywPZ2j6EnNMO7SHvgTaIa\/Varnp06c79t05TrMDfVD20EMPeR1Ih4FnDHmdDXchbB9RHzvAizT6oCvcCMaYMvTG4XFRI00e21DGGXm4kY+j5+JFutUa48EdTjf9OB\/s4k0d2qG95KqZsjzB5grjStMvZM1cwra0a\/VIpwUcKbrZijuUgZ0tMsL8bmlbTFi59T2RzlyMmU\/Uw5HDKXmhKZsnfSnkIzCST6y4FEZlslKTKz2rRdJhYI8veTKE5U1Jw4Lb4eREZHIyIeDAWN9\/\/30ix0oYp+QPjv2Bpe254hCOZbcjLnjm1Fkdsn1DIe0899xzJCsPbI0wTlZyjz32WLs\/nDerw3ZGBQm2IegbDlnNs3Xzm9\/8xtlKGlkudlxIcOBnje79kxcGthsZE+eq5ZvjS3u2YzKDiLnocbeBvgTTGX25E61SJ7vgsD1n\/XChMbbmA+rE08ZRKI5UeISVWqibrVYtz465YudZKVs9Yts75kTj4ZkZmzJWUrxdYScDDo\/26Ydy65c0gTsQZClP6kx5r4E2WclafVby6MsxDhZHTTotmGNBJ9vjZIJZwJkzAaxuOBFZmbISpSz5tgXO\/ic\/+YnfJ6dd2kcnW2FRh2Arapw\/K28eGCPLVg7bFciwnXHfffeR9PvkJNh2oV30JKYO+ehKCO3AxYLVJatMZEI7sEL++c9\/7p\/XUJbUjzzqE6eVkT9RyGJsFxQcuLVje+7YjjsnY0wMcxwhdnj00Ufb2x44fhjA+Hvf+541NS62LQm4mUNjIZP2bGdc5WMZtmpGPy7+tBUG0++YeDuyeu2MYwnmFBcpFg1pFx7jh3hyTpGXJ1jfeXU2Z8647PyCbfg8gn7L4Ek7CvkIjLCPGopiIBwxecQck2ayMElIJ4OdDOZ0rLzb9gUnJld7HC2ytI0s7ZMmj37pnzQntD0IZe89qTMyvQZ0sIeNtPGrX\/3K\/5iItF2sSKcFfuzDBKANexiL3O233+5f47PJh9NhzFuDX7xyEaEu8nBjq4MLDcc4EJwJdUJO9rYOzho5HClpJhIPtuECH\/aiWa0iwwNOYgLyxJSF+rLyJp83e9AhtAPbInaXkLTDww8\/7N5++22q+sBFC50J3\/\/+931eqzW2VTIRSy88+ocLCBeo0aTfq3\/jjTf8w8c0xtYHOnLRoV+2ZIwJ5xCMGTcXKZji5JFDvtUa042LK86ePmfMmEHUDozZnCl2tQIWHFaniBO1CzI2M+cHc84V9Ar74ALOuWF9psWhrcLzhrYIXOCoh670TbpooB71s3QOx8BYOKafcOHABb9snvShkI\/ACE4nFGVS4WA4UYg5xtDsx4VyYdpWD8iGq2Ta5hVEJlwoH6ZpO3xAesstt7QnN\/2jB3ubnGi0Q3u0G7Yx2XQ4SViN0x4XHS5ApLsFJhqrQsptjxJ9SZPHXi+68iAO3eFjYwrlaIPVNzLUmyjgaJBhZU\/7pOkTZ8ZYcH7ksf\/9xz\/+kaRj0n388cc+3Wq1\/CuS6IA+rdaY0zv55JOdvVbJ2zu0TwUeZtJ2mh14MIwzRa5b4CGuscSZmxyOKLwAWr5dQHB0bM\/AhzLGiM4E0uQR0BM94Bde6LAlcq1Wyz\/I5lyzrTDGZBc5LlKcX5RzAXfBf91sDDfsSZ\/YN6iSmeTOiQegCKEfY4Etdjty5IgL5xlziT6QtTlGOhlsziTzw2P6pG\/yrC3GjE1xzqeddhpFqYF61Kewm86ch1u2bEHEL5YYE2OjffqBLWMrm6fvUH9yERi3Z4+R7LUyWuBk5heuGJzjtMAEQY4TkxVUKINxuTVlUof5pOmHkyds2+QpQ8YCzveXv\/ylf+vG8sqI0ZtbTWJrj77Z\/+UEtrxuMbei1OdkNhnS5HE7S163MVEGb9ogbU6OdLeAvG1fIPPAAw84+qJPji3ggFnp2xjQwZxmKEOalTAxwWyIk+ViQV4YknbAkYfbKKEsafT63e9+137byV4RpYxg\/ZG28MILL\/gtFspwePBJjpF2X3vtNaviuIPhPMN2ZDJ+YgvYl\/P4iiuu8D9QS+ph5az8rY7Faf1TlmRBXp7AmzzYMZS1\/sO5wFyCAWXMsVA+TGNbxp42x+AEO\/q0Olx40d2OuaiecsopdpgaU38inTnf2ZpC37ARjmFvYyubZ9iX0t0JjKQVYVhugQmcRJxMaXKWx34u+7ocd7ulxcC0Fwb6oU5aoCyUTTpfThwuFMhwklkbHqhcKwAAEABJREFU1k+oNw6P+sjSrslazKoXecoJSRmOyacN2rJ6Foe6IIde5Fm5xdYOMhZC3dPKTc5i5AkcWz\/0RZo8C+w9w8L6JubYyomRIb7ooov88wHSBNrHyeJowpU4bfAQOGRA3\/x4i7JWa+wOAafAdgptoZedP9SDIflhoD8bO+W2bUD\/ODzaph\/asnqkf\/rTn3q9sZ31Ye3Y2Ew+lEGW1byVIWvllJGmDF70TUj2Tzm6MibKCdZ3mJ+Whyxjpg0L9EnflFmwucTcYo5ZfrcYfa09i+GE7mEddEZHk6Fvto+IyaOdUN7SeXRmDNYObRE4Jt\/aIUYndKPcAjqhG+UK5RNIdfZFu8FAdgvHmyC2X1e0Hcn3TKD0irw9g7Nlfx\/nzYRkhUjMMwjrkAfrPGi3MmQ5tuctJlckxjHYXUjytw5F2qmzLHOIucQYmFvMMdIKItArgVKcPZ1zm8ntGm+CJH+oRblCfQiEjgabctuP9qzG2IfFCSFDYIXMfi5lyLD64zh8AEx+0WCre\/ayeahXtH7d5ZlDzCX4M7fqPh7pP3gCpTl7W42xGmRVOPihSYNeCZijYV+Xt5PCVSVvVFi79rZI8k0bjifrpLl4cNHg4V7V74fbeGKKmUPMJe5wmFsx6SZd6klgBLWZWLZ\/xsqMvF4Ce33c5hP3Ur+fddARXdP2E\/upR4x92fmQ3ENla4Zf59q2Avv66G9vB5G2gKOycssrGtt+92TOyaJ9xiJv5ydxLDpJj3oTKG1lX28M0j6LANsovGvO64a8x2\/bOll1VCYCIhAXATn7uOwRpTZsI3AHxJ0Qb+MkP8UbpdJSqkQCaqoJBGrv7Hlg+MZ3v+sUemdQ5ES2HxDZrz+L1JWtereRnd9FeEtWBEICtXf2DOYb\/\/ynU+idAU4YjkUDv0+gjr0LT9oCP+axcssjlp16txPserUV7BWGm0AjnP1wm7Ca0fNaJT+j58c2YQ88dOXhKz+554c+\/OAn+S48x7zJs23btrCq0iIgAgMkIGc\/QPgxd83rlrx1w7dl+OEUunIB4KNx9pA2TQZZ3tjhOyjUURABEYiDQLTO3t4A4bY1DOGvN+NA2FwteOWRX8TywTJsQJof+YSvZCZlkOXzCby+2VwyGpkI1I9AtM6e7QJw2s\/weROEoPeOodK\/gDOHuwXefU\/2npThOCmjYxEQgcESiNbZ20O\/tId8g0Wm3kVABESgfgSidfZ88U8P+ep3QkljEegfAfVUhIB39uzHxhb4fAMPByfSi8FOJKPyJ\/2\/nNWNQ78Y9qufbuOsSz6cFESgbALe2dOo7ckqvsB\/Iz1GDrJTvLYp63zBxgoiUAWBtrOvonG1KQKREpBaIjB0BOTsh87kGrAIiMAwEpCzH0ara8wiIAJDR0DOvqDJJS4CIiACdSQgZ59hNT4PwPdh0t7i4Pvu\/Mo3o7ov4h\/8QJYYedJ8UsAX6k9pBGSr0lCqoYYSkLPPYVg+E5B824Lvu\/Od94mq89kAZIknklX55AnIVpNnqBYmSyDO+nL2JdiFlXq4+mf1ziqeplnRc0zMcRj4oiTB8pAJZSm78cYb3datW30wOcW9E+iXrbBl8m6Du0TyetdeNUWgdwJy9r2z8zVxHitXrnT2DZ8rr7zS519++eU+nuyfs88+261Zs8bxI7PJtjXs9ftpq+3bt7vrrrvO8S972V0hH5Fbu3btsJtB4x8QATn7HOD5kmO4cmelzcqNqnz0C0ds2zRs7fCZB8rKCLRFm2W0NQxtxGKrZcuWedy33nqrj\/lzyy23uJkzZzo7d8hLBB2KQGUEujr7DQcPumEKWYST+8Chc7d6TGAuAlwU+MyD5fcjHiY7MdYsprHYim87zZ0716EP5wThhhtucNOmTctSX2UiUBmBrs5+1cknu2EKvRI2J3\/VVVc5vuPOLfvOnTt7ba6nesNkJ8baE6TRSv22FXdl3GlwTlhIWyiMqqb\/RaByAl2dfeU9N6SDhQsXul27dvnv6bClM6hhqd+JCfTTVnv27HHTp093s2bNmlixnBLcHeQUlZgIjCMgZz8OSfEMbs3tLQv+Ja282zj79u1z3OrbmztLly51U6ZMKa6AauQm0C9bbdq0yR04cMCFD+p5QMzbVmbv3EofE+Tu4FhSkQgUJiBnXxhZZwV7AGd7s3PmzPGvSYZOvLPGl0fUxSGwl8uqjTsE3tj4UkKpMgnAm\/b6YSv+fd7169f7izm2JSxfvtxde+21Tg\/csYJCvwmMuH73WKP+mLArVqxwWdszJsOqi8A\/28c\/ncgPqZjUvKVDmphj0tZesu5vf\/tbx+oeWTDRFoG0QjYBY2ls06RNBjsRYFulrcze9EXA9uSl6aY8EaiagFb2VRNW+yIgAiIQAQE5+wiMIBVEIHICUq8BBOTsG2BEDUEEREAEJiIgZz8RIZWLgAiIQAMItJ09bwsoZP\/D3IPmw\/k2aB2K9i\/5YucUNlYQgSoIeGfPmwJ1DUCpq+6x6N0vhv3qJxauveoBJwURKJuAd\/ZlN6r2REAEREAE4iIQr7OPi5O0EQEREIFaE5Czr7X5pLwIiIAI5CMgZ5+Pk6REQATiIyCNChCQsy8AS6IiIAIiUFcCcvZ1tVyf9earnvwbqny5Mdk1eeErlhwnZXQsAiIwWAJy9oPlX5ve+bdT+ZJnUmEce\/hv8PJFSY75h0KSsjEdSxcRGDYCcvbDZvGC4+Xb63yDPe0b\/az2lyxZ4vg0s32pk69OcszXOwt2JXEREIEKCcjZVwi37k3j6NetW+f\/EY7bbrvNHTlypGNI\/CtM\/GtMO3bs6MjnmLsA6ncU6EAERGBgBOTsi6IfInm+vc432Pmm\/8GDB8eNfN68eT7vrbfe8nH4h39xy8rDfKVFQAQGQ0DOfjDc1asIiIAI9JWAnH1fcaszEeidAG889V5bNftIIMqu5OyjNIuUEoHxBPiw2vhc5YhAPgJy9vk4SSqFwO7du33u7NmzfRz+4WGulYf5SouACAyGgJz9YLg3otf9+\/f7N3UWLVrUMR6O9+7d63jA21GggwkJSEAEqiIw1M7+8OE1o87qfvfee++6f\/\/7fx3HvYL+5JP\/dB9+eLOvfuDA\/b5dYvIIpMNA3mT6oyP0toD+5PUzvP76627Lli2Od\/D5cRV9E8+fP99t3ryZQwUREIFICAyds8fJ4hhxkjjo6dOXuxkzTi1sDtqhDQs47s8++4Zv57jj3nAWyCPYscXkHT16kb\/QWBvo5Rso8AfdCSee+D\/ttnppp0CXHaL8iIpfza5atcrxAJF448aNzn5k1SGsAxEQgYERGBpnz6oap3r06IXulFP+wzt44rzkcebWBs4UZ42TtUBbXDho76STrnAWyCPYscXkEaw+cdJh0yft5QlTp673Y0q2k6duHhmc9+LFix3OPSlPHg8PLXCclNGxCIjAYAk03tnjMHHyrKhxhDjlvMjD1Tt3AWEbOOq87eSVm5pw2OHKnwtM0XamTv1vv9ovUjdvH5ITARGoF4FGO3scPU4aJ8+KOo9pqINzJISrdy4SedvI089EMjh+LijoTghX\/RPVtXLaoO7IyP95p2\/5ikVABIaPwIhzzR00jh4nnXeEhw\/\/l7M61MPZ5q1btZw5bpw3fXG3QpwnMA67WLCNlaeOZERABJpFoLEre1bmRVbiOHccKXEdTIyuOPC8usKCOmxN5a0jOREQgeYQaKSzZ9WLIzzhhMebY6mUkeDAU7InzOJB84RCEhCBgICS9SfQOGePIzv++Mcd2x71N0\/5I+DO5dNPLyy\/YbUoAiIQNYHGOXscGXvUUVMfsHJcDLkoDlgNdS8CItBHAo1y9jgwHFkf+dWyKy6GXBT7orw6EQERiIJA1M6en97zq0wLHGdRw4HxbnmWjMrGCHBRLOthLXYxGxFzPNaL\/oqACMRCIFpnj8NYuXKlu\/766x2\/zOQn+RxfeumlqexwXCMjb7imP5RNHXwPmazuec20h6odVYraqaOyDkRABPpGIEpnP\/YPWS9xu3btan9jhZ\/gc7x06dJUODgu3sBJLVRmKgEujlwkUwtzZPZipxzN9iRy+PAa\/yE6xsN2HoHXb3kzq8pAH\/RFoG\/06GkAqiQCFROI0tnPmjXLTZ8+3e3YsaNj+BzPnTvXnX\/++R35HOC49AYOJPIH3szhIpm\/RqdkL3bqbKHzCF1wmDhOAo40r6OmLr94JvBZCwLj47cFVQYWGPRFoG8+cZFXb+QsMF7G3klERyJQHoEonb39Q9V5\/yFrJoq2b8o7KfK2VNROyXZZBWM7c+gc4zBxnIQizhpZtqYI\/P6AkOyvimMWGPRFoG8CuuS5wCDHxYLAeBm7sSDmQlCFzk1qU2PJTyBKZ59f\/TFJHswy2caO9LcIARzNNdecVqTKpGVZweLMWI3j5Mwx4vxwltiSMOmOatAAFwsC42XsxoIY2+DwYcVFsQbDkYoRE6i9s8dRnXfeR\/5b6rwJovBkIRbPPnuOu\/fe6X07RXFcM2eudP\/610734osfO\/qXzdJt9o9\/XOIZXXHFu2727PP0Mbu+naXN7Kj2zn7r1jPdK6+c4d\/Y4a0dhQsKs2AV2Y\/TG9vQ1+HDpxXWkbqlhguKcxpU\/xs2LHAwgx069MNW6qN5BKJ09rt37\/akZ8+e7ePwz5EjR5yVh\/lK95+A2UF26j979SgCRQlE6ez379\/vDhw44BYtWtQxHo737t3rtm3b1pGvg8EQkJ0Gw129ikAvBKJ09nH\/Q9a9YG5mHdmpmXbVqJpJIEpnD2p+RMWvZletWuUfOBJv3Lix\/SMrftBz9913+zIe8JEmj7p1DejPOPhVanIM5DFOCxxXJZNsN+t4IjtR18ZlujNG8iira0B\/xlGlHWjbmBFzXFde0nvwBKJ19qDBkfBAygLH5DPRrrvuOnfo0CH\/oI8LAflr164lqm1Af340lhwAk5xPRWR9OqIsmWTfeY6xi9mImGOrJ1ttcNgu\/MzHIG1ldlFcLYEYW4\/a2XcDtmzZMjdz5ky3efNmL8J2wp133ulwlOGk8oU1+MMvgh955BG3YMGCcdriLJcsyf50RFky4zovIUO2usl\/9sM+8xGzrUowt5qImEAtnf3pp5\/u3nnnHbd9+\/Y2WtI81F24cGE7rw4JHP26dev8A+nbbrvN8bZRqHeeTxKUJRP2W1ZatnL+sx8sRLB1zLYqy+ZqJ04CtXT2c+bM8Vs4rOiTWClL5sV8zJtFF198sVuxYoU7ePDgOFXzfJKgLJlxnZeQgT3YbpOtpjjsRABr10+BzJvn5SaSoVxBBIoQqKWzLzJAyYqACIiACDgnZ6+zQAREQASGgICcfWOMrIGIgAiIQHcCtXT2+\/btc9OmTXO82ZAcGmXJvDof5\/kkQVkyVXDCHrKV8w\/esRMBzlmfmMgjQxsKIlCEQC2d\/Z49e\/yrl+eee257rKT5B0+eeeaZdl4TEnk+SVCWTBW8ZCvnP\/thn\/mI2VZV2F9txjzkdKcAAAbqSURBVEMAZx+PNjk12bRpk3\/18rLLLvOre1b4pJlQd911V85W6iHGWyxbtmzx7+DzYxy0Jp4\/f37H7wzKkKHtsoNstdrVxVZl217txUWgls4eB3j11Vd7knxSgcDB2rVriRoX+EUqY+SXwvxsnjj8dAQDLkuGtsoMstUqVxdblWl3tRUfgVo6ezDiRHg3nZ\/nE0iTR1ldA3clixcvdjju5BjIY5wWOK5KJtnuZI+xC\/Yx3UmTN9l2B1m\/qbbqylQFtSdQW2dfe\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\/D8AAAD\/\/5AafjUAAAAGSURBVAMAY33XIDbPu5AAAAAASUVORK5CYII=","height":152,"width":253}}
%---
