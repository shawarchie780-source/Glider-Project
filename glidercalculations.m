%% GLIDER AERODYNAMICS
clear; clc

%% 1. CONSTANTS AND REQUIREMENTS
viscosity = 1.82e-5;      % kg/(m s)
density   = 1.225;        % kg/m^3
g         = 9.81;         % m/s^2

%% 2. 2D AEROFOIL DATA
alpha1 = 0;  cl1 = 0.25;
alpha2 = 6;  cl2 = 0.93;

a0_deg = (cl2-cl1)/(alpha2-alpha1);
a0     = a0_deg*(180/pi);

alpha_L0 = alpha1 - cl1/a0_deg;

Cl_max_2D = 1.25;

Cl_max_3D = 0.9*Cl_max_2D;
Cdo_wing  = 0.02;

%% 3. AIRCRAFT PARAMETERS
wing_span = 1.1;
e         = 0.9;

mass   = 0.13;
Weight = mass*g;

allowance = 1.3;
Cdo = Cdo_wing*allowance;

%% 4. ASPECT RATIO STUDY
Aspect_ratio = 5:1:12;

lambda = 0.5;

S = wing_span.^2 ./ Aspect_ratio;

c_root = 2*S ./ (wing_span*(1+lambda));
c_tip  = lambda.*c_root;


V_MD = (1./(Cdo*pi.*Aspect_ratio.*e)).^0.25 ...
    .*sqrt(2*Weight./(density.*S));

MAC = (2/3).*c_root.* ...
    ((1+lambda+lambda.^2)./(1+lambda));

Re = density.*V_MD.*MAC./viscosity;

AR_chosen = 10;
d = find(Aspect_ratio==AR_chosen);

%% 5. 3D WING AERODYNAMICS
a_3D = a0 ./ (1 + a0./(pi.*Aspect_ratio.*e));

Cl = sqrt(Cdo*pi.*Aspect_ratio.*e);

Cdi = Cl.^2 ./ (pi.*Aspect_ratio.*e);

Cd = Cdo + Cdi;

Lift_drag = Cl ./ Cd;

alpha_abs = (Cl./a_3D)*(180/pi);

alpha_chord = alpha_abs + alpha_L0;

alpha_stall_abs = (Cl_max_3D./a_3D)*(180/pi);

alpha_stall_chord = alpha_stall_abs + alpha_L0;

alpha_margin = alpha_stall_chord - alpha_chord



%% 6. STALL CHECKS
V_stall = sqrt((2*Weight)./(density.*S.*Cl_max_3D));

margin = V_MD./V_stall;

%% 7. STRUCTURAL LOADS
V_launch = 5;

L_launch_max = 0.5*density*V_launch^2.*S.*Cl_max_3D;

n_launch = L_launch_max./Weight;

%% 8. RANGE ESTIMATES
launch_height = 0.20;

range_glide = launch_height.*Lift_drag;

range_launch = ...
    (launch_height + V_launch^2/(2*g)).*Lift_drag;

%% 9. RESULTS TABLE
Results = table( ...
    Re', ...
    c_root', ...
    c_tip', ...
    alpha_stall_chord', ...
    MAC', ...
    Aspect_ratio', ...
    S', ...
    Cl', ...
    Lift_drag', ...
    alpha_chord', ...
    V_stall', ...
    V_MD', ...
    margin', ...
    n_launch', ...
    range_glide', ...
    range_launch', ...
    'VariableNames', ...
    {'Re','c_root', 'c_tip','Alpha_Stall_deg', 'MAC_m','AR','Area_m2','CL','LD','Alpha_deg', ...
    'Vstall','VMD','Margin','n_launch', ...
    'Range_glide','Range_launch'});

disp(Results)

fprintf('\nSelected Design:\n')
fprintf('AR = %.0f\n',Aspect_ratio(d))
fprintf('Root chord = %.3f m\n',c_root(d))
fprintf('Tip chord = %.3f m\n',c_tip(d))
fprintf('Re = %.0f\n',Re(d))
fprintf('L/D = %.2f\n',Lift_drag(d))
fprintf('Vstall = %.2f m/s\n',V_stall(d))
fprintf('VMD = %.2f m/s\n',V_MD(d))
fprintf('Alpha stall = %.2f deg\n',alpha_stall_chord(d))
fprintf('Launch load factor = %.2f g\n',n_launch(d))
fprintf('Reynolds Number = %.0f\n',Re(d))
fprintf('VMD/Vstall = %.2f\n',margin(d))

%%
%%%%%%%%%% MODELLING %%%%%%%%%%%%%%%%%%
mass = 0.13;
v_winch = V_launch;
L_cable = 20;

Thrust = mass*V_launch^2/L_cable;

T_W = Thrust/Weight;

gamma = asind(T_W - 1/Lift_drag(d));

CL_climb = Cl(d);
CD_climb = Cd(d);

Lift = 0.5*density*V_launch^2*S(d)*CL_climb;

Drag = 0.5*density*V_launch^2*S(d)*CD_climb;

resultant_force = Thrust - Drag - (Weight*sind(gamma));


acceleration = resultant_force/mass;

fprintf('Gamma = %.2f deg\n',gamma)
fprintf('Thrust = %.3f N\n',Thrust)
fprintf('Lift = %.3f N\n',Lift)
fprintf('Drag = %.3f N\n',Drag)
fprintf('Acceleration = %.3f m/s^2\n',acceleration)


CL_climb = Cl(d);
CD_climb = Cd(d);

% Initial conditions

dt = 0.01;

t = 0;
t_end = 1.5;

V = V_launch;

x = 0;
h = launch_height;

L_cable = 20;

% Storage arrays

time_history = t;
distance_history = x;
height_history = h;
velocity_history = V;

%% LAUNCH PHASE

while t < t_end

    % Thrust model

    Thrust = mass*v_winch^2/L_cable;
    

    % Climb angle estimate

    gamma = asind(Thrust/Weight - 1/Lift_drag(d));

    % Aerodynamic forces

    Lift = 0.5*density*V^2*S(d)*CL_climb;

    Drag = 0.5*density*V^2*S(d)*CD_climb;

    % Resultant force along flight path

    resultant_force = ...
        Thrust ...
        - Drag ...
        - Weight*sind(gamma);

    acceleration = resultant_force/mass;

    % Update velocity

    V = V + acceleration*dt;

    % Update position

    x = x + V*cosd(gamma)*dt;

    h = h + V*sind(gamma)*dt;

    % Cable reducing with time

    L_cable = L_cable - v_winch*dt;

    if L_cable <= 0
        break
    end

    t = t + dt;

    % Store results

    time_history(end+1) = t;
    distance_history(end+1) = x;
    height_history(end+1) = h;
    velocity_history(end+1) = V;

end

%% GLIDE PHASE

gamma_glide = atand(1/Lift_drag(d));

while h > 0

    x = x + V*cosd(gamma_glide)*dt;

    h = h - V*sind(gamma_glide)*dt;

    t = t + dt;

    time_history(end+1) = t;
    distance_history(end+1) = x;
    height_history(end+1) = h;
    velocity_history(end+1) = V;

end

%% RESULTS

fprintf('\n----- FLIGHT RESULTS -----\n')

fprintf('Total Flight Time = %.2f s\n',t)

fprintf('Total Distance = %.2f m\n',x)

fprintf('Maximum Height = %.2f m\n',max(height_history))

fprintf('Landing Speed = %.2f m/s\n',V)

fprintf('Flight Distance / Span = %.1f\n',x/wing_span)

%% PLOTS

figure

plot(distance_history,height_history,'LineWidth',2)

xlabel('Horizontal Distance (m)')

ylabel('Height (m)')

title('Flight Trajectory')

grid on



AR = 5:12;

Distance = [15.16 16.92 18.51 19.97 ...
    21.31 22.58 23.83 24.97];

plot(AR,Distance,'o-','LineWidth',2)
xlabel('Aspect Ratio')
ylabel('Total Flight Distance (m)')
title('Effect of Aspect Ratio on Flight Distance')
grid on

