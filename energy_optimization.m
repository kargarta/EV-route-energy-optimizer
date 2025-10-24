function routev_optimized = energy_optimization_20180702(routev)
if nargin == 0
    route = get_route_straight(2500,  0 , 100);
    tmp = energy_optimization(route);

    route = get_route_straight(2500,  5 , 100);
    tmp = energy_optimization(route);

    route = get_route_straight(2500, 10 , 100);
    tmp = energy_optimization(route);

    route = get_route_straight(2500, -5 , 100);
    tmp = energy_optimization(route);

    route = get_route_straight(2500,-10 , 100);
    tmp = energy_optimization(route);

    route = get_route_gaussian(2500, 1250, 250 , 100 , 100);
    tmp = energy_optimization(route);

    route = get_route_file('Road_Profile.csv'); route = route(100:200,:);
    tmp = energy_optimization(route);
end

if nargout ~= 0
    routev_optimized = tmp;
end



function routev_optimized = energy_optimization(routev)

clear global param efficiency vectors
global param

print_save_flag = true;

stamp = sprintf('%s', datetime('now','TimeZone','local','Format','y-MM-d-HH-mm'));

if print_save_flag
    diary(sprintf('mc-result-%s.txt', stamp));
end

tic
tmp = optimize_route(routev);
toc


if print_save_flag
    diary off
    sfigure(1);
    set(1, 'PaperSize', [15.2 20]);
    set(1, 'PaperPosition', [0 0 15.2 20])
    set(1, 'paperType', '<custom>');
    print('-dpdf', sprintf('mc-result-%s.pdf', stamp));
end


if nargout ~= 0
    routev_optimized = tmp;
end



function set_parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Vehıcle and optimizer parameters  %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
global param

% Gross mass of the vehicle in kg
param.mass = 4200;

% Coefficient for drag force
% Drag force = 1/2*rho*A*c*v^2 = drag_combined_coef*v^2
% A = 5.1 m^2, rho = 1.225 kg/m^3, c = 0.55
param.drag_combined_coef = 1.7181;

% Effective radius of tire in Meters (98% of real raius)
param.tire_radius = 27.874 * (2.54/2/100) * 0.98;

% Coefficient for rolling resistance
param.c_roll = 0.008;

% Gear ratio = omega_motor / omega_tire
param.gear_ratio = 18.5;

% Moment of inertia of motor (kg*m^2)
param.mom_of_inertia = 0.18;

% ???????
param.ng = 0.9;

% Set this to zero to disable regen. Otherwise in [0,1].
param.regenaration_efficiency = 0.85;

% Gravitational acceleration in m/sec^2
param.g = 9.80665;

% Battery bus voltage (not used!)
param.V_bus = 402;

% Battery capacity in kWh
param.battery_capacity_kWh = 66;

% Battery initial charge in percentage
param.battery_initial_charge_percent = 80;

% Constant power needed for accessories in Watts
param.accessory_power = 200;

% Effective mass for kinetic energy (to include rotational kinetic energy
% of the rotating element)
param.effective_mass = param.mass + param.mom_of_inertia*(param.gear_ratio/param.ng/param.tire_radius)^2;

% Assumed constant/flat initial speed profile when one not provided
param.optimizer.flat_speed_km = 10;

% Approximate route-length for sub-segments
param.optimizer.sub_segment_length_m = 500;

% Overlap ratio of the sub-segments
param.optimizer.overlap_ratio = 0.4;

% Initial and final scaled temperature for sub-segments
% kT = m * <v> * dv * T_scale
param.optimizer.segment_T_scale_i = 1000;
param.optimizer.segment_T_scale_f = 1e-5;

% Initial and final scaled temperature for sub-segments
% kT = m * <v> * dv * T_scale
param.optimizer.T_scale_i = 2.5e-3;
param.optimizer.T_scale_f = 2.5e-6;

% Numbers MC iterations per sample for sub-segments
param.optimizer.segment_iters_per_sample = 500;

% Numbers MC iterations per sample for sub-segments
param.optimizer.iters_per_sample = 1000;

% max_dr determines the number of halving such that max(dr) < max_dr
param.optimizer.segment_max_dr = 4;
param.optimizer.max_dr = 4;

% Initial maximum dv: dv = [-dv_max +dv_max] randomly
param.optimizer.dv_max = 0.8;

% Limit the acceleration of the vehicle
param.optimizer.a_min = -param.g*0.03;
param.optimizer.a_max =  param.g*0.12;

% MC loop breaks when std_dv is less than this limit
param.optimizer.std_dv_min = 0.005 / 3.6;

% MC loop breaks when acceptance ratio is less than this limit
param.optimizer.accept_ratio_min = 0.005;



function routev_optimized = optimize_route(routev)
global param

%
% Initialize the optimizer
%
routev = init_optimizer(routev);

disp(' ')
disp('Vehicle parameters: param')
disp('-------------------------')
disp(param)
disp(' ')
disp('Optimzer parameters: param.optimizer')
disp('------------------------------------')
disp(param.optimizer)

%
% Show the total distance
%
distance = sum(sqrt(sum(diff(routev(:,1:3))'.^2)));
fprintf(1,'Total distance: %.3f km\n', distance/1000);


%
% Divide the route into sub-segments
%
n_segment = max(1, round(distance/param.optimizer.sub_segment_length_m));


%
% Result of each sub-routes will be collected into this vector
%
routev_collect = [];


%
% We keep the first sample of each sub-route as a constraint/constant
%
v_first_sample = routev(1, 4);


%
% Optimize for sub-routes
%
for i=1:n_segment
    fprintf(1, '\nOptimizing route-segment %d of %d ...\n', i, n_segment);
    % Set the last point of the initial provided speed profile as a
    % constraint if it is the very last of the sub-routes
    flag_vf_const = (i == n_segment);
    
    % Get the sub-route and number of halving, index etc. to make this part
    % of the code more readable, via a function call
    [routev_seg, range_out, n_halves, i_v_last] = segment_range(routev, i, n_segment, param.optimizer.overlap_ratio, param.optimizer.segment_max_dr, v_first_sample);
        
    % Optimize the  sub-route
    routev_optimized = optimize_and_halve(routev_seg, n_halves, param.optimizer.segment_T_scale_i, param.optimizer.segment_T_scale_f, param.optimizer.segment_iters_per_sample, true, flag_vf_const);
    
    % Save the optimized sub-route, excluding the overlaped segment
    routev_collect = [routev_collect ; routev_optimized(range_out,:)];

    % Print out the current portion of the optimized energy, and plot on
    % figure 2
	get_routev_energy(routev_collect, 2);

    % save the last point of the optimized route (ignore the overlapped
    % part) to be used as the constraint for the initial speed of the next
    % sub-route
    v_first_sample = routev_optimized(i_v_last, 4);
end


% This one is the optimized route-speed-profile with sub-route optimization
routev_optimized = routev_collect;


% Now call the optimization with the whole route, if we divided into
% subroutes
if (n_segment>1)
    n_halves = max(0, ceil(log2((max(sqrt(diff(routev_optimized(:,1)).^2 + diff(routev_optimized(:,2)).^2 + diff(routev_optimized(:,3)).^2)))/param.optimizer.max_dr)))
    routev_optimized = optimize_and_halve(routev_optimized, n_halves, param.optimizer.T_scale_i, param.optimizer.T_scale_f, param.optimizer.iters_per_sample, true, true);
end



function E = get_routev_energy(routev, fig)

init_optimizer(routev);

E = energy_needed();
fprintf(1, '\nTotal energy for the given route and speed profile = %.4f kWh   (%.3f MJ).\n', E/3.6e6, E/1e6)

if nargin == 2
    draw_graphs(fig)
end



function [routev_seg, range_out, n_halves, i_v_last, i1, i2] = segment_range(routev, i, n_segment, overlap_ratio, max_dr, v_first_sample)
N = length(routev(:,1));

p = overlap_ratio;
n = n_segment;
x = N / (n*(1-p)+p);

i1 = round(1 + x*(1-p)*(i-1));
i2 = round(x*((1-p)*i+p));

routev_seg = routev(i1:i2,:);
routev_seg(1, 4) = v_first_sample;

n_halves = max(0, ceil(log2((max(sqrt(diff(routev_seg(:,1)).^2 + diff(routev_seg(:,2)).^2 + diff(routev_seg(:,3)).^2)))/max_dr)))

step = 2^n_halves;

iii1 = 1;
iii2 = (round(1 + x*(1-p)*i) - round(1 + x*(1-p)*(i-1)))*step;

i_v_last = iii2 + 1;

if i == n_segment
    iii2 = (i2-i1)*step+1;
    i_v_last = iii2;
end

range_out = iii1:iii2;



function routev = init_optimizer(routev)
clear global vectors param
global vectors
global param

% Initilize the efficiency map and make a plot of it
%
%   get_efficiency_fun1: Table from the original code with max power cutoff
%   get_efficiency_fun2: Flat with cutoffs for rpm,torque and max power
%   get_efficiency_fun3: Constant eff
%   get_efficiency_fun4: Same as fun1 but using a lookup table instead of interp2
%
efficiency_init(@get_efficiency_fun4, 1024, false)
%efficiency_init(@get_efficiency_fun2, 0.9, false)


%
% Set the system parameters
%
set_parameters()



%
% Set an initial speed profile, if one is not provided
%
[n m] = size(routev);
if m<4
    v = ones(n,1)/3.6 * param.optimizer.flat_speed_km / 3.6;
	v(1) = 0;
	v(n) = 0;
    routev = [routev v];
end


%
% The coordinates and speed provided
%
vectors.x = routev(:,1);
vectors.y = routev(:,2);
vectors.z = routev(:,3);
vectors.v = routev(:,4);

%
% Evaluate segment constants for the given (x,y,z) vectors,
% such as dr, dh, f_roll, or any other value that may be
% different from segment to segment, but independent of
% kinematics (velocity, acceleration, etc.)
%
evaluate_segment_constants();




function routev_optimized = optimize_and_halve(routev, n_halves, T_scale_i, T_scale_f, iters_per_sample, flag_vi_const, flag_vf_const)

init_optimizer(routev);

global param
global vectors

%
% Display the initial energy for the initial speed profile
%
E = energy_needed();
fprintf(1, '\nTotal energy for the initial speed profile = %.4f kWh   (%.3f MJ)\n', E/3.6e6, E/1e6)
draw_graphs()

draw_period_sec = 2;

c_T_scale = exp(1/(n_halves+1)*log(T_scale_f/T_scale_i));

TS_i = T_scale_i;
TS_f = TS_i * c_T_scale;

n_halves
for i = 1:(n_halves+1)
    monte_carlo(flag_vi_const, flag_vf_const, TS_i, TS_f, iters_per_sample, draw_period_sec, i)
    if i ~= (n_halves+1); segment_halve(1);end
    TS_i = TS_i * c_T_scale;
    TS_f = TS_f * c_T_scale;
end

E = energy_needed();
fprintf(1, 'Total energy for the optimized speed profile = %.4f kWh   (%.3f MJ)\n', E/3.6e6, E/1e6)
draw_graphs()

routev_optimized = [vectors.x vectors.y vectors.z vectors.v];



function evaluate_segment_constants
global param
global vectors

% Number of segments.
% Thus number of sampling points is 1 more than this N+1.
% Vector size of v and h is N+1
vectors.N = length(vectors.x) - 1;

vectors.h = vectors.z;
vectors.dh = diff(vectors.h);
vectors.dr = sqrt(diff(vectors.x).^2 + diff(vectors.y).^2 + diff(vectors.z).^2);
vectors.f_roll = param.c_roll * param.mass * param.g * sqrt(vectors.dr.^2 - vectors.dh.^2) ./ vectors.dr;
vectors.d_Potential_Energy = param.mass * param.g * vectors.dh;
vectors.d_E_roll = vectors.f_roll .* vectors.dr;



function segment_halve(n)
%
% This function devides the segments in half, n times...
%
global vectors

for i=1:n
    N = vectors.N;
    
    % Find the velocity in half segment-length, constant acceleration
    vmid = sqrt(vectors.v(2:N+1).^2 + vectors.v(1:N).^2) / sqrt(2);
    vectors.v(1:2:2*N+1) = vectors.v;
    vectors.v(2:2:2*N) = vmid;
    
    p = (0:N)';
    pp = (0:(N*2))' / 2;
    
    vectors.x = spline(p, vectors.x, pp);
    vectors.y = spline(p, vectors.y, pp);
    vectors.z = spline(p, vectors.z, pp);

    evaluate_segment_constants();
end



function monte_carlo(vi_flag, vf_flag, T_scale_i, T_scale_f, iters_per_sample, update_sec, halve_cycle)
%
% Mone Carlo loop 
%
% vi_flag: if true, v-initial is free to be changes (no constraint)
% vf_flag: if true, v-final   is free to be changes (no constraint)
% kTi: Initial temperature at the first step
% kTf: Final temperature when it reaches the last step (changing (cooling))
% iters_per_sample: number of MC steps per vector element
% update_sec: period in seconds for the update of the plot and stats 
%
global param
global vectors

N = vectors.N;

count = iters_per_sample*N;

dv_max = param.optimizer.dv_max;

v_mean = mean(vectors.v);
if v_mean <= 0, v_mean = 4; end

kT_mult = exp(1/(count-1)*log(T_scale_f/T_scale_i));

kT = param.mass*v_mean*dv_max*T_scale_i;

stat_count   = 0;
last_step    = 0;
accept_count = 0;

if vi_flag, i1 = 2; else i1 = 1;   end
if vf_flag, i2 = N; else i2 = N+1; end

E = energy_needed();
draw_graphs()

t_last = tic;

a_max = param.optimizer.a_max;
a_min = param.optimizer.a_min;

i_dv_stat = 1;
n_dv_stat = 0;
n_dv_stat_max = 1000;
dv_stat = zeros(1, n_dv_stat_max);
tot_dv = 0;
tot_dv2 = 0;
std_dv = dv_max/sqrt(3);

std_dv_min = param.optimizer.std_dv_min;
accept_ratio_min = param.optimizer.accept_ratio_min;

for k=1:count
    % Decrease the temperature gradually 
    kT = kT * kT_mult;
        
    % Choose a number randomly in free indecies
    i = randi([i1 i2]);

    % Choose dv randomly in [-dv_max, dv_max]
    dv = (rand*2-1)*dv_max;

    segment_i = max(1, i-1);
    segment_f = min(N, i);

    % Find E_initial
    E_initial  = energy_needed2(segment_i, segment_f);

    % change v(i) by dv
    vectors.v(i) = vectors.v(i) + dv;

    % Find E_trial
    E_trial = energy_needed2(segment_i, segment_f);

    % Change in energy
    DeltaE = E_trial - E_initial;
    
    % Reject high acceleration
    acceptable_a = true;
    for j=segment_i:segment_f
        a = (vectors.v(j+1)^2 - vectors.v(j)^2) / 2 / vectors.dr(j);
        acceptable_a = acceptable_a & (a > a_min) & (a < a_max);

%         if j>1
%             a_pre = (vectors.v(j)^2 - vectors.v(j-1)^2) / 2 / vectors.dr(j-1);
%             dt = (vectors.v(j+1)-vectors.v(j))/2/a + (vectors.v(j) -vectors.v(j-1))/2/a_pre;
%             dadt = (a - a_pre)/dt;
%             acceptable_a = acceptable_a & (abs(dadt) < 0.2);
%         end
%         
%         if j<N-1
%             a_next = (vectors.v(j+2)^2 - vectors.v(j+1)^2) / 2 / vectors.dr(j+1);
%             dt = (vectors.v(j+2)-vectors.v(j+1))/2/a_next + (vectors.v(j+1) -vectors.v(j))/2/a;
%             dadt = (a_next - a)/dt;
%             acceptable_a = acceptable_a & (abs(dadt) < 0.2);
%         end

    end
    
    % Reject if not met the Metropolis condition or speed is negative
    if (rand > exp(-DeltaE/kT)) || vectors.v(i)<0 || ~acceptable_a
        vectors.v(i) = vectors.v(i) - dv;
    else
        accept_count = accept_count + 1;
        
        i_dv_stat = mod(i_dv_stat, n_dv_stat_max) + 1;
        tot_dv  = tot_dv  - dv_stat(i_dv_stat)   + dv;
        tot_dv2 = tot_dv2 - dv_stat(i_dv_stat)^2 + dv^2;
        dv_stat(i_dv_stat) = dv;
        n_dv_stat = min(n_dv_stat_max, n_dv_stat+1);

        if n_dv_stat > n_dv_stat_max*0.07
            std_dv = sqrt(tot_dv2/n_dv_stat - (tot_dv/n_dv_stat)^2);
            dv_max = 3*std_dv;
            kT = param.mass*v_mean*dv_max*T_scale_i*kT_mult^k;
        end
        
        steps = k-last_step;
        if (accept_count/steps < accept_ratio_min || std_dv < std_dv_min ) && k>count/10
            break
        end
    end
    
    if mod(k,100)==0 || k==count
        delta_t = toc(t_last);
        if delta_t>update_sec || k==count
            stat_count = stat_count+1;
            steps = k-last_step;
            last_step = k;
            E = energy_needed();
            fprintf(1, 'MC %2d %d -- %6d steps (%5.3f):   E = %7.4f kWh   accept=%6.4f   std_dv = %6.3f km/h   %4.0f steps/sec\n', stat_count, halve_cycle, k, k/count, E/3.6e6, accept_count/steps, std_dv*3.6, steps/delta_t);
            accept_count = 0;
            draw_graphs()
            sfigure(3);
            hist(dv_stat(1:n_dv_stat), -4*std_dv:std_dv/50:std_dv*4);
            t_last = tic;
        end
    end
end



function E = energy_needed(i1, i2)
%
% This function evaluates the required energy for a trip starting from the
% beginning of segment i1, ending at the end of segment i2.
%
% param is a structure describing the system. Element names are
% self-explanatory.
%
% If i1,i2 are not provided, it assumes the whole route.
%
% 
global param
global vectors

% If i1,i2 are not provided, it assumes the whole route.
if nargin == 0
    i1 = 1;
    i2 = vectors.N;
end

% The needed energy to go from r(i) to r(i+1)is divided to three parts:
%   1) Mechanical Energy(Kinetic and Potential)
%   2) Loss due to air drag
%   3) Energy for accessories

v      = vectors.v(i1:i2+1);
dr     = vectors.dr(i1:i2);

N = length(v) - 1;

v_square = v.^2;

dt = 2*dr./(v(2:N+1)+v(1:N));


% Translational and rotational kinetic energy
d_Kinetic_Energy = 0.5*param.effective_mass*(v_square(2:N+1) - v_square(1:N));


% Because energy is conserved, the vehicle has to give up
% some of its own energy to the air to get the air moving.
% That energy loss is terms "air resistance" or "aerodynamic drag".
% so, according to above equation d_E_air_drag is needed energy to overcome
% the air drag in every segment.
%
%    Drag force = 1/2*rho*A*c*v^2 = drag_combined_coef*v^2
%
%    let k = drag_combined_coef = 1/2 * rho * A * c
%            where rho is air density
%                  A is crosssectional area of the vehicle
%                  c is drag coefficient
%
%    dE = Drag Force * dx
%       = k * v^2 * dx
%       = k * v^3 * dt
%       = k * v^3 * (dv/a)
%
%     E = k/(4a) * (v_f^4-v_i^4)    where a = 1/(2*dr)*(v_f^2-v_i^2)
%     E = k*dr/2 * (v_f^2+v_i^2)
%
d_E_air_drag = (param.drag_combined_coef*dr/2).*(v_square(2:N+1) + v_square(1:N));



% This is constant energy reltaed to accessories of vehicle. Lights, AC,
% heater, etc. We will assume 100% efficiency for deriving these through
% the battery.
d_E_accessory = param.accessory_power * dt;


% This is energy provided by the electric motor through torque
% Note that it may be negative. Negative means, the vehicle should reduce
% its mechanical energy. It may be done by breaking or energy regeneration.
% If energy regeneration is available, then the torque coming from (not the
% electric motor but) the wheels goes to the generator to charge the
% battery.
d_E_taken_from_electric_motor = d_Kinetic_Energy + d_E_air_drag + vectors.d_Potential_Energy(i1:i2) + vectors.d_E_roll(i1:i2);


% Electric motor is derived bt inverter. Both the inverter and electric
% motor is not 100% efficient. Efficiency depends on rpm and torque.
% We will assume constant rpm during a segment, because the efficiency 
% data is not analytical, but merely a lookup table. Let us use the
% midpoint of velocity for a segment to find the rpm. This yields a
% linear approximation. The error will be second order.
%
% Torque during a segment:
%
%   power = torque * omega
%   dE / dt = torque  * (v / R)
%   torque = R * dE / dt / v 
%
%
% Once we find the torque and average-rpm as vectors for each segment,
% then we find the effiency in each segment.
%
v_midpoint = (v(1:N) + v(2:N+1))/2;

w_engine = v_midpoint / param.tire_radius * param.gear_ratio;
P_engine = d_E_taken_from_electric_motor ./ dt;
vectors.rpm_engine = 60/2/pi * w_engine;
vectors.torque_engine = P_engine ./ w_engine;
vectors.efficiency = get_efficiency(abs(vectors.torque_engine), vectors.rpm_engine);

C = param.regenaration_efficiency*vectors.efficiency + (1./vectors.efficiency - param.regenaration_efficiency*vectors.efficiency).*heaviside(vectors.torque_engine);

% Energy taken from battery during each segment
vectors.dE = d_E_taken_from_electric_motor .* C + d_E_accessory;

% Total needed energy 
E = sum(vectors.dE);



function E = energy_needed2(i1, i2)
%
% Compressed and stipped version of energy_needed to be called within MC
% It does not provide data for draw functions, and does not evaluate
% unnecessary vectors, and merges mid-steps...
%
% However, almosy impossible to be read. Must be tested throughly after
% any change!!!
%
global param
global vectors

v  = vectors.v(i1:i2+1);
dr = vectors.dr(i1:i2);

N = i2-i1+1;

v_square = v.^2;

v_midpoint = (v(1:N) + v(2:N+1))/2;

d_Kinetic_Energy = 0.5*param.effective_mass*(v_square(2:N+1) - v_square(1:N));

d_E_air_drag = (param.drag_combined_coef*dr/2).*(v_square(2:N+1) + v_square(1:N));

d_E_taken_from_electric_motor = d_Kinetic_Energy + d_E_air_drag + vectors.d_Potential_Energy(i1:i2) + vectors.d_E_roll(i1:i2);

rpm_engine = 9.549296585513721 * v_midpoint / param.tire_radius * param.gear_ratio;

torque_engine = d_E_taken_from_electric_motor ./ dr * param.tire_radius / param.gear_ratio;

E = 0;
for y=1:N
    if torque_engine(y) > 0
        E = E + param.accessory_power * dr(y) / v_midpoint(y) + d_E_taken_from_electric_motor(y)/get_efficiency( torque_engine(y), rpm_engine(y));
    else
        E = E + param.accessory_power * dr(y) / v_midpoint(y) + d_E_taken_from_electric_motor(y)*get_efficiency(-torque_engine(y), rpm_engine(y))*param.regenaration_efficiency;
    end
end



function efficiency_init(efficiency_fun_in, function_parameter, plot_flag)
global efficiency

%
% Determine if it has already been initilized
%
init_eff = false;
if isstruct(efficiency)
    if isequal(efficiency.fun, efficiency_fun_in) == false
        init_eff = true;
    else
        if efficiency.function_parameter ~= function_parameter
            init_eff = true;
        end
    end
else
    init_eff = true;
end

if init_eff == false
    return
end


efficiency.fun = efficiency_fun_in;

if 1
efficiency.map = [
50      42      34      26  	18  	9   	 0.0	 0.0	 0.0	0.0 	0       0.0 	 0.0	 0.0	 0.0	0       0.0 	 0.0     0.0	0.0 	0.0 	 0.0     0.0	0.0 	0.0 	 0.0     0.0	0.0;
50      50      50      45   	40  	35  	30  	25  	24      24  	24      24      24      24      24      24      24      24      24      24      24      24       24      24      24     24      24      24;
50.2    55.2    60.2    62   	63  	64  	65  	65  	65  	 65    	65      65  	66  	66      66      66      66  	66  	66  	66      66      66      66  	66  	66  	66      66      66;

50.2    55.2    60.2    64.2 	76.1	81.8	85.9	87.8	89.2	90.3	91      91.7	92.2	92.6	92.8	93      93.1	93.3	93.3	93.2	93.2	93.2	93.3	93.3	93.5	93.1	93.6	92.9;
50.2    55.2    60.2    64.2	78.2	84.4	87.8	89.8	91.1	92      92.9	93.3	93.8	94.2	94.4	94.6	94.8	95      95      95.1	95.3	95.4	95.6	95.8	95.8	95.7	95.7	95.7;
51.6    56.6    61.6    65.6	79.2	85      88.3	90.1	91.3	92.1	92.9	93.5	94      94.3	94.7	94.9	95.1	95.2	95.3	95.6	95.7	96      96.3	96.3	96.1	96.2	96.2	96;
52      57      62      66      79.6	85.2	88.1	90      91.3	92.3	93      93.6	94.1	94.4	94.6	94.8	95.1	95.2	95.5	95.8	96.1	96.3	96.3	96.3	96.2	96.2	96      96;
52.8    57.8    62.8    66.8	79.8	85.2	88.2	90.1	91.4	92.4	93.1	93.6	94      94.4	94.7	95      95.2	95.5	95.9	96.2	96.3	96.4	96.4	96.3	96.2	96.2	96.1	96;
52.9    57.9    62.9    66.9	79.8	85.2	88.2	90.2	91.4	92.4	93.1	93.6	94.1	94.5	94.8	95      95.4	95.6	96.1	96.3	96.4	96.4	96.3	96.2	96.1	95.9	95.8	95.6;
52.8    57.8    62.8    66.8	79.7	85.1	88.1	90      91.4	92.3	93      93.6	94.1	94.4	94.7	95      95.4	95.8	96.1	96.2	96.2	96.2	96      95.9	95.7	95.6	95.3	95;

52.6    57.6    62.6    66.6	79.4	85      88      90      91.2	92.2	93      93.6	94      94.4	94.7	95.1	95.5	95.9	96      96.1	96      96      95.8	95.7	95.5	95.1	94.6	94.5;
52.1    57.1    62.1    66.1	79.2	84.8	87.9	89.9	91.2	92.2	93      93.5	94      94.4	94.7	95.1	95.6	95.9	95.9	95.9	95.8	95.7	95.5	95.2	94.8	94.6	94.5	0;
51.7    56.7    61.7    65.7	78.8	84.5	87.7	89.7	91      92      92.8	93.4	93.9	94.3	94.6	95.1	95.7	95.8	95.8	95.7	95.6	95.4	95.1	94.8	94.8	0       0       0;
51.3    56.3    61.3    65.3	78.6	84.3	87.5	89.4	90.9	91.9	92.6	93.3	93.8	94.2	94.6	95.1	95.6	95.6	95.6	95.5	95.2	95      94.7	0       0       0       0       0;
45.8    50.8    60.8    64.8	78.2	84.1	87.2	89.3	90.8	91.8	92.6	93.2	93.7	94.1	94.6	95.2	95.5	95.5	95.5	95.2	94.9	94.7	0       0       0       0       0       0;
45.2    50.2    60.2    64.2	77.8	83.7	87      89.1	90.5	91.6	92.4	93      93.6	94      94.6	95.2	95.4	95.4	95.2	94.8	94.7	0       0       0       0       0       0       0;
49.7    54.7    59.7    63.7	77.3	83.4	86.7	88.8	90.3	91.4	92.2	92.9	93.4	93.9	94.5	95      95.1	95.1	94.8	94.6	0       0       0       0       0       0       0       0;
49      54      59      63  	76.9	82.9	86.3	88.5	90.1	91.2	92      92.7	93.3	93.8	94.4	94.9	94.9	94.8	94.7	0       0       0       0       0       0       0       0       0;
48.3    53.1    58.1    62.1	76.3	82.5	86.1	88.3	89.9	91      91.9	92.6	93.2	93.7	94.4	94.7	94.6	94.7	0       0       0       0       0       0       0       0       0       0;
47.7    52.8    57.8    61.8	75.9	82.2	85.7	88      89.6	90.8	91.7	92.4	92.9	93.6	94.3	94.5	94.5	0       0       0       0       0       0       0       0       0       0       0;

47.2    52.2    57.2    61.2	75.6	82      85.6	87.9	89.4	90.6	91.5	92.3	92.9	93.5	94.2	94.5	94.4	0       0       0       0       0       0       0       0       0       0       0;
50.7    55.7    60.7    64.7	78      83.7	86.9	89      90.4	91.4	92.2	92.9	93.5	93.9	94.4	94.3	0       0       0       0       0       0       0       0       0       0       0       0;
50      55      60      64      77.5	83.4	86.6	88.7	90.2	91.2	92.1	92.8	93.3	93.8	94.2	94.2	0       0       0       0       0       0       0       0       0       0       0       0;
49.3    54.3    59.3    63.3	76.9	82.9	86.2	88.3	89.9	91      91.9	92.6	93.2	93.6	93.9	0       0       0       0       0       0       0       0       0       0       0       0       0;
48.7    53.7    58.7    62.7	76.4	82.5	85.9	88.2	89.7	90.8	91.7	92.4	92.9	93.5	93.8	0       0       0       0       0       0       0       0       0       0       0       0       0;
47.7    52.7    57.7    61.7	76      82.2	85.6	87.8	89.4	90.6	91.5	92.2	92.8	93.4	93.8	0       0       0       0       0       0       0       0       0       0       0       0       0;
47.3    52.3    57.3    61.3	75.2	81.5	85.1	87.5	89.1	90.3	91.2	92      92.5	93.2	0       0       0       0       0       0       0       0       0       0       0       0       0       0;
46.2    51.2    56.2    60.2	74.7	81      84.6	87.1	88.7	89.9	90.9	91.7	92.4	93.1	0       0       0       0       0       0       0       0       0       0       0       0       0       0];

efficiency.map = efficiency.map/100.0;

efficiency.rpm = [0 200 300 400 800 1200 1600 2000 2400 2800 3200 3600 4000 4400 4800 5200 5600 6000 6400 6800 7200 7600 8000 8400 8800 9200 9600 10000];%11400];
efficiency.torque = [0 6 10 12 24 36 47 59 71 83 95 107 119 130 142 154 166 178 190 201 212 223 235 247 258 271 286 304];



else
efficiency.map = [
 50.0    40.0    20.0    10.0     5.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0     0.0;
 60.0    50.0    45.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    40.0    38.0    37.0    36.0    35.0    34.0    33.0    33.0    32.0    32.0;
 59.0   62.36	73.77	77.71	79.62	80.79	81.41	81.74	81.95	82.06	81.95	81.91	81.82	81.52	81.33	81.04	80.75	80.44	80.03	79.75	79.32	78.91	78.47	77.97	77.46	76.98	76.54	76.08	75.61	75.18;
 58.0   73.88	83.03	85.44	87.08	88.13	88.45	88.77	88.86	88.96	88.98	88.97	88.88	88.78	88.67	88.52	88.32	88.14	87.91	87.67	87.45	87.14	86.87	86.60	86.26	86.01	85.67	85.43	85.09	84.86;
 57.0   78.56	85.16	87.98	90.04	90.37	90.58	91.05	91.15	91.35	91.49	91.35	91.35	91.36	91.22	91.19	91.02	90.94	90.81	90.62	90.44	90.26	90.06	89.86	89.61	89.43	89.22	89.02	88.80	88.60;
 56.0   80.25	87.40	90.59	91.39	92.07	92.46	92.66	92.72	92.93	92.88	92.96	92.92	92.87	92.88	92.75	92.65	92.56	92.45	92.29	92.19	92.01	91.85	91.67	91.53	91.34	91.13	90.95	90.82	90.65;
 55.0   81.23	87.43	90.20	91.35	92.17	92.68	93.03	93.19	93.26	93.46	93.38	93.45	93.50	93.49	93.36	93.32	93.16	93.05	92.85	92.63	92.39	92.06	91.76	91.42	91.04	90.89	 0.00	 0.00	  0.0;
 54.0   82.08	88.52	91.03	92.28	92.96	93.42	93.75	93.92	93.96	93.97	93.88	93.87	93.63	93.55	93.22	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	  0.0;
 53.0   82.82	88.89	91.37	92.78	93.25	93.62	93.83	93.80	93.88	93.76	93.51	93.30	92.81	92.10	91.42	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	  0.0;
 52.0   82.99	90.65	92.76	93.44	93.85	94.12	94.11	93.97	93.77	93.53	92.86	91.95	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	  0.0;
 51.0   81.01	88.74	91.39	92.55	92.97	93.30	93.29	93.11	92.66	91.93	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	  0.0;
 50.0   79.97	88.08	91.02	92.30	92.61	92.93	92.63	92.26	91.73	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	  0.0;
 50.0   78.31	87.63	90.48	91.78	92.32	92.33	92.08	91.60	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00 	 0.00	  0.0;
 50.0   77.50	87.22	90.04	91.66	92.15	92.10	91.65	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	 0.00	  0.0];

efficiency.map = efficiency.map/100.0;

efficiency.rpm = [0 500 1000 2000 3000 4000  5000 6000 7000 8000 9000 10000 11000 12000];%11400];
efficiency.torque = [0 10	20	30	40	50	60	70	80	90	100	110	120	130	140	150	160	170	180	190	200	210	220	230	240	250	260	270	280	290];
end


%
% Determine the maximum power, using the "zero" reqion for which the
% engine assumed to be unable to work.
%
[m n] = size(efficiency.map);
efficiency.maximum_power = 0;
for c=1:n
    for r=1:m
        power = efficiency.rpm(r)*efficiency.torque(c)*efficiency.map(r,c);
        if power > efficiency.maximum_power; efficiency.maximum_power = power;end
    end
end
% convert it from max torque*rpm to Watt, also exclude the efficiency
efficiency.maximum_power = efficiency.maximum_power / max(max(efficiency.map)) * (2*pi) / 60;


%
% Set the zero reqion to the nearest efficieny value for spline or any
% other interpolation to work gracefully. We apply a maximum power
% limitation to set that region to zero-eff after the interpolation,
% smoothly using a sigmoid-like function.
%
[m n] = size(efficiency.map);
for c=1:n
    for r=2:m
        if efficiency.map(r,c)==0
            efficiency.map(r,c) = efficiency.map(r-1,c);
        end
    end
end


%
% Function parameter (flat eff, max_eff, grid size etc...)
%
efficiency.function_parameter = function_parameter;


%
% Prepare a fine lookup table
%
efficiency.torque_min = min(efficiency.torque);
efficiency.torque_max = max(efficiency.torque);
efficiency.rpm_min = min(efficiency.rpm);
efficiency.rpm_max = max(efficiency.rpm);
if isequal(efficiency.fun, @get_efficiency_fun4)
efficiency.torque_n = efficiency.function_parameter;
efficiency.rpm_n    = efficiency.function_parameter;

efficiency.grid_torque = efficiency.torque_min + (efficiency.torque_max-efficiency.torque_min)*(0:(efficiency.torque_n-1))/(efficiency.torque_n-1);
efficiency.grid_rpm    = efficiency.rpm_min + (efficiency.rpm_max-efficiency.rpm_min)*(0:(efficiency.rpm_n-1))/(efficiency.rpm_n-1);

efficiency.torque_delta = (efficiency.torque_max-efficiency.torque_min)/(efficiency.torque_n-1);
efficiency.rpm_delta = (efficiency.rpm_max-efficiency.rpm_min)/(efficiency.rpm_n-1);

efficiency.lookup = zeros(efficiency.torque_n, efficiency.rpm_n);
for i=1:efficiency.torque_n
    torque = efficiency.grid_torque(i)*ones(size(efficiency.grid_rpm));
    efficiency.lookup(i,:) = get_efficiency_fun1(torque, efficiency.grid_rpm);
end
end

if plot_flag
    figure(3)
    efficiency_plot()
end



function efficiency_plot
%
% Prepare a plot for visual inspection
%
global efficiency

torque  = 1:0.25:efficiency.torque_max;
rpm     = 10:5:efficiency.rpm_max;

n = length(torque);
m = length(rpm);


x = zeros(n,m);
y = zeros(n,m);

for i=1:n
    x(i,:) = rpm';
end

for i=1:m
    y(:,i) = torque;
end


eff = get_efficiency(y, x);

v= 0:0.02:1;
contourf(rpm, torque, eff, v);
c = contourc(rpm, torque, eff, v);
hold on
contour(rpm, torque, eff, v);
hold off
colormap(jet(256))
colorbar
axis([0 efficiency.rpm_max 0 efficiency.torque_max])



function eff = get_efficiency(torque, rpm)
%
% This is the main matlab function to be called when the effiency is needed
%
global efficiency
eff = efficiency.fun(torque, rpm);



function eff = get_efficiency_fun1(torque, rpm)
%
% This uses an interpolation on the original data points to determine the
% effiency.  This is slow but accurate. Since the zero-region is flatten
% out, the maximum power is applied externally through a sigmoid-like
% function.
%
global param
global efficiency

eff = interp2(efficiency.torque,efficiency.rpm,efficiency.map,abs(torque),rpm,'linear');
rpm_torque_max = efficiency.maximum_power * 60 / (2*pi);
eff = eff ./ (1+exp((rpm.*torque - rpm_torque_max)/20000));



function eff = get_efficiency_fun2(torque, rpm)
%
% Flat-efficiency function with maximum-power and zero-eff at low
% torque/rpm limitations
%
global param
global efficiency

rpm_torque_max = efficiency.maximum_power * 60 / (2*pi);

pow = rpm.*abs(torque);

p1 = 1 ./ (1+exp(-rpm/250));
p2 = 1 ./ (1+exp(-abs(torque)/12));
p3 = 1 ./ (1+exp((pow - rpm_torque_max)/20000));

eff = p1.*p2.*p3*efficiency.function_parameter;



function eff = get_efficiency_fun3(torque, rpm)
%
% Flat efficiency.
%
global efficiency
eff = ones(size(rpm))*efficiency.function_parameter;



function eff = get_efficiency_fun4(torque, rpm)
%
% The efficiency value is determined by choosing the nearest point on the
% fine-grained lookup table. No interpolation is needed at this process.
% Thus, this is fast.
%
global efficiency

eff = ones(size(torque))*0.0001;

[n,m] = size(torque);
N = n*m;

for i=1:N
    n_torque = round((torque(i)-efficiency.torque_min)/efficiency.torque_delta)+1;
    n_rpm = round((rpm(i)-efficiency.rpm_min)/efficiency.rpm_delta)+1;
    if n_torque >= 1 && n_torque<=efficiency.torque_n && n_rpm>=1 && n_rpm<=efficiency.rpm_n
        eff(i) = efficiency.lookup(n_torque, n_rpm);
    end
end



function h = subtightplot(m,n,p,x,y,lim,label,str,stair_flag)
if nargin == 8
    stair_flag = 0;
end

gap_vert   = 0.006;
gap_horz   = 0;
marg_lower = 0.05;
marg_upper = 0.03;
marg_left  = 0.09;
marg_right = 0.01;

%note n and m are switched as Matlab indexing is column-wise, while subplot indexing is row-wise :(
[subplot_col,subplot_row]=ind2sub([n,m],p);  

% note subplot suppors vector p inputs- so a merged subplot of higher dimentions will be created
subplot_cols=1+max(subplot_col)-min(subplot_col); % number of column elements in merged subplot 
subplot_rows=1+max(subplot_row)-min(subplot_row); % number of row elements in merged subplot   

% single subplot dimensions:
height=(1-(marg_lower+marg_upper)-(m-1)*gap_vert)/m;
width =(1-(marg_left+marg_right)-(n-1)*gap_horz)/n;

% merged subplot dimensions:
merged_height=subplot_rows*( height+gap_vert )- gap_vert;
merged_width= subplot_cols*( width +gap_horz )- gap_horz;

% merged subplot position:
merged_bottom=(m-max(subplot_row))*(height+gap_vert) + marg_lower;
merged_left=(min(subplot_col)-1)*(width+gap_horz) + marg_left;
pos_vec=[merged_left merged_bottom merged_width merged_height];

% h_subplot=subplot(m,n,p,varargin{:},'Position',pos_vec);
% Above line doesn't work as subplot tends to ignore 'position' when same mnp is utilized
h = subplot('Position',pos_vec);

if (stair_flag)
    stairs(h,x,y,'b');
    ax = axis;
    hold on
    plot([min(x) max(x)],[0 0],'b:');
    hold off
else
    plot(h,x,y,'b');
    ax = axis;
    hold on
    plot([min(x) max(x)],[0 0],'b:');
    hold off
end
if p~=m
    set(h, 'XTickLabel', [])
end
set(h, 'FontSize', 8)
set(h, 'FontName', 'Times')

hl = ylabel(h, label);
set(hl, 'Units', 'normalized')
set(hl, 'Position', [-marg_left*0.7 0.5  -1])
set(hl, 'FontSize', 10)

ymin = min(lim(1),ax(3));
ymax = max(lim(2),ax(4));

axis([min(x) max(x) ymin ymax]);
ax = axis;

x_rel = 0.2;
y_rel = 0.2;
x_loc = (ax(2)-ax(1))*x_rel + ax(1);
y_loc = (ax(4)-ax(3))*y_rel + ax(3);
text(x_loc,y_loc,str,'Color','r','FontName', 'Times', 'FontSize',11)

if (nargout < 1)
    clear h;  
end



function draw_graphs(fig)
%These plots represents speed and acceleration in versus time
%speed and acceleration obtained through  Monto-Carlo approach 
%Segments of time(dt) are  not equal.So, samples of time should obtained
% through these segments. 

global vectors
global param

N = vectors.N;

% Acceleration
v_square = vectors.v.^2;
a = [v_square(2:N+1)-v_square(1:N)]./[2*vectors.dr];

% calculate time samples using duration dt 
dt = 2*vectors.dr./(vectors.v(2:N+1)+vectors.v(1:N));

% Cumulative addition of dt to get time

E = zeros(size(vectors.v));
time = zeros(size(vectors.v));
for j=2:N+1
    E(j) = E(j-1) + vectors.dE(j-1);
    time(j)=time(j-1) + dt(j-1);
end

SOC = 100*(param.battery_initial_charge_percent/100*param.battery_capacity_kWh*3.6e6 - E) / (param.battery_capacity_kWh*3.6e6);

 
P = vectors.dE ./ dt;

 
if nargin == 0
    fig = 1;
end
sfigure(fig);
clf

t = time/60;

a = [a; a(end)];
torque = [vectors.torque_engine; vectors.torque_engine(end)];
rpm = [vectors.rpm_engine; vectors.rpm_engine(end)];
eff = [vectors.efficiency; vectors.efficiency(end)];
P = [P; P(end)];
v_average = sum(vectors.dr)/time(end);

H = subtightplot(9,1,1, t, vectors.v*3.6 , [0 -inf]   , 'v (km/h)'    , sprintf('v_{avg} = %.2f km/h = %.2f m/sec', v_average*3.6, v_average));
h = subtightplot(9,1,2, t, a             , [-2.3 2.3] , 'a (m/sec^2)' , sprintf('a_{max} = %.2f m/sec^2 = %.2fg', max(a), max(a)/9.8), 1);
h = subtightplot(9,1,3, t, vectors.h     , [+inf -inf], 'Elev (m)'    , sprintf('\\Delta{h_{max}} = %.2f m', max(vectors.h)-min(vectors.h)));
h = subtightplot(9,1,4, t, torque        , [-110 110] , 'Tor (Nm)'    , sprintf('torque_{max} = %.1f N.m ', max(vectors.torque_engine)), 1);
h = subtightplot(9,1,5, t, rpm/1000      , [0 3.2]    , 'RPM (x1000)' , sprintf('rpm_{max} = %.1f rpm = %.1f rad/s', max(vectors.rpm_engine), max(vectors.rpm_engine)*0.104));
h = subtightplot(9,1,6, t, eff*100       , [0 120]    , 'Eff (%)'     , sprintf('eff_{max} = %.1f%% ', max(vectors.efficiency)*100), 1);
h = subtightplot(9,1,7, t, E/3.6e6       , [+inf 0.1] , 'Energy (kWh)', sprintf('E_{cumulative} = %.4f kWh     (%.3f MJ)', E(length(E))/3.6e6, E(length(E))/1e6));
h = subtightplot(9,1,8, t, P/1000        , [-55 55]   , 'Power (kW)'  , sprintf('P_{max} = %.1f kW', max(P)/1000),1);
h = subtightplot(9,1,9, t, SOC           , [+inf -inf], 'SOC (%)'     , sprintf('\\Delta{SOC} = %.2f%%     (%.0f kWh Battery)', SOC(length(SOC)) - SOC(1), param.battery_capacity_kWh));

ht = title(H,sprintf('Monte Carlo Optimization (%.1f km route)', sum(vectors.dr)/1000));
set(ht, 'FontSize', 12)
set(ht, 'FontName', 'Times')
set(ht, 'FontWeight', 'Normal')

hl = xlabel(h, 'Time (min)');
set(hl, 'FontSize', 10)

    T = table(time,E);
    filename = 'Energy_Time.csv';
    writetable(T,filename) 
    
drawnow



function h = sfigure(h)
% SFIGURE  Create figure window (minus annoying focus-theft).
%
% Usage is identical to figure.
%
% Daniel Eaton, 2005
%
% See also figure

if nargin>=1 
	if ishandle(h)
		set(0, 'CurrentFigure', h);
	else
		h = figure(h);
	end
else
	h = figure;
end



function route = get_route_straight(distance, grade_percent, N)
norm = (0:N-1)/(N-1);

x = norm*distance;
y = zeros(size(x));
z = x*grade_percent/100;

route = [x; y ;z]';

total_distance = sum(sqrt(sum(diff(route)'.^2)));

route = route * distance/total_distance;



function route = get_route_gaussian(distance, mean, sigma, max_elevation, N)

norm = (0:N-1)/(N-1);

x = norm*distance;
y = zeros(size(x));
z = max_elevation*exp(-0.5*((x-mean)/sigma).^2);

route = [x; y ;z]';

total_distance = sum(sqrt(sum(diff(route)'.^2)));

route = route * distance/total_distance;



function route = get_route_file(file_name)

m = csvread(file_name);   

R = 6367449;
%R = 6372800;

latitude  = m(:,1)/180*pi;
longitude = m(:,2)/180*pi;
elevation = m(:,3);

r_spherical = elevation + R;
r_polar = r_spherical .* cos(latitude);

x = r_polar     .* cos(longitude);
y = r_polar     .* sin(longitude);
z = r_spherical .* sin(latitude);

coordinate = [x';y';z'];

theta = acos(z./r_spherical);
phi   = acos(x./r_polar);

theta0 = theta(1);
phi0   = phi(1);

T1 = [cos(phi0) sin(phi0) 0; -sin(phi0) cos(phi0) 0;0 0 1];
T2 = [cos(theta0) 0 -sin(theta0);0 1 0; sin(theta0) 0 cos(theta0)];
transform = T2*T1;

coordinate_top = transform * coordinate;

x = coordinate_top(1,:);
y = coordinate_top(2,:);
z = coordinate_top(3,:) - R - elevation(1);

dx = diff(x);
dy = diff(y);
dz = diff(z);

route = [x; y ;z]';
