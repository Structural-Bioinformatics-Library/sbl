%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%script usage: modify the variables after the definition of the convexes bodies. The
%output filename will depend on the value of the parameters

%output: HMC_samples_distrib_PARAMS.txt : point sampled with HMC
%output: HMC_nsteps_PARAMS.txt: average number of internal steps (ie reflections
%+1) in each HMC steps. Qualify how much more expensive HMC is compared to
%HAR
%output: HAR_samples_distrib_PARAMS.txt : point sampled with HAR

clear all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%variables to change
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

dim=40; % dimension of the system 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%end of variables to change
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%list of available convex bodies
[P_cube, cube_vol] = makeBody('cube',dim);
[P_long_box, long_box_vol] = makeBody('long_box',dim);
[E_ellipsoid, ellipsoid_vol] = makeBody('ellipsoid',dim);
[E_ball, ball_vol] = makeBody('ball',dim);
[P_simplex_iso, simplex_iso_vol] = makeBody('isotropic_simplex',dim);
[P_simplex_std, simplex_std_vol] = makeBody('standard_simplex',dim);
[P_birkhoff] = makeBody('birkhoff', ceil(sqrt(dim)));
[P_triply_stoch] = makeBody('triply_stochastic', ceil(dim^(1/3)));

E=[]
flags = '-walk har';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%variables to change
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

a = 0.001; % variance of isotropic Gaussian
num_steps = 20; %we look at the distribution P^(num_steps) (x0,.) with P the markov kernel of the random walk
num_repeat = 500; % num repeats for the prescribed num steps
convex_name = 'cube'; %this is used for the output filename
K = ConvexBody(P_simplex_std,E,eps,flags); %here, pick one of the convex defined before
starting_pt_filename = 'corner_cube_4.txt'; %file with starting point coords

%HMC specific variables
max_number_reflection = 50*dim; %maximum number of reflection allowded by the HMC random walk
max_travel_time = 0.2; % travel time
%Note: here, we use a fixed travel time. But we might want a travel time
%that depends on the dimension for example.
%Note2: if the travel time is too high compared with the
%max_number_reflection, the HMC random walk will be stuck at the starting
%point! That's why we might want a random travel time.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%end of variables to change
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%x0 = importdata(starting_pt_filename,'\t')';
 x0 = zeros(dim,1);
 for i = 1:dim
     x0(i) = -1./(dim+1.) + 0.01;
 end

if(~K.in_K(x0))
    fprintf('starting point not in convex! Aborting computation')
    return
end

x_HMC = zeros(num_repeat,dim);
x_ = x0;

tot_steps_HMC = 0.;
num_fail = 0;
for i =1:num_repeat
    x_ = x0;
    %x_
    if mod(i,100) == 0
        i;
    end
    for j = 1:num_steps
        u_ = randn(dim,1);
        travel_time = max_travel_time * rand();
        [x__,u__,nsteps] = HMC(x_,u_,K.A,K.b,a,travel_time,max_number_reflection);
        tot_steps_HMC = tot_steps_HMC + double(nsteps);
        if(nsteps < max_number_reflection)
            x_ = x__;
            u_ = u__; 
        else
            num_fail = num_fail + 1;
        end
    end
    x_HMC(i,:) = x_;
end

avg_steps_HMC = double(tot_steps_HMC)/num_repeat/num_steps;

x_HAR = zeros(num_repeat,dim);
x_ = x0;

for i =1:num_repeat
    x_ = x0;
    for j = 1:num_steps
        x_ = K.getNextPoint(x_,a,0);
    end
    x_HAR(i,:) = x_;
end

params_str = strcat([convex_name,'_',num2str(dim) , '_' , num2str(a) , '_' , num2str(travel_time)]);

fid = fopen(strcat(['HMC_samples_distrib_', params_str , '.txt']),'wt');
for ii = 1:size(x_HMC,1)
    fprintf(fid,'%g\t',x_HMC(ii,:));
    fprintf(fid,'\n');
end
fclose(fid) 

fid = fopen(strcat(['HMC_nsteps_', params_str , '.txt']),'wt');
fprintf(fid,'%d',avg_steps_HMC);
fclose(fid);


fid = fopen(strcat(['HAR_samples_distrib_', params_str , '.txt']),'wt');
for ii = 1:size(x_HAR,1)
    fprintf(fid,'%g\t',x_HAR(ii,:));
    fprintf(fid,'\n');
end
fclose(fid)

scatter(x_HAR(:,1),x_HAR(:,2));
title('HAR')
figure
scatter(x_HMC(:,1),x_HMC(:,2));
title('HMC')
