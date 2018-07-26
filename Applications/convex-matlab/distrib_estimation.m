dim=4; %
a = 1; % variance of isotropic Gaussian
dist = 1.5; % travel time
num_steps = 5;
num_repeat = 6000; % num repeats for the prescribed num steps

starting_pt_filename = 'corner_cube_4.txt'
x0 = importdata(starting_pt_filename,'\t')';

% x0 = zeros(dim,1);
% for i = 1:dim
%     x0(i) = 0.99;
% end
% 
% fid = fopen('corner_cube.txt','wt');
%     fprintf(fid,'%g\t',x0(:,1));
%     fprintf(fid,'\n');
% fclose(fid)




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
convex_name = 'cube';
K = ConvexBody(P_cube,E,eps,flags);

if(~K.in_K(x0))
    fprintf('starting point not in convex! Aborting computation')
    return
end

x_HMC = zeros(num_repeat,dim);
x_ = x0;

tot_steps_HMC = 0.;
for i =1:num_repeat
    x_ = x0;
    for j = 1:num_steps
        u_ = randn(dim,1);
        fid = fopen('dump.txt','at');
        fprintf(fid,'%.15f\t',x_(:,1));
        fprintf(fid,'\n');
        fclose(fid)
        fid = fopen('u_dump.txt','at');
        fprintf(fid,'%.15f\t',u_(:,1));
        fprintf(fid,'\n');
        fclose(fid)
        [x_,u_,nsteps] = HMC(x_,u_,K.A,K.b,a,dist)
        tot_steps_HMC = tot_steps_HMC + double(nsteps);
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

params_str = strcat([convex_name,'_',num2str(dim) , '_' , num2str(a) , '_' , num2str(dist)]);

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
figure
scatter(x_HMC(:,1),x_HMC(:,2));
