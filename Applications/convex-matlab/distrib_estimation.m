dim=4; %
a = 1; % variance of isotropic Gaussian
dist = 1.5; % travel time
num_steps = 5;
num_repeat = 6000; % num repeats for the prescribed num steps

x0 = zeros(dim,1); % starting point
for i = 1:dim
    x0(i) = 0.099;
end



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


K = ConvexBody(P_simplex_iso,E,eps,flags);
%K = ConvexBody(P_cube,E,eps,flags);


x_HMC = zeros(num_repeat,dim);
x_ = x0;

for i =1:num_repeat
    x_ = x0;
    for j = 1:num_steps
        u_ = randn(dim,1);
        [x_,u_] = HMC(x_,u_,K.A,K.b,a,dist);
    end
    x_HMC(i,:) = x_;
end

x_HAR = zeros(num_repeat,dim);
x_ = x0;

for i =1:num_repeat
    x_ = x0;
    for j = 1:num_steps
        x_ = K.getNextPoint(x_,a,0);
    end
    x_HAR(i,:) = x_;
end

fid = fopen('HMC_samples_distrib.txt','wt');
for ii = 1:size(x_HMC,1)
    fprintf(fid,'%g\t',x_HMC(ii,:));
    fprintf(fid,'\n');
end
fclose(fid) 

fid = fopen('HAR_samples_distrib.txt','wt');
for ii = 1:size(x_HAR,1)
    fprintf(fid,'%g\t',x_HAR(ii,:));
    fprintf(fid,'\n');
end
fclose(fid)

scatter(x_HAR(:,1),x_HAR(:,2));
figure
scatter(x_HMC(:,1),x_HMC(:,2));
