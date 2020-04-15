dim=4;
a = 1;
dist = 1.5;
num = 600;

x0 = zeros(dim,1);
for i = 1:dim
    x0(i) = 0.99;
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

K = ConvexBody(P_cube,E,eps,flags);



x_HMC = zeros(num,dim);
x_ = x0;

for i =1:num
    u_ = randn(dim,1);
    [x_,u_] = HMC(x_,u_,K.A,K.b,a,dist);
    x_HMC(i,:) = x_;
end

x_HAR = zeros(num,dim);
x_ = x0;

for i =1:num
    x_ = K.getNextPoint(x_,a,0);
    x_HAR(i,:) = x_;
end

fid = fopen('HMC_samples.txt','wt');
for ii = 1:size(x_HMC,1)
    fprintf(fid,'%g\t',x_HMC(ii,:));
    fprintf(fid,'\n');
end
fclose(fid)

fid = fopen('HAR_samples.txt','wt');
for ii = 1:size(x_HAR,1)
    fprintf(fid,'%g\t',x_HAR(ii,:));
    fprintf(fid,'\n');
end
fclose(fid)

scatter(x_HAR(:,1),x_HAR(:,2));
figure
scatter(x_HMC(:,1),x_HMC(:,2));
