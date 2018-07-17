dim=2;
[P_cube, cube_vol] = makeBody('cube',dim);
[P_long_box, long_box_vol] = makeBody('long_box',dim);
[E_ellipsoid, ellipsoid_vol] = makeBody('ellipsoid',dim);
[E_ball, ball_vol] = makeBody('ball',dim);
[P_simplex_iso, simplex_iso_vol] = makeBody('isotropic_simplex',dim);
[P_simplex_std, simplex_std_vol] = makeBody('standard_simplex',dim);
[P_birkhoff] = makeBody('birkhoff', ceil(sqrt(dim)));
[P_triply_stoch] = makeBody('triply_stochastic', ceil(dim^(1/3)));
flags = '-walk hmc2';
eps = 0.20;
E=[];

num = 6000;
A = [1 0;-1 0;0 1;0 -1];
b = [1;1;1;1];
K = ConvexBody(P_simplex_iso,E,eps,flags);
x = zeros(num,2);
u = zeros(num,2);
x_ = [0.01;0.01];
%x_(1)= 0.1119;
%x_(2)=-0.2088;

a = 0.2;
%u_ = randn(2,1);
u_ = [1;0.01];
for i =1:num
    u_ = randn(2,1);
    u(i,:) = u_;
    [x_,u_] = HMC(x_,u_,K.A,K.b,a);
    %if(~in_K(K,x_))
    %    x_=HMC(x(i-1,:)',u_,K.A,K.b,a);
    %end
    x(i,:) = x_;
end

scatter(x(:,1),x(:,2));