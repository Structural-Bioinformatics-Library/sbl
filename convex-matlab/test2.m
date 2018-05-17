%a bunch of tests to make sure all of the functions are working properly

parent_dir = cd(cd('..'));
addpath(parent_dir);

%set the dimension for all the tests
dim = 15;

%let's make a lot of bodies that we'll test
[P_cube, cube_vol] = makeBody('cube',dim);
[P_long_box, long_box_vol] = makeBody('long_box',dim);
[E_ellipsoid, ellipsoid_vol] = makeBody('ellipsoid',dim);
[E_ball, ball_vol] = makeBody('ball',dim);
[P_simplex_iso, simplex_iso_vol] = makeBody('isotropic_simplex',dim);
[P_simplex_std, simplex_std_vol] = makeBody('standard_simplex',dim);
[P_birkhoff] = makeBody('birkhoff', ceil(sqrt(dim)));
[P_triply_stoch] = makeBody('triply_stochastic', ceil(dim^(1/3)));
P_halfspace.A = [-1 zeros(1,dim-1)];
P_halfspace.b = 0;
P_halfspace.p = [0.5; zeros(dim-1,1)];
P_long_box2 = P_long_box;
P_long_box2.p = [-90; .5*ones(dim-1,1)];



epsilons2 = [0.6,0.4,0.2,0.1,0.05]';
rep = 100;
eps_errors = zeros(size(epsilons2,1),1);
eps_steps = zeros(size(epsilons2,1),1);
parfor i = 1:size(epsilons2,1)
    for j = 1:rep 
        [v,T,nsteps,hmc_steps] = Volume(P_simplex_iso,[],epsilons2(i),'-walk char -num_t 1');
        eps_errors(i) = eps_errors(i) + abs(simplex_iso_vol-v)/simplex_iso_vol/rep;
        eps_steps(i) = eps_steps(i) + nsteps/rep;
    end
end


eps_errors_hmc = zeros(size(epsilons2,1));
eps_steps_hmc = zeros(size(epsilons2,1),1);
parfor i = 1:size(epsilons2,1)
    for j = 1:rep
        [v,T,nsteps,hmc_steps] = Volume(P_simplex_iso,[],epsilons2(i),'-walk hmc -num_t 1');
        eps_errors_hmc(i) = eps_errors_hmc(i) + abs(simplex_iso_vol-v)/simplex_iso_vol/rep;
        eps_steps_hmc(i) = eps_steps_hmc(i) + hmc_steps/rep;
    end
end

figure
plot(epsilons2,eps_errors);
title('errors')
hold on
plot(epsilons2,eps_errors_hmc);
legend('char','hmc')

figure
plot(epsilons2,eps_steps);
title('number of steps')
hold on
plot(epsilons2,eps_steps_hmc);
legend('char','hmc')

% 
% 
% 
% commands = [
%     '[v,T,nsteps,hmc_steps]=Volume(P_simplex_iso,[],0.2,''-walk hmc -num_t 1'');                                                             ';
%     ];
% 
% outputs = [...
%     simplex_iso_vol;
%     ];
% 
% numrep = 1;
% 
% errors = zeros(size(commands,1));
% numsteps = zeros(size(commands,1));
% 
% 
% flags = '-walk hmc2';
% eps = 0.20;
% E=[];
% 
% %prepare our objects
% % num = 1000;
% % K = ConvexBody(P_cube,E,eps,flags);
% % x = zeros(2,num);
% % x_ = [0,0];
% % a = 5;
% % for i =1:num
% %     x_ = getNextPoint(K,x_,a,1);
% %     x(:,i) = x_;
% % end
% % 
% % scatter(x(1,:),x(2,:));
% % 
% % figure
% % Estimate a continuous pdf from the discrete data
% % h = histogram2(x(1,:),x(2,:))
% % gridx1 = -1:.1:1;
% % gridx2 = -1:.1:1;
% % [x1,x2] = meshgrid(gridx1, gridx2);
% % x1 = x1(:);
% % x2 = x2(:);
% % xi = [x1 x2];
% % values = ksdensity(x',xi);
% % for i=1:size(xi,1)
% %     val = exp(-a*(xi(i,1)*xi(i,1) + xi(i,2) * xi(i,2)));
% %     values(i) = values(i) / val;
% %     if values(i) > 10
% %         values(i) = 10;
% %     end
% % end
% % max(values);
% % R = reshape(values,length(gridx1),length(gridx2));
% % surf(gridx1,gridx2,R);
% % dlmwrite('x.txt',x(1,:),'delimiter',' ');
% % dlmwrite('y.txt',x(2,:),'delimiter',' ');
% % obj = gmdistribution.fit(x',1);
% % obj.Sigma;
% % 1/sqrt(2*obj.Sigma(1));
% for j=1:numrep
%     
%     
%     for i=1:size(commands,1)
%         eval(commands(i,:));
%         if outputs(i)~=-1
%             errors(i) = errors(i) + abs(outputs(i)-v)/outputs(i);
%             numsteps(i) = numsteps(i) + nsteps;
%             fprintf('error %d \n',abs(outputs(i)-v)/outputs(i));
%             fprintf('steps num %d \n',hmc_steps);
%             %if errors(i) > 0.8
%             %   error('The error on the command %s is suspiciously high (%f).\n', strtrim(commands(i,:)), errors(i));
%             %end
%         end
%     end
%     
% end
% 
% 
% errors(1) = errors(1) / numrep;
% fprintf('mean error %d \n',errors(1));
% fprintf('mean steps num %d \n',numsteps(1)/numrep);
% for i=1:size(commands,1)
%     fprintf('Test case %d: %s', i, strtrim(commands(i,:)));
%     if outputs(i)==-1
%         fprintf('...no target answer, but completed successfully.\n');
%     else
%         fprintf('...completed with eps=%f.\n', errors(i));
%     end
% end
% 
% fprintf('Highest error was %f\n', max(errors));