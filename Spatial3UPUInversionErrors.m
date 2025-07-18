% Spatial3UPURInversionErrors.m
% Translational 3-UPU inversion error analysis

%Returns:
% ans =
%      1
% ans =
%     1.0020
% ans =
%     2.4334

close all;clear; clc;

n=100;
ntype=2;

epsilon = 0.0001;
xoffset= 0.1;
yoffset= 0.1;
%if xoffset=yoffset=0 the singular position is a nexus configuration
%see https://www.parallemic.org/Reviews/Review008.html

r_base = 1;
r_platform = 0.6;
sing_position = 0;

% input motion
x_traj = xoffset+ones(1,n);
y_traj = yoffset+ones(1,n);
z_traj = linspace(sing_position-epsilon, sing_position+epsilon, n)';

% Output
E_inv = zeros(n,1);
E_K = zeros(n,1);
E_svd = zeros(n,1);

for i = 1:n
    %Inverse kinematics
    sols=Spatial3UPU_inverse_kinematics([r_base r_platform], [x_traj(i) y_traj(i) z_traj(i)]);
    
    s1=sols.pos.Bi(1,:)-sols.pos.Ai(1,:);
    s2=sols.pos.Bi(2,:)-sols.pos.Ai(2,:);
    s3=sols.pos.Bi(3,:)-sols.pos.Ai(3,:);
    
    % ----- INV method -----
    A = [s1;s2;s3];
    B = eye(3);
    
    B_inv = A * inv(A) * B;
    e_inv = B_inv - B;
    E_inv(i) = norm(e_inv,ntype);
    
    % ----- K method -----
    A_K=[cross(s2',s3') cross(s3',s1') cross(s1',s2')]./(cross(s1,s2)*s3');
    e_K = A * A_K - B;
    E_K(i) = norm(e_K,ntype);
    
    % ----- SVD Method -----
    [Um,Sm,Vm] = svd(A);
    S_diag = diag(Sm);
    Cm = (Um' * B) ./ S_diag;
    B_svd = A * (Vm * Cm);
    e_svd = B_svd - B;
    E_svd(i) = norm(e_svd,ntype);
end

figure;
plot(z_traj, E_inv, 'LineWidth', 2, 'DisplayName', 'Matlab Num. Inverse');
figure
plot(z_traj, E_K, 'LineWidth', 2, 'DisplayName', 'K inv');
figure
plot(z_traj, E_svd, 'LineWidth', 2, 'DisplayName', 'SVD Inverse');
xlabel('\phi [rad]');
ylabel('Error Norm');
legend;
title('Inversion Error for the 3-RRR Spherical Linkage');
grid on;

figure;
[counts,centers] = hist([E_inv E_K],25);
bar(centers,counts)
legend('Matlab Num. Inv.','K Inv.','SVD Num. Inv.');
xlabel('Error Norm');
ylabel('Frequency');
title('Error Histogram for the 3-RRR Spherical Linkage');
grid on
axis([0 2e-15 0 25])

median(E_K)/median(E_K)
median(E_inv)/median(E_K)
median(E_svd)/median(E_K)

function sols = Spatial3UPU_inverse_kinematics(geo, pos)
    % Extract geometry parameters
    r_base     = geo(1);
    r_platform = geo(2);

    % Platform center as row vector
    P = pos(:).';  % ensure 1×3

    % Define the three angular positions (0°, 120°, 240°)
    ang = [0; 2*pi/3; 4*pi/3];

    % Compute base joint positions Ai
    Ai = [ r_base*cos(ang), ...
           r_base*sin(ang), ...
           zeros(3,1) ];

    % Compute relative platform offsets Bi_rel
    Bi_rel = [ r_platform*cos(ang), ...
               r_platform*sin(ang), ...
               zeros(3,1) ];

    % Initialize outputs
    sols.d      = zeros(3,1);
    sols.pos.Ai = Ai;
    sols.pos.Bi = zeros(3,3);

    % Compute Bi positions and actuator lengths
    for i = 1:3
        Bi = P + Bi_rel(i,:);       % world-frame Bi
        sols.pos.Bi(i,:) = Bi;      % store Bi
        sols.d(i)        = norm(Bi - Ai(i,:));  % length Ai→Bi
    end
end
