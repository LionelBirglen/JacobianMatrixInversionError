% spherical3RRRInversionErrors.m
% Agile Eye inversion error analysis

%Returns:
% ans =
%      1
% ans =
%     1.0052
% ans =
%     7.4401

close all;clear; clc;

n=100;
ntype=2;

epsilon = 5*pi/180;

alpha1 = deg2rad(135);alpha2 = deg2rad(90);sing_position = deg2rad(-65.275); %in degrees


% Tilt of base and platform axes
alpha = pi - acos(sqrt(2/3));
beta = acos(sqrt(2/3));

% initialization of axis vectors
ui = zeros(n,3);
vi = zeros(n,3);
wi = zeros(n,3);

% input motion
phi_traj = linspace(sing_position, sing_position+epsilon, n)'; %in rad
eul = zeros(n,3);
eul(:,1) = phi_traj';

k = 1; % selected assembly mode

% Output
Omega = zeros(n,3);

E_inv = zeros(n,1);
E_K = zeros(n,1);
E_svd = zeros(n,1);

for i = 1:n
    %Inverse kinematics
    gamma = alpha1;
    delta = alpha2;
    
    % Input axes (fixed base)
    u = zeros(3,3);
    for j = 1:3
        az = (j-1)*2*pi/3;
        u(:,j) = [sin(alpha)*cos(az); sin(alpha)*sin(az); cos(alpha)];
    end
    u = u ./ vecnorm(u);
    
    % Output axes in moving platform frame (before rotation)
    v0 = zeros(3,3);
    for j = 1:3
        az = (j-1)*2*pi/3;
        v0(:,j) = [sin(beta)*cos(az); sin(beta)*sin(az); cos(beta)];
    end
    v0 = v0 ./ vecnorm(v0);
    
    % Apply platform orientation (ZYX Euler)
    phi = eul(i,1);
    theta = eul(i,2);
    psi = eul(i,3);
    Rz = [cos(phi), -sin(phi), 0; sin(phi), cos(phi), 0; 0 0 1];
    Ry = [cos(theta), 0, sin(theta); 0 1 0; -sin(theta), 0, cos(theta)];
    Rx = [1 0 0; 0 cos(psi) -sin(psi); 0 sin(psi) cos(psi)];
    R = Rz * Ry * Rx;
    v = R * v0;
    
    % Generate all 2^3=8 configs (±1 per leg)
    configs = dec2bin(0:7) - '0'; configs = configs * 2 - 1;
    
    pos = struct('u',{},'w',{},'v',{},'theta',{},'theta_deg',{},'delta',{},'delta_deg',{},'config',{});
    for sol_idx = 1:8
        w = zeros(3,3);
        for j = 1:3            
            a=u(:,j);
            alphab=gamma;
            b=v(:,j);
            betab=delta;
            % a, b: 3x1 unit vectors; alpha, beta: angles in radians
            cth = dot(a,b);
            sth2 = 1 - cth^2;
            if sth2 < 1e-12
                w1 = nan(3,1); w2 = nan(3,1); return
            end
            l1 = (cos(alphab) - cos(betab)*cth) / sth2;
            l2 = (cos(betab) - cos(alphab)*cth) / sth2;
            x = 1 - l1^2 - l2^2 - 2*l1*l2*cth;
            if x < 0
                w1 = nan(3,1); w2 = nan(3,1); return
            end
            l3 = sqrt(x)/sqrt(sth2);
            n = cross(a,b); n = n/norm(n);
            w1 = l1*a + l2*b + l3*n; w1 = w1/norm(w1);
            w2 = l1*a + l2*b - l3*n; w2 = w2/norm(w2);

            if configs(sol_idx,j) == +1
                wi = w1;
            else
                wi = w2;
            end
            w(:,j) = wi;
        end
        pos(sol_idx).u = u;
        pos(sol_idx).w = w;
        pos(sol_idx).v = v;
    end
    
    % End of Inverse Kinematics

    %Renaming variables
    u = pos(k).u;
    v = pos(k).v;
    w = pos(k).w;
    
    u1 = u(:,1);
    u2 = u(:,2);
    u3 = u(:,3);
    
    v1 = v(:,1);
    v2 = v(:,2);
    v3 = v(:,3);
    
    w1 = w(:,1);
    w2 = w(:,2);
    w3 = w(:,3);
    
    % ----- INV method -----
    A = [cross(w1,v1)';cross(w2,v2)';cross(w3,v3)'];
    B = [dot(cross(w1,u1),v1) 0 0; 0 dot(cross(w2,u2),v2) 0 ;0 0 dot(cross(w3,u3),v3)];
    
    B_inv = A * inv(A) * B;
    e_inv = B_inv - B;
    E_inv(i) = norm(e_inv,ntype);
    
    % ----- K method -----
    sA1=-u1;sB1=-w1;sC1=-v1;
    sA2=-u2;sB2=-w2;sC2=-v2;
    sA3=-u3;sB3=-w3;sC3=-v3;
    
    s1 = (cross(cross(sB2, sC2), cross(sB3, sC3)))./norm(cross(cross(sB2, sC2), cross(sB3, sC3)));
    s2 = (cross(cross(sB3, sC3), cross(sB1, sC1)))./norm(cross(cross(sB3, sC3), cross(sB1, sC1)));
    s3 = (cross(cross(sB1, sC1), cross(sB2, sC2)))./norm(cross(cross(sB1, sC1), cross(sB2, sC2)));
    
    A_K(:,1)=cross(sB1,sC1)'*sA1*s1./(cross(sB1,sC1)'*s1);
    A_K(:,2)=cross(sB2,sC2)'*sA2*s2./(cross(sB2,sC2)'*s2);
    A_K(:,3)=cross(sB3,sC3)'*sA3*s3./(cross(sB3,sC3)'*s3);
    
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
plot(phi_traj, E_inv, 'LineWidth', 2, 'DisplayName', 'Matlab Num. Inverse'); hold on;
plot(phi_traj, E_K, 'LineWidth', 2, 'DisplayName', 'K inv');
plot(phi_traj, E_svd, 'LineWidth', 2, 'DisplayName', 'SVD Inverse');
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

median(E_K)/median(E_K)
median(E_inv)/median(E_K)
median(E_svd)/median(E_K)

