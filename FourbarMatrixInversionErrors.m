% FourbarMatrixInversionErrors.m
% MATLAB version converted from Julia

% Returns:
% 1
% 4
% 258.9172

clear; clc; close all

Lambda = [0 1 0;
          0 0 1;
          1 0 0];
E = [0 -1; 1 0];
x = [1; 0];
y = [0; 1];

xiA = [1; 0; 0];

% Function handle for zeta (ζ)
zeta = @(r,s) [s; s' * E * r];

Pi = 3.14159265358979;

a = 1;
b = 2;
c = 1.5;
d = 2.5;

epsilon = 5 * Pi / 180;
N = 100;

thetaA = linspace(Pi - epsilon, Pi + epsilon, N);

Ab = 2*b*(a*cos(thetaA) - d);
Bb = 2*b*a*sin(thetaA);
Cb = c^2 - a^2 - b^2 - d^2 + 2*a*d*cos(thetaA);
thetaB = atan2(Bb, Ab) - acos(Cb ./ sqrt(Ab.^2 + Bb.^2));

ptA = zeros(N,2);
ptB = ptA + a * [cos(thetaA') sin(thetaA')]; % N x 2
ptD = [d*ones(N,1) zeros(N,1)];
ptC = ptB + b * [cos(thetaB') sin(thetaB')];

E_inv = zeros(N,1);
E_svd = zeros(N,1);
E_K = zeros(N,1);

for i = 1:N
    z1 = zeta(ptD(i,:)' - ptA(i,:)', x);
    z2 = zeta(ptD(i,:)' - ptA(i,:)', y);
    rBC = (ptC(i,:)' - ptB(i,:)');
    sBC = rBC / norm(rBC);
    z3 = zeta(ptB(i,:)' - ptA(i,:)', sBC);
    
    A = [z1 z2 z3]' * Lambda;
    B = [0; 0; z3' * Lambda * xiA];
    
    K = cross(z1, z2) * z3' / (cross(z1, z2)' * z3);

    % inv solution
    B_inv = A * inv(A) * B;
    e_inv = B_inv - B;
    E_inv(i) = norm(e_inv(2:3));
    
    % svd solution
    [U, S, V] = svd(A);
    C = (U' * B) ./ diag(S);
    B_svd = A * (V * C);
    e_svd = B_svd - B;
    E_svd(i) = norm(e_svd(2:3));
    
    % K solution
    e_K = A * (Lambda' * K * Lambda * xiA) - B;
    E_K(i) = norm(e_K(2:3));
end

figure;
plot(thetaA, E_inv, 'LineWidth', 2, 'DisplayName', 'E\_inv'); hold on;
plot(thetaA, E_svd, 'LineWidth', 2, 'DisplayName', 'E\_svd');
plot(thetaA, E_K, 'LineWidth', 2, 'DisplayName', 'E\_K');
xlabel('\theta_A [rad]');
ylabel('Error Norm');
legend;
title('Matrix Inversion Error Metrics for Four-Bar Linkage');
grid on;

figure;
[counts,centers] = hist([E_K E_inv E_svd],100);
bar(centers,counts)
legend('K Inv.','Matlab Num. Inv.','SVD Num. Inv.');
xlabel('Error Norm');
ylabel('Frequency');
axis([0 0.2e-15 0 80])
grid on


disp(median(E_K)/median(E_K))
disp(median(E_inv)/median(E_K))
disp(median(E_svd)/median(E_K))