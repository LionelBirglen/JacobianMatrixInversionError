% SphericalFourbarInversionErrors.m
% MATLAB version converted 

% Returns:
% 1
% 2.2407
% 40.6685

n = 100; % number of samples

% spheres radii
a1 = 3;
a2 = 3;
a3 = 3;
a4 = 3;

Pi = 3.14159265359;
epsilon = 5*Pi/180;

% arc lengths
alpha1 = Pi/4;
alpha2 = Pi/2;
alpha3 = 3*Pi/8;
alpha4 = 5*Pi/8;

% initialization of points (four bar ABCD)
ptO = zeros(n,3); % origin
ptA = [a1*ones(n,1), zeros(n,2)];
ptB = zeros(n,3);
ptC = zeros(n,3);
ptD = zeros(n,3);

% sinusoidal input motion
theta1 = linspace(Pi-epsilon, Pi+epsilon, n)';

k = 1; % assembly mode

% angle between AB and BC
A = (cos(alpha1)*sin(alpha2)*sin(alpha4)*cos(theta1) - sin(alpha1)*sin(alpha2)*cos(alpha4));
B = -sin(alpha2)*sin(alpha4)*sin(theta1);
C = (cos(alpha3) - cos(alpha1)*cos(alpha2)*cos(alpha4)) - sin(alpha1)*cos(alpha2)*sin(alpha4)*cos(theta1);
theta2 = atan2(B, A) + k*acos(C ./ sqrt(A.^2 + B.^2));

% angle between BC and CD
A2 = (sin(alpha1)*sin(alpha3)*cos(alpha4)*cos(theta1) - cos(alpha1)*sin(alpha3)*sin(alpha4));
B2 = sin(alpha1)*sin(alpha3)*sin(theta1);
C2 = (cos(alpha2) - cos(alpha1)*cos(alpha3)*cos(alpha4)) - sin(alpha1)*cos(alpha3)*sin(alpha4)*cos(theta1);
theta3 = atan2(B2, A2) - k*acos(C2 ./ sqrt(A2.^2 + B2.^2));

theta4 = zeros(n,1); % angle between sOA and sOD

% Homogeneous transforms (rotation around z, zx convention)
H_alpha1 = [cos(alpha1), -sin(alpha1), 0, 0;
            sin(alpha1),  cos(alpha1), 0, 0;
            0,            0,           1, 0;
            0,            0,           0, 1];
H_alpha2 = [cos(alpha2), -sin(alpha2), 0, 0;
            sin(alpha2),  cos(alpha2), 0, 0;
            0,            0,           1, 0;
            0,            0,           0, 1];
H_alpha3 = [cos(alpha3), -sin(alpha3), 0, 0;
            sin(alpha3),  cos(alpha3), 0, 0;
            0,            0,           1, 0;
            0,            0,           0, 1];
H_alpha4 = [cos(alpha4), -sin(alpha4), 0, 0;
            sin(alpha4),  cos(alpha4), 0, 0;
            0,            0,           1, 0;
            0,            0,           0, 1];

% Output
OmegaCD = zeros(n,3);
OmegaCD_inv = zeros(n,3);
OmegaCD_K = zeros(n,3);

E_inv = zeros(n,1);
E_K = zeros(n,1);
E_svd = zeros(n,1);

for i = 1:n
    % Rotation between bodies (x axis)
    H_theta1 = [1, 0, 0, 0;
                0, cos(theta1(i)), -sin(theta1(i)), 0;
                0, sin(theta1(i)),  cos(theta1(i)), 0;
                0, 0, 0, 1];
    H_theta2 = [1, 0, 0, 0;
                0, cos(theta2(i)), -sin(theta2(i)), 0;
                0, sin(theta2(i)),  cos(theta2(i)), 0;
                0, 0, 0, 1];
    H_theta3 = [1, 0, 0, 0;
                0, cos(theta3(i)), -sin(theta3(i)), 0;
                0, sin(theta3(i)),  cos(theta3(i)), 0;
                0, 0, 0, 1];
    H_theta4 = [1, 0, 0, 0;
                0, cos(theta4(i)), -sin(theta4(i)), 0;
                0, sin(theta4(i)),  cos(theta4(i)), 0;
                0, 0, 0, 1];

    % Points (compute, then extract first 3 elements)
    tmpB = H_theta1 * H_alpha1 * [a1;0;0;1];
    ptB(i,:) = tmpB(1:3)';
    tmpC = H_theta1 * H_alpha1 * H_theta2 * H_alpha2 * [a2;0;0;1];
    ptC(i,:) = tmpC(1:3)';
    tmpD = H_theta4 * H_alpha4 * [a4;0;0;1];
    ptD(i,:) = tmpD(1:3)';

    % Normalized vectors from O to X (always as row, convert to col as needed)
    sA = normalize(ptA(i,:) - ptO(i,:));
    sB = normalize(ptB(i,:) - ptO(i,:));
    sC = normalize(ptC(i,:) - ptO(i,:));
    sD = normalize(ptD(i,:) - ptO(i,:));

    % For velocity/kinematic computation, set θ1p = 1 (unit velocity)
    theta1p = 1;

    % ----- K method -----
    crossBC = cross(sB, sC)';  % 3x1 column
    sA_col = sA';              % 3x1 column
    sD_col = sD';              % 3x1 column

    num = (crossBC' * sA_col) * sD_col * theta1p; % 3x1 column
    den = crossBC' * sD_col;                      % scalar
    OmegaCD_K(i,:) = (num / den)';                % store as row vector

    % ----- INV method -----
    A_mat = [cross(sD, sB); cross(sC, sD); cross(sB, sC)];    % 3x3
    B_vec = [0; 0; cross(sB, sC) * sA'];                      % 3x1
    OmegaCD_inv(i,:) = (A_mat \ B_vec)';                      % store as row

    B_inv = A_mat * (A_mat \ B_vec);
    e_inv = B_inv - B_vec;
    E_inv(i) = norm(e_inv);

    crossBC = cross(sB, sC);                  % 1x3
    dot_BC_A = crossBC * sA';                 % scalar
    dot_BC_D = crossBC * sD';                 % scalar
    vec = (dot_BC_A * theta1p / dot_BC_D) * sD';   % 3x1
    e_K = A_mat * vec - B_vec;                % 3x1

    E_K(i) = norm(e_K);

    % ----- SVD method -----
    [U,S,V] = svd(A_mat);
    S_diag = diag(S);
    C = (U' * B_vec) ./ S_diag;
    B_svd = A_mat * (V * C);
    e_svd = B_svd - B_vec;
    E_svd(i) = norm(e_svd);
end

figure;
plot(theta1, E_inv, 'LineWidth',2, 'DisplayName','E\_inv'); hold on;
plot(theta1, E_svd, 'LineWidth',2, 'DisplayName','E\_svd');
plot(theta1, E_K, 'LineWidth',2, 'DisplayName','E\_K');
xlabel('\theta_1 [rad]');
ylabel('Error Norm');
legend('show');
title('Spherical Fourbar Matrix Inversion Error Metrics');
grid on;

figure;
[counts,centers] = hist([E_K E_inv E_svd],100);
bar(centers,counts)
legend('K Inv.','Matlab Num. Inv.','SVD Num. Inv.');
xlabel('Error Norm');
ylabel('Frequency');
axis([0 0.2e-15 0 80])
grid on

median(E_K)/median(E_K)
median(E_inv)/median(E_K)
median(E_svd)/median(E_K)

% --- Helper function: normalization (row vector) ---
function v = normalize(vec)
    nrm = norm(vec);
    if nrm == 0
        v = vec;
    else
        v = vec / nrm;
    end
end
