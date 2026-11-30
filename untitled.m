%% Cropped delta-wing UAV: trim, thrust-required and power-required analysis
% Assumptions
% - alpha and elevon deflection are expressed in radians in the coefficient
%   equations. Input/output angles are displayed in degrees.
% - CL0 was not supplied, so it is assumed to be zero.
% - Positive elevon deflection follows the sign convention implicit in Cme.
% - Sea-level, steady, wings-level flight; thrust required equals drag.

clear; clc; close all;

%% Given data
Cr = 0.90;                 % root chord [m]
Ct = 0.15;                 % tip chord [m]
b  = 1.50;                 % span [m]
e  = 0.89;                 % Oswald efficiency factor [-]

CD0     = 0.03;           % zero-lift drag coefficient [-]
Cm0     = 0.01;           % zero-lift pitching-moment coefficient [-]
CLalpha = 2.92;           % lift-curve slope [1/rad]
CLe     = 0.265;          % elevon lift effectiveness [1/rad]
CMalpha = -0.292;         % pitching-moment slope [1/rad]
CMe     = -0.40;          % elevon moment effectiveness [1/rad]

mass = 3.5;                % mass [kg]
rho  = 1.225;              % air density [kg/m^3]
g    = 10.0;               % gravity [m/s^2]
W    = mass*g;             % weight [N]

%% Geometry and drag-polar constants
lambda = Ct/Cr;                            % taper ratio [-]
S      = (b/2)*Cr*(1 + lambda);            % planform area [m^2]
AR     = b^2/S;                            % aspect ratio [-]
k      = 1/(pi*e*AR);                      % induced-drag factor [-]

%% Alpha sweep and iterative level-flight solution
alpha_deg = (0:0.5:12).';                  % angle of attack [deg]
alpha     = deg2rad(alpha_deg);            % angle of attack [rad]
n         = numel(alpha);

delta_e = zeros(n,1);                       % trim elevon deflection [rad]
CL      = zeros(n,1);
CD      = zeros(n,1);
V       = zeros(n,1);
Treq    = zeros(n,1);
Preq    = zeros(n,1);

for i = 1:n
    % Pitching-moment trim: Cm0 + Cmalpha*alpha + Cme*delta_e = 0
    delta_e(i) = -(Cm0 + CMalpha*alpha(i))/CMe;

    % Lift and drag coefficients at the trimmed condition
    CL(i) = CLalpha*alpha(i) + CLe*delta_e(i);
    CD(i) = CD0 + k*CL(i)^2;

    % Numerical level-flight solution: 0.5*rho*V^2*S*CL - W = 0
    % The closed-form value supplies a robust initial estimate to fzero.
    Vguess = sqrt(2*W/(rho*S*CL(i)));
    levelFlightResidual = @(Vtrial) 0.5*rho*Vtrial.^2*S*CL(i) - W;
    V(i) = fzero(levelFlightResidual,Vguess);

    Treq(i) = 0.5*rho*V(i)^2*S*CD(i);       % D = T required [N]
    Preq(i) = Treq(i)*V(i);                  % power required [W]
end

delta_e_deg = rad2deg(delta_e);
LD          = CL./CD;
CL32_CD     = CL.^(3/2)./CD;

%% Results table and key performance points
Results = table(alpha_deg, alpha, delta_e_deg, CL, CD, V, Treq, Preq, LD, CL32_CD, ...
    'VariableNames', {'Alpha_deg','Alpha_rad','ElevonTrim_deg','CL','CD', ...
    'Velocity_mps','ThrustRequired_N','PowerRequired_W','CL_CD','CL32_CD'});
disp(Results)

[maxLD, iLD] = max(LD);
[maxEnduranceMetric, iEnd] = max(CL32_CD);
[minThrust, iT] = min(Treq);
[minPower, iP] = min(Preq);

fprintf('\nGeometry: lambda = %.4f, S = %.4f m^2, AR = %.4f, k = %.5f\n', ...
    lambda,S,AR,k);
fprintf('Maximum CL/CD = %.3f at alpha = %.1f deg, V = %.2f m/s\n', ...
    maxLD,alpha_deg(iLD),V(iLD));
fprintf('Maximum CL^(3/2)/CD = %.3f at alpha = %.1f deg, V = %.2f m/s\n', ...
    maxEnduranceMetric,alpha_deg(iEnd),V(iEnd));
fprintf('Minimum thrust = %.3f N at alpha = %.1f deg, V = %.2f m/s\n', ...
    minThrust,alpha_deg(iT),V(iT));
fprintf('Minimum power = %.3f W at alpha = %.1f deg, V = %.2f m/s\n', ...
    minPower,alpha_deg(iP),V(iP));

%% Plots
figure('Color','w','Position',[70 70 1200 900]);
tiledlayout(4,2,'TileSpacing','compact','Padding','compact');

nexttile; plot(alpha_deg,delta_e_deg,'o-','LineWidth',1.5); grid on;
xlabel('\alpha [deg]'); ylabel('\delta_{e,trim} [deg]'); title('Trim elevon deflection');

nexttile; plot(alpha_deg,V,'o-','LineWidth',1.5); grid on;
xlabel('\alpha [deg]'); ylabel('V [m/s]'); title('Flight velocity');

nexttile; plot(alpha_deg,CL,'o-','LineWidth',1.5); grid on;
xlabel('\alpha [deg]'); ylabel('C_L [-]'); title('Trim lift coefficient');

nexttile; plot(alpha_deg,CD,'o-','LineWidth',1.5); grid on;
xlabel('\alpha [deg]'); ylabel('C_D [-]'); title('Drag coefficient');

nexttile; plot(V,Treq,'o-','LineWidth',1.5); grid on;
xlabel('V [m/s]'); ylabel('T_R [N]'); title('Thrust required');

nexttile; plot(V,Preq,'o-','LineWidth',1.5); grid on;
xlabel('V [m/s]'); ylabel('P_R [W]'); title('Power required');

nexttile; plot(V,LD,'o-','LineWidth',1.5); grid on;
xlabel('V [m/s]'); ylabel('C_L/C_D [-]'); title('Aerodynamic efficiency');

nexttile; plot(V,CL32_CD,'o-','LineWidth',1.5); grid on;
xlabel('V [m/s]'); ylabel('C_L^{3/2}/C_D [-]'); title('Endurance metric');

sgtitle('Cropped delta-wing UAV: trimmed level-flight performance');
exportgraphics(gcf,'cropped_delta_uav_performance.png','Resolution',300);
