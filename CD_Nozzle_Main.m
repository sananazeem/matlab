clear; clc; close all;

%% Gas properties
gamma = 1.4;
R = 287; % J/kg-K

%% Stagnation conditions
T0 = 300;       % K
P0 = 101325;    % Pa

%% Geometry (x and area)
x = linspace(0, 1, 100);

% Define key points for nozzle shape
x_data = [0 0.3 0.5 0.7 1];
A_data = [1.5 1.2 1.0 1.3 1.8]; % throat at x=0.5

% Interpolate area using Lagrange
A = zeros(size(x));
for i = 1:length(x)
    A(i) = lagrange_interp(x_data, A_data, x(i));
end

A_star = min(A); % throat area
Aratio = A ./ A_star;

%% Solve Mach number distribution
M = zeros(size(x));

for i = 1:length(x)
    if x(i) <= 0.5
        M(i) = mach_from_area(Aratio(i), gamma, 0); % subsonic
    else
        M(i) = mach_from_area(Aratio(i), gamma, 1); % supersonic
    end
end

%% Compute flow properties
T = T0 ./ (1 + (gamma-1)/2 .* M.^2);
P = P0 ./ (1 + (gamma-1)/2 .* M.^2).^(gamma/(gamma-1));
rho = P ./ (R*T);
V = M .* sqrt(gamma*R*T);

%% Plot results
figure;
subplot(2,2,1)
plot(x, M, 'LineWidth',2)
xlabel('x'); ylabel('Mach Number'); grid on; title('Mach Distribution')

subplot(2,2,2)
plot(x, P/1000, 'LineWidth',2)
xlabel('x'); ylabel('Pressure (kPa)'); grid on; title('Pressure')

subplot(2,2,3)
plot(x, T, 'LineWidth',2)
xlabel('x'); ylabel('Temperature (K)'); grid on; title('Temperature')

subplot(2,2,4)
plot(x, A, 'LineWidth',2)
xlabel('x'); ylabel('Area'); grid on; title('Nozzle Geometry')