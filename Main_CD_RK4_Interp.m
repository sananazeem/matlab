clear; clc; close all;

%% ========================================================================
% 1. PHYSICAL CONSTANTS & FLOW PROPERTIES (Ref: Lecture 5 & 6)
% =========================================================================
gamma = 1.4;
R = 287;            % [J/kg.K]
To = 300;           % Stagnation Temperature [K]
Po = 101325;        % Stagnation Pressure [Pa]
rho_o = Po/(R*To);  % Stagnation Density [kg/m^3]

%% ========================================================================
% 2. GEOMETRY DEFINITION (Ref: MATLAB-4 Lagrange Interpolation)
% =========================================================================
nx = 50; 
x = linspace(0, 1, nx);
% Control points for Lagrange: [Inlet, Intermediate, Throat, Intermediate, Exit]
x_pts = [0, 0.25, 0.5, 0.75, 1.0];
A_pts = [1.8, 1.35, 1.0, 1.55, 2.0]; % Area ratios (A/At)
A = zeros(1, nx);
for i = 1:nx
    A(i) = lagrange_interp(x_pts, A_pts, x(i));
end
At = min(A); % Area at the throat

%% ========================================================================
% 3. NEWTON-RAPHSON SOLVER (Ref: MATLAB-2.1 Root Finding)
% =========================================================================
M = zeros(1, nx);
tol = 1e-9;
max_iter = 100;

fprintf('--- COMMENCING ISENTROPIC CALCULATIONS ---\n');
fprintf('%-10s | %-10s | %-10s | %-10s\n', 'Position', 'Area Ratio', 'Mach Num', 'Newton Iter');
fprintf('-----------------------------------------------------------\n');

for i = 1:nx
    AR = A(i)/At; % Target Area Ratio
    % Guess M: Subsonic (M < 1) for converging, Supersonic (M > 1) for diverging
    if x(i) <= 0.5; m_guess = 0.2; else; m_guess = 2.5; end
    
    % Newton-Raphson Iteration
    for k = 1:max_iter
        % Function: f(M) = (1/M) * [ (2/(gamma+1))*(1 + ((gamma-1)/2)*M^2) ]^((gamma+1)/(2*(gamma-1))) - AR
        phi = 1 + (gamma-1)/2 * m_guess^2;
        const = 2/(gamma+1);
        f = (1/m_guess) * (const * phi)^((gamma+1)/(2*(gamma-1))) - AR;
        
        % Numerical Derivative (Central Difference) for stability
        h = 1e-6;
        f_plus = (1/(m_guess+h)) * (const * (1 + (gamma-1)/2 * (m_guess+h)^2))^((gamma+1)/(2*(gamma-1))) - AR;
        df = (f_plus - f)/h;
        
        m_new = m_guess - f/df;
        if abs(m_new - m_guess) < tol
            M(i) = m_new;
            break;
        end
        m_guess = m_new;
    end
    
    % Print periodic updates to Command Window
    if mod(i, 10) == 1 || i == nx
        fprintf('%-10.2f | %-10.4f | %-10.4f | %-10d\n', x(i), AR, M(i), k);
    end
end

%% ========================================================================
% 4. CALCULATING THERMODYNAMICS (Ref: Lecture 7)
% =========================================================================
T_ratio   = (1 + (gamma-1)/2 .* M.^2).^(-1);
P_ratio   = T_ratio.^(gamma/(gamma-1));
rho_ratio = T_ratio.^(1/(gamma-1));
T_actual  = To .* T_ratio;
P_actual  = Po .* P_ratio;
V_actual  = M .* sqrt(gamma * R .* T_actual);
mdot      = (Po / sqrt(To)) * sqrt(gamma/R) * At * M .* (1 + (gamma-1)/2 * M.^2).^(-(gamma+1)/(2*(gamma-1)));

%% ========================================================================
% 5. COMMAND WINDOW DATA OUTPUT (The "Calculations" Output)
%% ========================================================================
fprintf('\n--- FINAL FLOW CHARACTERISTICS ---\n');
headers = {'Section', 'Mach', 'P/Po', 'T/To', 'P (kPa)', 'T (K)', 'Vel (m/s)'};
data = {'Inlet',  M(1),   P_ratio(1),   T_ratio(1),   P_actual(1)/1000,   T_actual(1),   V_actual(1);
        'Throat', M(nx/2), P_ratio(nx/2), T_ratio(nx/2), P_actual(nx/2)/1000, T_actual(nx/2), V_actual(nx/2);
        'Exit',   M(end),  P_ratio(end),  T_ratio(end),  P_actual(end)/1000,  T_actual(end),  V_actual(end)};
disp(cell2table(data, 'VariableNames', headers));

%% ========================================================================
% 6. ENHANCED PLOTTING
% =========================================================================

% --- FIGURE 1: 2D FLOW DASHBOARD ---
figure('Color', 'w', 'Name', 'Isentropic Nozzle Performance');
tiledlayout(2,2, 'TileSpacing', 'Loose');

% Plot 1: Geometry and Mach
nexttile;
yyaxis left; plot(x, A, 'k', 'LineWidth', 2.5); ylabel('Area Ratio A/A^*');
yyaxis right; plot(x, M, 'r', 'LineWidth', 2.5); ylabel('Mach Number (M)');
grid on; title('\bf Nozzle Profile & Mach Distribution');
xlabel('Normalized Distance (x)'); legend('Area Profile', 'Mach Number', 'Location', 'northwest');

% Plot 2: Pressure and Temperature
nexttile;
plot(x, P_ratio, 'b', 'LineWidth', 2); hold on;
plot(x, T_ratio, 'm--', 'LineWidth', 2);
grid on; title('\bf Isentropic Pressure & Temperature Ratios');
xlabel('Normalized Distance (x)'); ylabel('Ratio Value');
legend('P/P_0', 'T/T_0', 'Location', 'southwest');

% Plot 3: 2D Vector/Contour View
nexttile;
[XG, YG] = meshgrid(x, linspace(-1, 1, 40));
Radius = A/2;
Mach_Grid = repmat(M, 40, 1);
% Mask area outside nozzle walls
for col = 1:nx
    Mach_Grid(abs(YG(:,col)) > Radius(col), col) = NaN;
end
contourf(XG, YG, Mach_Grid, 30, 'LineColor', 'none'); 
colormap(jet); colorbar; hold on;
plot(x, Radius, 'k', 'LineWidth', 3); plot(x, -Radius, 'k', 'LineWidth', 3);
title('\bf 2D Projected Mach Field'); xlabel('x'); ylabel('Nozzle Radius');

% Plot 4: Mass Flow Verification
nexttile;
plot(x, mdot, 'g', 'LineWidth', 2);
title('\bf Mass Flow Consistency Verification');
xlabel('Normalized Distance (x)'); ylabel('Mass Flow (kg/s)');
grid on; ylim([min(mdot)*0.9, max(mdot)*1.1]);

% --- FIGURE 2: 3D ENHANCED VIEW ---
figure('Color', 'w', 'Name', '3D Mach Surface');
surf(XG, YG, Mach_Grid, 'EdgeColor', 'none');
shading interp; colormap(jet); colorbar;
view(35, 35); xlabel('x (Nozzle Length)'); ylabel('y (Nozzle Width)'); zlabel('Mach Number');
title('\bf 3D Spatiotemporal Distribution of Mach Number');

%% ========================================================================
% 7. HELPER FUNCTIONS
% =========================================================================
function y = lagrange_interp(x_pts, y_pts, x_val)
    n = length(x_pts); y = 0;
    for i = 1:n
        L = 1;
        for j = 1:n
            if i ~= j
                L = L * (x_val - x_pts(j)) / (x_pts(i) - x_pts(j));
            end
        end
        y = y + y_pts(i) * L;
    end
end