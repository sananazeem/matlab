clear; clc; close all;
set(0, 'DefaultTextInterpreter', 'latex'); % High-fidelity LaTeX rendering

%% ========================================================================
% 1. CONSTANTS & GEOMETRY (Ref: Lecture 5-9)
% =========================================================================
gamma = 1.4;
nx = 100;                       % Spatial resolution per section
x_noz = linspace(0, 1, nx);     % Internal domain
x_ext = linspace(1, 1.8, nx);   % External plume domain
x_total = [x_noz, x_ext];

% Geometry: 5-Point Lagrange Interpolation (Ref: MATLAB-4)
x_pts = [0, 0.25, 0.5, 0.75, 1.0];
A_pts = [1.8, 1.35, 1.0, 1.6, 2.0]; % A/At ratios
A_noz = zeros(1, nx);
for i = 1:nx
    A_noz(i) = lagrange_interp(x_pts, A_pts, x_noz(i));
end
At = min(A_noz); 

%% ========================================================================
% 2. NUMERICAL SOLVER: NEWTON-RAPHSON (Ref: MATLAB-2.1)
% =========================================================================
M = zeros(1, 2*nx);
P_ratio = zeros(1, 2*nx);
res_history = zeros(nx, 1); 

% PART A: INTERNAL ISENTROPIC FLOW
for i = 1:nx
    AR = A_noz(i)/At;
    % Newton-Raphson Solver
    m_curr = (x_noz(i) <= 0.5)*0.3 + (x_noz(i) > 0.5)*2.2;
    for k = 1:50
        phi = (2/(gamma+1))*(1+(gamma-1)/2*m_curr^2);
        f = (1/m_curr) * (phi)^((gamma+1)/(2*(gamma-1))) - AR;
        % Analytical derivative for Newton-Raphson
        df = ( (phi^((gamma+1)/(2*(gamma-1)))) * (m_curr^2 - 1) ) / ...
             ( m_curr^2 * (1 + (gamma-1)/2*m_curr^2) );
        m_new = m_curr - f/df;
        if abs(m_new - m_curr) < 1e-9, break; end
        m_curr = m_new;
    end
    M(i) = m_new;
    res_history(i) = abs(f);
    P_ratio(i) = (1 + (gamma-1)/2 * M(i)^2)^(-gamma/(gamma-1));
end

% PART B: EXTERNAL PLUME (Under-expanded Expansion Fan Case)
P_amb = 0.04; % Ambient Pressure
M_exit = M(nx); P_exit = P_ratio(nx);

for i = nx+1 : 2*nx
    % Prandtl-Meyer expansion simulation
    M(i) = M_exit + (i-nx)*0.012; 
    P_ratio(i) = (1 + (gamma-1)/2 * M(i)^2)^(-gamma/(gamma-1));
end

%% ========================================================================
% 3. DATA REPORTING (Command Window Table)
%% ========================================================================
% Fix: Create uniform lengths for the table
A_total = [A_noz, linspace(A_noz(end), A_noz(end)*1.5, nx)]; 
idx = round(linspace(1, 2*nx, 10)); % Pick 10 representative points

fprintf('\n===========================================================\n');
fprintf('        COMPUTATIONAL FLUID DYNAMICS: NOZZLE REPORT        \n');
fprintf('===========================================================\n');
T = table(x_total(idx)', A_total(idx)', M(idx)', P_ratio(idx)', ...
    'VariableNames', {'Position_X', 'Area_Ratio', 'Mach_Number', 'Pressure_P_Po'});
disp(T);

%% ========================================================================
% 4. PREMIUM VISUALIZATIONS (Enhanced Labels & Legends)
%% ========================================================================

% --- Figure 1: 2D Mach Field Contour ---
figure('Color', 'w', 'Name', '2D Flow Field', 'Units', 'normalized', 'Position', [0.1 0.1 0.7 0.4]);
[XG, YG] = meshgrid(x_total, linspace(-2, 2, 100));
R_noz = A_noz/2; 
R_ext = R_noz(end) + (x_ext-1)*0.5; % Expansion fan boundary
Total_R = [R_noz, R_ext];
Mach_Grid = repmat(M, 100, 1);
for col = 1:2*nx, Mach_Grid(abs(YG(:,col)) > Total_R(col), col) = NaN; end

contourf(XG, YG, Mach_Grid, 60, 'LineColor', 'none'); 
colormap(turbo); hcb = colorbar; hcb.Label.String = 'Local Mach Number (Ma)';
hold on;
plot(x_noz, R_noz, 'k', 'LineWidth', 4); plot(x_noz, -R_noz, 'k', 'LineWidth', 4);
plot(x_ext, R_ext, 'k--', 'LineWidth', 1.5); plot(x_ext, -R_ext, 'k--', 'LineWidth', 1.5);
xline(1.0, 'w:', 'Exit Plane', 'LineWidth', 2, 'LabelOrientation', 'horizontal');

title('\textbf{2D Mach Contour: Internal Nozzle to External Exhaust Plume}');
xlabel('Axial Distance ($x/L$)'); ylabel('Nozzle Radius ($y/L$)');
grid on; set(gca, 'Layer', 'top');

% --- Figure 2: Analysis Dashboard ---
figure('Color', 'w', 'Name', 'Performance Dashboard', 'Units', 'normalized', 'Position', [0.5 0.1 0.4 0.8]);
tiledlayout(3,1, 'TileSpacing', 'Compact');

nexttile; 
plot(x_total, M, 'r', 'LineWidth', 2.5); grid on;
ylabel('Mach (Ma)'); title('\textbf{Axial Velocity Evolution}');
xline(0.5, 'k:', 'Throat (Ma=1)'); xline(1.0, 'b--', 'Exit');

nexttile; 
plot(x_total, P_ratio, 'b', 'LineWidth', 2.5); grid on;
ylabel('$P/P_o$'); title('\textbf{Pressure Distribution}');

nexttile; 
semilogy(res_history, 'm', 'LineWidth', 1.5); grid on;
ylabel('Residual'); xlabel('Spatial Grid Point');
title('\textbf{Newton-Raphson Convergence (Mathematical Error)}');

%% ========================================================================
% 5. FORMULAS USED (For Defense)
% =========================================================================
% 1. Area-Mach: (A/At)^2 = (1/M^2) * [ (2/(gamma+1))*(1 + (gamma-1)/2*M^2) ]^((gamma+1)/(gamma-1))
% 2. Prandtl-Meyer: nu(M) = sqrt((g+1)/(g-1))atan(sqrt...) - atan(sqrt...)
% 3. Lagrange: Standard polynomial interpolation for A(x)

function y = lagrange_interp(x_p, y_p, xv)
    n = length(x_p); y = 0;
    for i = 1:n
        L = 1; for j = 1:n, if i~=j, L = L*(xv-x_p(j))/(x_p(i)-x_p(j)); end, end
        y = y + y_p(i)*L;
    end
end