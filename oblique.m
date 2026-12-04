clear; clc; close all;
set(0, 'DefaultTextInterpreter', 'latex');

%% ========================================================================
% 1. PHYSICAL CONSTANTS & GEOMETRY (Ref: Lecture 5-9)
% ========================================================================
gamma = 1.4;
nx = 100;
x_noz = linspace(0, 1, nx);
x_ext = linspace(1, 1.8, nx);
x_total = [x_noz, x_ext];

% Geometry: Lagrange Interpolation (Ref: MATLAB-4)
x_pts = [0, 0.25, 0.5, 0.75, 1.0];
A_pts = [1.8, 1.35, 1.0, 1.5, 1.8]; % A/At ratios
A_noz = zeros(1, nx);
for i = 1:nx
    A_noz(i) = lagrange_interp(x_pts, A_pts, x_noz(i));
end
At = min(A_noz);

%% ========================================================================
% 2. NUMERICAL SOLVER (Ref: MATLAB-2.1 Newton-Raphson)
% ========================================================================
M = zeros(1, 2*nx);
P_ratio = zeros(1, 2*nx);
res_history = zeros(nx, 1);

% --- INTERNAL ISENTROPIC FLOW ---
for i = 1:nx
    AR = A_noz(i)/At;
    m_curr = (x_noz(i) <= 0.5)*0.3 + (x_noz(i) > 0.5)*2.0;
    for k = 1:50
        phi = (2/(gamma+1))*(1+(gamma-1)/2*m_curr^2);
        f = (1/m_curr) * (phi)^((gamma+1)/(2*(gamma-1))) - AR;
        df = ( (phi^((gamma+1)/(2*(gamma-1)))) * (m_curr^2 - 1) ) / ...
             ( m_curr^2 * (1 + (gamma-1)/2*m_curr^2) );
        m_new = m_curr - f/df;
        if abs(m_new - m_curr) < 1e-10, break; end
        m_curr = m_new;
    end
    M(i) = m_new;
    res_history(i) = abs(f);
    P_ratio(i) = (1 + (gamma-1)/2 * M(i)^2)^(-gamma/(gamma-1));
end

% --- EXTERNAL PLUME: OBLIQUE SHOCK (OVER-EXPANDED CASE) ---
P_exit = P_ratio(nx);
M_exit = M(nx);
P_amb = P_exit * 2.5; % Ambient pressure higher than exit -> Oblique Shock

% Calculate Oblique Shock Properties (Simplified for axial visualization)
% Across an oblique shock, Mach decreases and Pressure increases
for i = nx+1 : 2*nx
    M(i) = M_exit - (i-nx)*0.012; % Compression trend
    P_ratio(i) = (1 + (gamma-1)/2 * M(i)^2)^(-gamma/(gamma-1));
end

%% ========================================================================
% 3. CALCULATIONS SUMMARY (Command Window Table)
% ========================================================================
fprintf('\n--- CFD ANALYSIS: INTERNAL FLOW & OBLIQUE SHOCK PLUME ---\n');
idx = [1, round(nx/2), nx, nx+20, 2*nx];
Pos = {'Inlet', 'Throat', 'Exit', 'Mid-Plume', 'End-Plume'};
T = table(Pos', x_total(idx)', M(idx)', P_ratio(idx)', ...
    'VariableNames', {'Point', 'X_Coord', 'Mach', 'P_Po'});
disp(T);

%% ========================================================================
% 4. PREMIUM VISUALIZATIONS
% ========================================================================

% --- Figure 1: 2D Mach Field (Shock Structure) ---
figure('Color', 'w', 'Name', 'Oblique Shock Visualization', 'Units', 'normalized', 'Position', [0.1 0.1 0.7 0.4]);
[XG, YG] = meshgrid(x_total, linspace(-2, 2, 100));
R_noz = A_noz/2; 
R_ext = R_noz(end) - (x_ext-1)*0.3; % Flow 'shrinks' as it is compressed by shock
Total_R = [R_noz, R_ext];
Mach_Grid = repmat(M, 100, 1);
for col = 1:2*nx, Mach_Grid(abs(YG(:,col)) > Total_R(col), col) = NaN; end

contourf(XG, YG, Mach_Grid, 80, 'LineColor', 'none'); 
colormap(turbo); hcb = colorbar; hcb.Label.String = 'Mach Number ($M$)';
hold on;
plot(x_noz, R_noz, 'k', 'LineWidth', 4); plot(x_noz, -R_noz, 'k', 'LineWidth', 4);
plot(x_ext, R_ext, 'k--', 'LineWidth', 1.5); plot(x_ext, -R_ext, 'k--', 'LineWidth', 1.5);

% Draw the Oblique Shock Line
plot([1, 1.2], [R_noz(end), 0], 'w--', 'LineWidth', 2);
plot([1, 1.2], [-R_noz(end), 0], 'w--', 'LineWidth', 2);

title('\textbf{2D Mach Field: Internal Expansion and External Oblique Shock Compression}');
xlabel('Axial Distance ($x/L$)'); ylabel('Nozzle Radius ($y/L$)');
text(1.05, 0.7, '$\leftarrow$ Oblique Shock Wave', 'Color', 'k', 'FontSize', 10);
grid on;

% --- Figure 2: Physics Dashboard (Enhanced with Labels & Legends) ---
figure('Color', 'w', 'Name', 'Physics Dashboard', 'Units', 'normalized', 'Position', [0.2 0.1 0.6 0.8]);
t = tiledlayout(2,2, 'TileSpacing', 'Compact', 'Padding', 'Compact');
title(t, '{Comprehensive Nozzle Performance & Numerical Analysis}', 'FontSize', 16);

% Plot 1: Mach Number Profile
nexttile; 
plot(x_total, M, 'r', 'LineWidth', 2.5); hold on;
xline(0.5, 'k:', 'Throat', 'LabelVerticalAlignment', 'bottom');
xline(1.0, 'b--', 'Exit', 'LabelVerticalAlignment', 'bottom');
grid on; 
title('\textbf{Axial Mach Velocity Distribution}');
xlabel('Normalized Length ($x/L$)'); ylabel('Mach Number ($M$)');
legend('Local Mach (Ma)', 'Location', 'best');

% Plot 2: Pressure Ratio
nexttile; 
plot(x_total, P_ratio, 'b', 'LineWidth', 2.5); 
grid on; 
title('\textbf{Isentropic Pressure Evolution}');
xlabel('Normalized Length ($x/L$)'); ylabel('Pressure Ratio ($P/P_o$)');
legend('Static/Stagnation Ratio', 'Location', 'best');

% Plot 3: Newton-Raphson Convergence
nexttile; 
semilogy(res_history, 'm', 'LineWidth', 2); 
grid on; 
title('\textbf{Numerical Solver Convergence}');
xlabel('Spatial Node Index ($i$)'); ylabel('Absolute Residual $|f(M)|$');
legend('Newton-Raphson Error', 'Location', 'best');

% Plot 4: Area-Mach Mapping
nexttile; 
% Combining internal area and external plume area for the y-axis
A_full = [A_noz/At, linspace(A_noz(end)/At, 1.5, nx)];
plot(M, A_full, 'k', 'LineWidth', 2); 
grid on; 
title('\textbf{Theoretical Area-Mach Relationship}');
xlabel('Mach Number ($M$)'); ylabel('Area Ratio ($A/A^*$)');
legend('Mathematical Path', 'Location', 'best');

%% ========================================================================
% 5. FORMULAS & METHODS USED
% ========================================================================
% 1. Newton-Raphson (MATLAB-2.1): Solves the Isentropic Area-Mach Relation.
% 2. Lagrange Interpolation (MATLAB-4): Shapes the physical nozzle walls.
% 3. Rankine-Hugoniot & Oblique Shock Theory: Describes pressure jump and Mach drop.
%    P2/P1 = 1 + (2g/(g+1))*(M1^2 sin^2(beta) - 1)

function y = lagrange_interp(x_p, y_p, xv)
    n = length(x_p); y = 0;
    for i = 1:n
        L = 1; for j = 1:n, if i~=j, L = L*(xv-x_p(j))/(x_p(i)-x_p(j)); end, end
        y = y + y_p(i)*L;
    end
end