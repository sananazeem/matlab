clear; clc; close all;

%% ========================================================================
% 1. PHYSICAL CONFIGURATION (Ref: Lecture 5-8)
% =========================================================================
set(0, 'DefaultTextInterpreter', 'latex'); % Set LaTeX for all plots
gamma = 1.4;
nx = 150; % High resolution
x = linspace(0, 1, nx);

% Geometry: 5-Point Lagrange Interpolation (Ref: MATLAB-4)
x_pts = [0, 0.25, 0.5, 0.75, 1.0];
A_pts = [1.8, 1.35, 1.0, 1.6, 2.2]; % Premium expansion ratio
A = zeros(1, nx);
for i = 1:nx
    A(i) = lagrange_interp(x_pts, A_pts, x(i));
end
At = min(A); 

%% ========================================================================
% 2. DUAL-SOLVER: ISENTROPIC VS. NORMAL SHOCK (Ref: MATLAB-2.1)
% =========================================================================
M_shk = zeros(1, nx); P_shk = zeros(1, nx);
shock_loc = 0.65; % Precise shock position for best visual effect

for i = 1:nx
    AR = A(i)/At;
    f = @(m) (1/m)*((2/(gamma+1))*(1+(gamma-1)/2*m^2))^((gamma+1)/(2*(gamma-1))) - AR;
    
    if x(i) < shock_loc
        % Pre-shock: Standard Isentropic
        if x(i) <= 0.5; M_shk(i) = fzero(f, [0.01, 1]);
        else; M_shk(i) = fzero(f, [1.001, 7]); end
        P_shk(i) = (1 + (gamma-1)/2 * M_shk(i)^2)^(-gamma/(gamma-1));
        
    elseif abs(x(i) - shock_loc) < 0.001
        % AT SHOCK: Rankine-Hugoniot Discontinuity
        M1 = fzero(f, [1.001, 7]);
        M_shk(i) = sqrt((1 + 0.5*(gamma-1)*M1^2) / (gamma*M1^2 - 0.5*(gamma-1)));
        P1 = (1 + (gamma-1)/2 * M1^2)^(-gamma/(gamma-1));
        P2_P1 = 1 + (2*gamma/(gamma+1))*(M1^2 - 1);
        P_shk(i) = P1 * P2_P1;
        
    else
        % Post-shock: Subsonic Diffusion
        M_up = fzero(f, [1.001, 7]);
        M_down = sqrt((1 + 0.5*(gamma-1)*M_up^2) / (gamma*M_up^2 - 0.5*(gamma-1)));
        f_temp = @(m) (1/m)*((2/(gamma+1))*(1+(gamma-1)/2*m^2))^((gamma+1)/(2*(gamma-1)));
        At_eff = A(find(x >= shock_loc, 1)) / f_temp(M_down);
        
        AR_new = A(i)/At_eff;
        M_shk(i) = fzero(@(m) (1/m)*((2/(gamma+1))*(1+(gamma-1)/2*m^2))^((gamma+1)/(2*(gamma-1))) - AR_new, [0.01, 0.999]);
        
        % Pressure Calculation post-shock (relative to original Po)
        Pt2_Pt1 = (( (gamma+1)*M_up^2 / ((gamma-1)*M_up^2 + 2) )^(gamma/(gamma-1))) * ...
                  (( (gamma+1) / (2*gamma*M_up^2 - (gamma-1)) )^(1/(gamma-1)));
        P_shk(i) = Pt2_Pt1 * (1 + (gamma-1)/2 * M_shk(i)^2)^(-gamma/(gamma-1));
    end
end

%% ========================================================================
% 3. COMMAND WINDOW: PROFESSIONAL DATA REPORT
% =========================================================================
fprintf('\n===========================================================\n');
fprintf('        ANALYSIS: SHOCK-WAVE INTERACTION        \n');
fprintf('===========================================================\n');
headers = {'Location', 'X-Coord', 'Area', 'Mach', 'P/Po'};
row1 = {'Inlet', x(1), A(1), M_shk(1), P_shk(1)};
row2 = {'Throat', x(nx/2), A(nx/2), M_shk(nx/2), P_shk(nx/2)};
row3 = {'Pre-Shock', shock_loc, A(find(x>=shock_loc,1)), M_shk(find(x>=shock_loc,1)-1), P_shk(find(x>=shock_loc,1)-1)};
row4 = {'Post-Shock', shock_loc, A(find(x>=shock_loc,1)), M_shk(find(x>=shock_loc,1)), P_shk(find(x>=shock_loc,1))};
row5 = {'Exit', x(nx), A(nx), M_shk(nx), P_shk(nx)};
T = cell2table([row1; row2; row3; row4; row5], 'VariableNames', headers);
disp(T);

%% ========================================================================
% 4. PREMIUM VISUALIZATIONS
% =========================================================================

% --- FIGURE 1: 2D PROJECTED AREA CONTOUR ---
figure('Color', 'w', 'Name', '2D Flow Field Analysis', 'Units', 'normalized', 'Position', [0.1 0.1 0.6 0.4]);
[XG, YG] = meshgrid(x, linspace(-2, 2, 200));
Area_Boundary = A/2;
Mach_Data = repmat(M_shk, 200, 1);
Mach_Data(abs(YG) > Area_Boundary) = NaN; % Masking

contourf(XG, YG, Mach_Data, 100, 'LineColor', 'none'); 
colormap(turbo); shading interp; hold on;
plot(x, Area_Boundary, 'k', 'LineWidth', 4); plot(x, -Area_Boundary, 'k', 'LineWidth', 4);
cb = colorbar; cb.Label.String = 'Local Mach Number (Ma)'; cb.TickLabelInterpreter = 'latex';

% Labels & Aesthetics
xlabel('Normalized Nozzle Length ($x/L$)', 'FontSize', 12);
ylabel('Nozzle Area Envelope ($A/A^*$)', 'FontSize', 12);
title('\textbf{2D Mach Field: Internal Nozzle Shock Distribution}', 'FontSize', 14);
line([shock_loc shock_loc], [-Area_Boundary(find(x>=shock_loc,1)) Area_Boundary(find(x>=shock_loc,1))], ...
    'Color', 'w', 'LineStyle', '--', 'LineWidth', 2.5);
text(shock_loc, 1.2, '$\leftarrow$ Normal Shock', 'Color', 'k', 'FontSize', 11, 'FontWeight', 'bold');
grid on; axis tight;

% --- FIGURE 2: 3D SPATIAL RECOVERY ---
figure('Color', 'w', 'Name', '3D Mach Surface');
surf(XG, YG, Mach_Data, 'EdgeColor', 'none');
shading interp; colormap(turbo); lighting gouraud; camlight;
view(35, 40); zlabel('Mach Number ($M$)');
title('\textbf{3D Spatio-Temporal Mach Surface}', 'FontSize', 14);

% --- FIGURE 3: QUANTITATIVE PHYSICS DASHBOARD ---
figure('Color', 'w', 'Name', 'Physics Dashboard', 'Units', 'normalized', 'Position', [0.5 0.1 0.4 0.8]);
tiledlayout(2,1);
nexttile;
plot(x, M_shk, 'r', 'LineWidth', 3); grid on;
title('\textbf{Mach Velocity Profile}'); ylabel('Mach Number');
xline(0.5, 'k:', 'Throat'); xline(shock_loc, 'b--', 'Shock');
nexttile;
plot(x, P_shk, 'b', 'LineWidth', 3); grid on;
title('\textbf{Non-Dimensional Pressure Distribution}'); ylabel('$P/P_o$');
xlabel('Nozzle Length ($x$)');

%% ===============================
% 5. HELPER: LAGRANGE (Ref: MATLAB-4)
%% ===============================
function y = lagrange_interp(x_pts, y_pts, x_val)
    n = length(x_pts); y = 0;
    for i = 1:n
        L = 1; for j = 1:n; if i ~= j; L = L * (x_val - x_pts(j)) / (x_pts(i) - x_pts(j)); end; end
        y = y + y_pts(i) * L;
    end
end