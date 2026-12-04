function dUdt = RHS(U, A, dAdx, gamma, dx)

nx = length(A);

rho = U(1,:) ./ A;
V = U(2,:) ./ (rho .* A);
E = U(3,:) ./ (rho .* A);

T = (gamma-1)*(E - 0.5*V.^2);
P = rho .* T;

F = zeros(3,nx);

F(1,:) = rho .* V .* A;
F(2,:) = (rho.*V.^2 + P) .* A;
F(3,:) = V .* (rho.*E + P) .* A;

S = zeros(3,nx);
S(2,:) = P .* dAdx;

dFdx = zeros(3,nx);

for i = 2:nx-1
    dFdx(:,i) = (F(:,i+1) - F(:,i-1))/(2*dx);
end

dFdx(:,1) = dFdx(:,2);
dFdx(:,end) = dFdx(:,end-1);

dUdt = -dFdx + S;

end