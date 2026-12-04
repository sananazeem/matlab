function y = lagrange_interp(x_data, y_data, xp)

n = length(x_data);
y = 0;

for i = 1:n
    L = 1;
    for j = 1:n
        if i ~= j
            L = L * (xp - x_data(j)) / (x_data(i) - x_data(j));
        end
    end
    y = y + y_data(i)*L;
end

end