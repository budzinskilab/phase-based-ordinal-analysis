function r = order_parameter(ang)
% Kuramoto order parameter of each row of ang (time steps x nodes).
r = abs((1 / size(ang, 2)) * sum(exp(1i * ang), 2));
end
