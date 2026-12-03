function theta = simulate_KM_phase_lag(w, omega, epsilon, theta0, time, dt, phi)
% Euler integration of the Kuramoto model with phase lags:
%   dtheta_i/dt = omega_i + epsilon * sum_j w_ij * sin(theta_j - theta_i - phi_ij)
%
% Inputs:
%   w       : N x N weighted adjacency matrix
%   omega   : N x 1 natural frequencies (rad per unit time)
%   epsilon : coupling strength
%   theta0  : N x 1 initial phases
%   time    : time vector; dt is the integration step
%   phi     : N x N phase-lag matrix
%
% Output:
%   theta : length(time) x N phases wrapped to [-pi, pi]

N = size(w, 1);
theta = zeros(length(time), N);
theta(1,:) = theta0;

for ii = 2:length(time)
    previous_state = theta(ii-1,:);
    for jj = 1:N
        dth = omega(jj) + epsilon * sum(w(jj,:) .* sin(previous_state - previous_state(jj) - phi(jj,:)), 2, 'omitnan');
        theta(ii,jj) = previous_state(jj) + (dth * dt);
    end
end

theta = angle(exp(1i * theta));
end
