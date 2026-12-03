function phi = heterogeneous_phase_lag(a, max_phi, k)
% Distance-dependent phase lags on a ring: phi_ij = (d_ij / k) * max_phi for connected
% nodes (a_ij > 0) and 0 otherwise, with d_ij the distance between i and j on the ring.

N = size(a, 1);
phi = zeros(N);
for ii = 1:N
    for jj = 1:N
        if a(ii,jj) > 0
            d = abs(ii - jj);
            d = min(N - d, d);
            phi(ii,jj) = (d / k) * max_phi;
        end
    end
end
end
