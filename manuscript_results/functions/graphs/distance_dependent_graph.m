function [A, eta] = distance_dependent_graph(N, alpha)
% Ring network with weights A_ij = d_ij^(-alpha) / eta, where d_ij is the distance between
% nodes i and j on the ring and eta normalizes the row sums to one.

d = nan(N);
for ii = 1:N
    for jj = 1:N
        if ii == jj, continue; end
        dist = abs(ii - jj);
        d(ii,jj) = min(dist, N - dist);
    end
end

eta = sum(1 ./ d(1,:).^alpha, 'omitnan');
A = (1.0 / eta) * (1 ./ d.^alpha);
for ii = 1:N
    A(ii,ii) = 0;
end
end
