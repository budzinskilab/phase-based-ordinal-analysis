function A = ring_graph(N, k)
% Adjacency matrix of a ring of N nodes in which each node is connected to its k nearest
% neighbors on each side.

A = false(N, N);
m = -k:k;
m(m == 0) = [];

for ii = 0:(N-1)
    for jj = m
        A(ii+1, mod(ii+jj, N)+1) = 1;
    end
end
end
