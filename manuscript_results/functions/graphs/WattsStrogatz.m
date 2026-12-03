function h = WattsStrogatz(N, K, beta, seed)
% Watts-Strogatz small-world graph: ring of N nodes, each connected to K neighbors on one
% side, with each edge rewired with probability beta (after the MATLAB documentation example).

s = repelem((1:N)', 1, K);
t = s + repmat(1:K, N, 1);
t = mod(t-1, N) + 1;
rng(seed);

for source = 1:N
    switchEdge = rand(K, 1) < beta;

    newTargets = rand(N, 1);
    newTargets(source) = 0;
    newTargets(s(t == source)) = 0;
    newTargets(t(source, ~switchEdge)) = 0;

    [~, ind] = sort(newTargets, 'descend');
    t(source, switchEdge) = ind(1:nnz(switchEdge));
end

h = graph(s, t);
end
