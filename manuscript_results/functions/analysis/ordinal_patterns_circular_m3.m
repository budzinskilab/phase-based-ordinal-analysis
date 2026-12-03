function [p, counts, patterns] = ordinal_patterns_circular_m3(theta, tau, sigma)
% Spatial circular ordinal patterns (embedding dimension M = 3) of ONE snapshot.
%
% Inputs:
%   theta : phases (radians) of the N nodes at a single time instant, ordered by node
%           position. The windows run along the node index, not along time.
%   tau   : spacing between the nodes of a window (tau = 1: consecutive nodes)
%   sigma : circular equality threshold (radians)
%
% Outputs:
%   p        : probability of each of the 13 patterns (13 x 1)
%   counts   : raw counts of each pattern (13 x 1)
%   patterns : pattern index (1-13) of each window (N - 2*tau x 1)
%
% Each window (x1, x2, x3) is anchored at its central node: D- = W(x1 - x2) and
% D+ = W(x3 - x2), with W the wrap to a half-open interval of length 2*pi. Only phase
% differences enter, so the pattern is invariant under a global rotation of the phases.
% Flags: e12 = |x1 - x2| < sigma, e23 = |x2 - x3| < sigma, e13 = |x1 - x3| < sigma.
%   two or more flags -> 7  (x1 = x2 = x3)
%   only e12          -> 8 (x1 = x2 < x3) or 9 (x1 = x2 > x3), sign of D+
%   only e23          -> 10 (x2 = x3 > x1) or 11 (x2 = x3 < x1), sign of D-
%   only e13          -> 12 (x1 = x3 < x2) or 13 (x1 = x3 > x2), sign of D-
%   no flag           -> 1-6, strict order of (D-, 0, D+)

theta = theta(:);
nNodes = length(theta);
maxLag = 2 * tau;
if nNodes <= maxLag
    error('Fewer than 2*tau+1 nodes: increase the number of nodes or decrease tau');
end
nWin = nNodes - maxLag;

% Wrap interval [(N0-2)*pi, N0*pi); the patterns do not depend on N0
N0 = 0.76;
lower_bound = (N0 - 2) * pi;
upper_bound = N0 * pi;
center_val  = (lower_bound + upper_bound) / 2;
wrapToN0Pi  = @(z) lower_bound + mod(z - lower_bound, 2*pi);

x1 = theta(1:nWin);
x2 = theta(1+tau:nWin+tau);
x3 = theta(1+2*tau:nWin+2*tau);

% phi1 = D- and phi3 = D+, shifted by center_val (which plays the role of 0)
phi1 = wrapToN0Pi(x1 - x2 + center_val);
phi3 = wrapToN0Pi(x3 - x2 + center_val);

d12 = abs(phi1 - center_val);
d23 = abs(phi3 - center_val);
d13 = abs(wrapToN0Pi(phi1 - phi3 + center_val) - center_val);

e12 = d12 < sigma;
e23 = d23 < sigma;
e13 = d13 < sigma;

patterns = zeros(nWin, 1);

idx_full = (e12 & e23) | (e12 & e13) | (e23 & e13);
patterns(idx_full) = 7;

idx_rem = (patterns == 0);
patterns(idx_rem & e12 & (phi3 > center_val)) = 8;   % x1 = x2 < x3
patterns(idx_rem & e12 & (phi3 < center_val)) = 9;   % x1 = x2 > x3
patterns(idx_rem & e23 & (phi1 < center_val)) = 10;  % x2 = x3 > x1
patterns(idx_rem & e23 & (phi1 > center_val)) = 11;  % x2 = x3 < x1
patterns(idx_rem & e13 & (phi1 < center_val)) = 12;  % x1 = x3 < x2
patterns(idx_rem & e13 & (phi1 > center_val)) = 13;  % x1 = x3 > x2

idx = (patterns == 0);
patterns(idx & (phi1 < center_val) & (center_val < phi3)) = 1;  % x1 < x2 < x3
patterns(idx & (phi1 < phi3) & (phi3 < center_val)) = 2;        % x1 < x3 < x2
patterns(idx & (center_val < phi1) & (phi1 < phi3)) = 3;        % x2 < x1 < x3
patterns(idx & (center_val < phi3) & (phi3 < phi1)) = 4;        % x2 < x3 < x1
patterns(idx & (phi3 < phi1) & (phi1 < center_val)) = 5;        % x3 < x1 < x2
patterns(idx & (phi3 < center_val) & (center_val < phi1)) = 6;  % x3 < x2 < x1

counts = histcounts(patterns, 0.5:13.5)';
p = counts / sum(counts);
end
