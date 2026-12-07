function [X, lam, sidx] = mm_structTx(cb, Ng)
%MM_STRUCTTX  Ng random codewords of a structured codebook (rows of X, Ng x n).
lam = randi(cb.L, Ng, 1);
P   = double(cb.patterns(lam, :));
sidx = ceil(rand(Ng, cb.n) .* cb.Mk(P));
X = zeros(Ng, cb.n);
for k = 1:cb.Q
    m = P == k;
    X(m) = cb.alph{k}(sidx(m));
end
end
