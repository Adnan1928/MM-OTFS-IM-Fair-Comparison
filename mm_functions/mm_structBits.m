function B = mm_structBits(cb, lam, sidx)
%MM_STRUCTBITS  Bits of codewords (pattern index lam, symbol indices sidx).
%   B (Ng x b) = [index bits of the pattern, symbol bits of DDRB 1..n],
%   with Gray labels for the symbols.
Ng = numel(lam);  B = zeros(Ng, cb.b);
for g = 1:Ng
    row = cb.idxBits(lam(g), :);
    p = cb.patterns(lam(g), :);
    for i = 1:cb.n
        row = [row, cb.symBits{p(i)}(sidx(g,i), :)]; %#ok<AGROW>
    end
    B(g,:) = row;
end
end
