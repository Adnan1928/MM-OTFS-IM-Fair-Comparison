function L = mm_multinom(c)
%MM_MULTINOM  Multinomial coefficient (sum c)!/prod(c!) for every row of c.
%   Rows with a negative entry return 0. Computed with gammaln (no overflow).
c = double(c);
L = round(exp(gammaln(sum(c,2) + 1) - sum(gammaln(max(c,0) + 1), 2)));
L(any(c < 0, 2)) = 0;
end
