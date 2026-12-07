function A = mm_otfsModMatrix(M, N, Lzp)
%MM_OTFSMODMATRIX  Linear map from DD symbols to ZP-OTFS time samples.
%   s = A*x, where x = vec(X_DD) with X_DD of size M (delay) x N (Doppler).
%   Each of the N blocks is the inverse DFT of X_DD along the Doppler axis
%   (OTFS with rectangular pulses), followed by Lzp zeros:
%       S = [X_DD*F_N^H ; 0_{Lzp x N}],  s = vec(S).
%   F_N is the unitary DFT matrix, so the columns of A are orthonormal and
%   the transmit energy equals the DD-domain symbol energy.

FN = dftmtx(N)/sqrt(N);
A  = kron(conj(FN), [eye(M); zeros(Lzp, M)]);     % vec(B X C) = (C.' kron B) vec(X)
end
