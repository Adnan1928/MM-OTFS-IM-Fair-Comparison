function N0 = mm_noiseVar(snrdB, snrType, eta)
%MM_NOISEVAR  Noise variance for unit average energy per resource element.
%   snrType = "EsN0": SNR per DD (or TF) resource element, N0 = 1/SNR.
%   snrType = "EbN0": SNR per information bit, N0 = 1/(eta*SNR),
%   where eta is the number of bits per resource element.

switch upper(string(snrType))
    case "ESN0", N0 = 10.^(-snrdB/10);
    case "EBN0", N0 = 1./(eta*10.^(snrdB/10));
    otherwise, error('snrType must be "EsN0" or "EbN0".');
end
end
