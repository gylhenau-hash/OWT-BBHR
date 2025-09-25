function[SpectrumsSensor] = ApplySRF_Fun(Spectrums,SRF)
    %extract data
    [mS,nS]    = size(SRF);
    [mT,nT]    = size(Spectrums);
    SRF        = SRF(:,2:nS);

    SRF_total = sum(SRF,1)';
    TMP       = ones(1,nT);
    SRF_total = SRF_total*TMP;

    SpectrumsSensor = SRF'*Spectrums./SRF_total;
end