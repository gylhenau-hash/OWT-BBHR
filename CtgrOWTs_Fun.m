function[SmallDists,SmallDistInds] = CtgrOWTs_Fun(Spectrums,SRF_interp,Centers,SmallCentersNumber)
    
    %function CtgrOWTs_Fun
    Centers = ApplySRF_Fun(Centers,SRF_interp);

    % categorize into OWTs
    SpectrumsSensor = ApplySRF_Fun(Spectrums,SRF_interp);
    
    [p,q] = size(Spectrums);
    [m,n] = size(Centers);
    Ones = ones(1,q);
    Dists = zeros(n,q);
    for CN = 1:n
        Center = Centers(:,CN);
        Center = Center*Ones;
        DistC = (Center-SpectrumsSensor).^2;
        DistC = sum(DistC,1).^0.5;
        Dists(CN,:) = DistC;
    end

    [DistsSort,DistInds] = sort(Dists,1);

    SmallDists = DistsSort(1:SmallCentersNumber,:);
    SmallDistInds = DistInds(1:SmallCentersNumber,:);

end