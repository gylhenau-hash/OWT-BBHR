clc;
clear;
warning('off','all');

%define image
imagefile = "G:\OneDrive\论文\2-BBHR ANN\影像\20221023 洪泽湖 有经纬度\Hongze_OLI_20221023.tif";
%read image
[img,R] = geotiffread(imagefile);
img = abs(img);
img(isnan(img)) = 0;
%get image size
[samples,lines,bands] = size(img);


%build mask and extract valid pixels
mask = img(:,:,1) ~= 0; 
idx    = find(mask); 
X = reshape(img, [], bands);  
InputSpectra = X(idx, :)'; 

% load srf
FileSRF = 'SRF_OLI_interp';%
SRF = load(FileSRF);
SRFFull = SRF.SRF_interp;
SRF = SRFFull(1:81,:);

% load centers
FileCenters = 'centers';
Centers = load(FileCenters);
Centers = Centers.Spectrums;

% get OLI centers
CentersOLI = ApplySRF_Fun(Centers,SRF);
CentersOLI = CentersOLI(1:3,:);
Spectra = InputSpectra(1:3,:);

SmallCentersNumber = 2;
[MinDists,OWTs] = CtgrOWTsApply_Fun(Spectra,CentersOLI,SmallCentersNumber);

DicsFolder = 'DicOWTsLandsat8\';%'DicOWTsGOCI\';%DicOWTsLandsat ;'DicOWTsLandsatNext'
[~,samples] = size(OWTs); 


sparsity = 4;
judge  = 0;
for sample = 1:samples
    if judge < 10
        judge = judge+1;
    else
        sample
        judge = 0;
    end
    
    MatchedDicInds = OWTs(:,sample);
    InputSpectraSensorSample = InputSpectra(:,sample);
    % define a temporal matrix to store the temporal reconstructed spectra
    TempSpectra = zeros(101,SmallCentersNumber);
    % calculate the four temporal reconstructed spectra and the best linear
    % combination of the spectra
    for DicInd = 1:SmallCentersNumber
        MatchedDicInd = MatchedDicInds(DicInd);
        [DicHyperspectral,DicMultispectral] = OWT_OPT_PickDics(DicsFolder,MatchedDicInd);
        DicMultispectral = DicMultispectral(1:4,:); %L7 delete a line
        [A2]=OMP(DicMultispectral,log(InputSpectraSensorSample),sparsity);
        ConsSparseSensor = full(A2)';
        ResultTest = exp((ConsSparseSensor*DicHyperspectral')');
        TempSpectra(:,DicInd) = ResultTest;        
    end
    
    % constrained optimization
    global TempSpectraGlobal
    TempSpectraGlobal = TempSpectra;
    
    % case 1: opt weights    
    x0 = zeros(1,SmallCentersNumber)+1/SmallCentersNumber;
    A = [];
    b = [];
    lb = zeros(1,SmallCentersNumber);
    ub = zeros(1,SmallCentersNumber)+1;
    Aeq = zeros(1,SmallCentersNumber)+1;
    beq = [1];
    nonlcon = [];
    options = optimoptions('fmincon','Display','off','Diagnostics','off','PlotFcn',[]);
    [x,fval] = fmincon(@OWT_OPT_OptFunction,x0,A,b,Aeq,beq,lb,ub,nonlcon,options);
    ResultSample = TempSpectra*x';
    OutputSpectraCase1(:,sample) = ResultSample;
    
end

%%
[samples,lines,bands] = size(img);
DataOut = zeros(samples,lines,101);
DataOut(idx,:) = OutputSpectraCase1;