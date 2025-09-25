clc;
clear;
warning('off','all');

% load spectra data
FileSpec = 'SpectrumsInsituCchla.mat';%'SpectrumsBig.mat';%'SpectrumsChinaLakes.mat';%SpectrumsGLORIA_400_5_900;%SpectrumsInsituCchla
InputSpectra = load(FileSpec);
InputSpectraFull = abs(InputSpectra.Spectrums)+0.0000001;
InputSpectraFull(isnan(InputSpectraFull)) = 0;
InputSpectra = InputSpectraFull(1:81,:);
[bands,~] = size(InputSpectraFull);

% load srf
FileSRF = 'SRF_OLI_interp';%'SRF_Lnext_interp';%SRF_L7RGBnir_interp ;%SRF_OLI_interp
SRF = load(FileSRF);
SRFFull = SRF.SRF_interp;
SRF = SRFFull(1:81,:);

% load centers
FileCenters = 'centers';
Centers = load(FileCenters);
Centers = Centers.Spectrums;

% calculate centers for specific OWTs
SmallCentersNumber = 4;
[MinDists,OWTs] = CtgrOWTs_Fun(InputSpectra,SRF,Centers,SmallCentersNumber);

%%
DicsFolder = 'DicOWTsLandsat8v2\';%'DicOWTsGOCI\';%DicOWTsLandsat ;'DicOWTsLandsatNext'
[~,samples] = size(OWTs); 

% simulate sensor spectra
InputSpectraSensor = ApplySRF_Fun(InputSpectraFull,SRFFull);
% initialize output data 
OutputSpectraCase1 = InputSpectraFull;
OutputSpectraCase1(:) = 0;
OutputSpectraCase2 = OutputSpectraCase1;
OutputSpectraCase3 = OutputSpectraCase1;
% define sparsity
sparsity = 4;
for sample = 1:samples
    MatchedDicInds = OWTs(:,sample);
    InputSpectraSample = InputSpectraFull(:,sample);
    InputSpectraSensorSample = InputSpectraSensor(:,sample);
    % define a temporal matrix to store the temporal reconstructed spectra
    TempSpectra = zeros(bands,SmallCentersNumber);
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
    options = [];
    %options = optimoptions( 'fmincon','Display','iter');
    [x,fval] = fmincon(@OWT_OPT_OptFunction,x0,A,b,Aeq,beq,lb,ub,nonlcon,options);
    ResultSample = TempSpectra*x';
    OutputSpectraCase1(:,sample) = ResultSample;
    
    %case 2: average
    ResultSample = mean(TempSpectra,2);
    OutputSpectraCase2(:,sample) = ResultSample;
    
    %case 3: the first sample
    ResultSample = TempSpectra(:,1);
    OutputSpectraCase3(:,sample) = ResultSample;
    
end


%%
%run original algorithm
load parameters
load('Dic00047');%'Dic_L7'  'DicGOCI20240719'   'Dic00047' 'DicL7_00031'

% run model
InputSpectrums = [InputSpectraSensor(1:4,:)];
[A2]=OMP(DicMultiFinal,log(InputSpectrums),sparsity);
ConsSparseSensor = full(A2)';
Result = real(exp((ConsSparseSensor*DicHyperFinal')'));
% Result = OutputSpectraCase1;

%% plot error

% RMSE result
RMSEOriginal = (sum((InputSpectraFull-Result).^2,2)/samples).^0.5;
RMSE = (sum((InputSpectraFull-OutputSpectraCase1).^2,2)/samples).^0.5;
figure;
ymin = 0;
ymax = 0.006;
linewidth = 1.5;
set(gcf,'Position',[100,100,500,200])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);
plot((400:5:900),RMSEOriginal,'Color',[.4 .4 .8],'LineStyle',':','LineWidth',linewidth);
hold on;
plot((400:5:900),RMSE,'Color',[.4 .4 .8],'LineWidth',linewidth);
xlim([400,900]);
ylim([ymin,ymax]);
xlabel('Wavelength (nm)');
ylabel('RMSE (sr^-^1)');
set(gca,'ycolor',[.4 .4 .8])
set(gca,'FontWeight','bold');
box off;
% secondary axis
RMSE_ratio = RMSEOriginal./RMSE;
ax2 = axes('Position', get(gca, 'Position'),...
    'YAxisLocation', 'right', 'Color', 'none');
ylim([0,8]);
hold on;
plot(ax2,(400:5:900),RMSE_ratio,'Color',[.8 .4 .4],'LineStyle','-.','LineWidth',linewidth);
set(gca,'xcolor','none')
set(gca,'ycolor',[.8 .4 .4])
set(gca,'FontWeight','bold');
ylabel('BBHR/OWT-BBHR')


% MAPE result
MAPEcase1 = abs((InputSpectraFull-OutputSpectraCase1))./InputSpectraFull;
MAPEcase1 = mean(MAPEcase1,2);
MAPEoriginal = abs((InputSpectraFull-Result))./InputSpectraFull;
MAPEoriginal = mean(MAPEoriginal,2);
figure;
ymin = 0;
ymax = 1.; % Chinalakes 0.5; GLORIA 1 ; insitu 1
set(gcf,'Position',[100,100,500,200])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);
plot((400:5:900),MAPEoriginal,'Color',[.4 .4 .8],'LineStyle',':','LineWidth',linewidth);
hold on;
plot((400:5:900),MAPEcase1,'Color',[.4 .4 .8],'LineWidth',linewidth);
xlim([400,900]);
ylim([ymin,ymax]);
xlabel('Wavelength (nm)');
ylabel('Logarithmic MAPE');
set(gca,'ycolor',[.4 .4 .8]);
set(gca,'FontWeight','bold');
set(gca,'YScale','log')
set(gca,'YTick',[0.05,0.1,1])
box off;
legend('BBHR','OWT-BBHR');
% secondary axis
MAPE_ratio = MAPEoriginal./MAPEcase1;
ax2 = axes('Position', get(gca, 'Position'),...
    'YAxisLocation', 'right', 'Color', 'none');
ylim([0,6]); % Chinalakes([0,12]) GLORIA ([0,6]) insitu ([0,8])
hold on;
plot(ax2,(400:5:900),MAPE_ratio,'Color',[.8 .4 .4],'LineStyle','-.','LineWidth',linewidth);
set(gca,'xcolor','none')
set(gca,'ycolor',[.8 .4 .4]);
ylabel('BBHR/OWT-BBHR');
set(gca,'FontWeight','bold');
legend('BBHR/OWT-BBHR');

% %% plot spectra
% % plot original reconstructed spectra 
% figure;
% ymax = 0.12;
% plot((400:5:900),[Result]);
% title('original');
% axis([400,900,0,ymax]);
% % plot reference spectra
% figure;
% plot((400:5:900),InputSpectraFull);
% title('input spectra');
% axis([400,900,0,ymax]);
% % plot classify reconstructed spectra
% figure;
% plot((400:5:900),OutputSpectraCase1);
% title('novel result');
% axis([400,900,0,ymax]);

% %% scatter plot
% index1 = 63; index2 = 57;% 620:45  710:63  680:57
% orangex = InputSpectraFull(index1,:)./InputSpectraFull(index2,:);
% orangey = OutputSpectraCase1(index1,:)./OutputSpectraCase1(index2,:);
% figure;
% loglog(orangex,orangey,'o');
% figure;
% scatter(orangex,orangey);
% figure;
% orangex = InputSpectraFull(index1,:);
% orangey = OutputSpectraCase1(index1,:);
% scatter(orangex,orangey);
% figure;
% orangex = InputSpectraFull(index2,:);
% orangey = OutputSpectraCase1(index2,:);
% scatter(orangex,orangey);