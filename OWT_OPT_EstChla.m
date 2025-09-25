clc;
clear;

% read srf
load('SRF_OLI_interp.mat');


%%
% read excel data chla china lakes
DataChla = SpecParamProc(...
    'D:\OneDrive\论文\2-BBHR ANN\ASD chla China Lakes.xlsx'); 
    %ASD chla Insitu GLORIA ; ASD chla China Lakes
DataChla.WaveLengthInterp = 400:5:900;
DataChla.RrsInterp = (DataChla.Rrs)';
DataChla.WaveLengthSensor = [475 560 660 830];
DataChla = DataChla.ApplySrf(SRF_interp);

ChlaTBRecon = DataChla.ModelChlaBandRatio("ASD",1);  %ModelChlaThreeBand  ModelChlaBandRatio
ChlaEst = ChlaTBRecon.ParamsEst;
ChlaMeas = DataChla.Params;

ChlaBRL7 = DataChla.ModelChlaBandRatio("L8");
ChlaEstL7 = ChlaBRL7.ParamsEst;

%plot correlation matrix
% ChlaTBRecon.PlotCorrMatrix('ASD','BR') ; %'ASD' 'MultiSpectral'

%%
% read excel data chla insitu
DataChla2 = SpecParamProc(...
    'D:\OneDrive\论文\2-BBHR ANN\ASD chla Insitu.xlsx'); 
    %ASD chla Insitu GLORIA ; ASD chla China Lakes
DataChla2.WaveLengthInterp = 400:5:900;
DataChla2.RrsInterp = (DataChla2.Rrs)';
DataChla2 = DataChla2.ApplySrf(SRF_interp);

ChlaTBRecon2 = DataChla2.ModelChlaBandRatio("ASD",0);  
                 %ModelChlaThreeBand  ModelChlaBandRatio
ChlaEst2 = ChlaTBRecon2.ParamsEst;
ChlaMeas2 = DataChla2.Params;

ChlaBRL72 = DataChla2.ModelChlaBandRatio("L8");
ChlaEstL72 = ChlaBRL72.ParamsEst;

%%
% read excel data chla GLORIA
DataChla3 = SpecParamProc(...
    'D:\OneDrive\论文\2-BBHR ANN\ASD chla GLORIA.xlsx');
    %ASD chla Insitu GLORIA ; ASD chla China Lakes
DataChla3.WaveLengthInterp = 400:5:900;
DataChla3.RrsInterp = (DataChla3.Rrs)';
DataChla3 = DataChla3.ApplySrf(SRF_interp);

ChlaTBRecon3 = DataChla3.ModelChlaBandRatio("ASD",2);  
                %ModelChlaThreeBand  ModelChlaBandRatio
ChlaEst3 = ChlaTBRecon3.ParamsEst;
ChlaMeas3 = DataChla3.Params;

ChlaBRL73 = DataChla3.ModelChlaBandRatio("L8");
ChlaEstL73 = ChlaBRL73.ParamsEst;


%%
% China lakes dataset
ymax = 120;
ymin = 0;

% thresh
threshold = 8;
ind = ChlaMeas > threshold;
ind_lessthan_10 = ChlaMeas < threshold;

% plot reconstructed spectra model
figure;
% set font size
set(gcf,'Position',[100,100,300,500])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);

x = ChlaEst(ind)';
y = ChlaMeas(ind);
[p,S] = polyfit(x,y,1);
[y_fit,delta] = polyval(p,x,S);
scatter(x,y,80,...
    'MarkerEdgeColor',[0 .5 .5],...
    'MarkerFaceColor',[0 .7 .7],...
    'LineWidth',1.5);
hold on;
x_lessthan_10 = ChlaEst(ind_lessthan_10)';
y_lessthan_10 = ChlaMeas(ind_lessthan_10);
scatter(x_lessthan_10,y_lessthan_10,80,...
    'MarkerEdgeColor',[.5 .5 .5],...
    'MarkerFaceColor',[.8 .8 .8],...
    'LineWidth',1.5);
hold on;
% plot confidence lines
plot(x,y_fit,'k');
hold on;
plot(x,y_fit+2*delta,':',...
    x,y_fit-2*delta,':',...
    'color',[.5 .5 .5])
box on;
% add legend('Data','Linear fit','95% Prediction Interval')
% legend('Sample','Low C_c_h_l_a sample','Linear fit',...
%     '95% Prediction Interval')
ylim([ymin ymax]);
xlabel('BR index');
ylabel('C_c_h_l_a (\mug/L)');
% add title: fitness
rSquared = rsquared(y,y_fit);
title(sprintf('r^2 = %.4f', rSquared));




% plot original multispectral model
figure;
% set font size
set(gcf,'Position',[100,100,300,500])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);

x = ChlaEstL7(ind)';
[p,S] = polyfit(x,y,1);
[y_fit,delta] = polyval(p,x,S);
scatter(x,y,80,...
    'MarkerEdgeColor',[0 .5 .5],...
    'MarkerFaceColor',[0 .7 .7],...
    'LineWidth',1.5);
hold on;
x_lessthan_10 = ChlaEstL7(ind_lessthan_10)';
y_lessthan_10 = ChlaMeas(ind_lessthan_10);
scatter(x_lessthan_10,y_lessthan_10,80,...
    'MarkerEdgeColor',[.5 .5 .5],...
    'MarkerFaceColor',[.8 .8 .8],...
    'LineWidth',1.5);
hold on;
% plot confidence lines
plot(x,y_fit,'k');
plot(x,y_fit+2*delta,':',...
    x,y_fit-2*delta,':',...
    'color',[.5 .5 .5])
box on;
% add legend('Data','Linear fit','95% Prediction Interval')
legend('Sample','Low C_c_h_l_a sample','Linear fit',...
    '95% Prediction Interval')
ylim([ymin ymax]);
xlabel('BR index');
ylabel('C_c_h_l_a (\mug/L)');
% add title: fitness
rSquared = rsquared(y,y_fit);
title(sprintf('r^2 = %.4f', rSquared));

%%
% Insitu dataset
ymax = 60;
ymin = 0;

% plot reconstructed spectra model
figure;
% set font size
set(gcf,'Position',[100,100,300,500])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);

x = ChlaEst2';
y = ChlaMeas2;
[p,S] = polyfit(x,y,1);
[y_fit,delta] = polyval(p,x,S);
scatter(x,y,80,...
    'MarkerEdgeColor',[0 .5 .5],...
    'MarkerFaceColor',[0 .7 .7],...
    'LineWidth',1.5);
hold on;
% plot confidence lines
plot(x,y_fit,'k');
hold on;
plot(x,y_fit+2*delta,':',...
    x,y_fit-2*delta,':',...
    'color',[.5 .5 .5])
box on;
% add legend('Data','Linear fit','95% Prediction Interval')
% legend('Sample','Low C_c_h_l_a sample','Linear fit',...
%     '95% Prediction Interval')
ylim([ymin ymax]);
xlabel('BR index');
ylabel('C_c_h_l_a (\mug/L)');
% add title: fitness
rSquared = rsquared(y,y_fit);
title(sprintf('r^2 = %.4f', rSquared));




% plot original multispectral model
figure;
% set font size
set(gcf,'Position',[100,100,300,500])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);

x = ChlaEstL72';
[p,S] = polyfit(x,y,1);
[y_fit,delta] = polyval(p,x,S);
scatter(x,y,80,...
    'MarkerEdgeColor',[0 .5 .5],...
    'MarkerFaceColor',[0 .7 .7],...
    'LineWidth',1.5);
hold on;
% plot confidence lines
plot(x,y_fit,'k');
plot(x,y_fit+2*delta,':',...
    x,y_fit-2*delta,':',...
    'color',[.5 .5 .5])
box on;
% add legend('Data','Linear fit','95% Prediction Interval')
% legend('Sample','Low C_c_h_l_a sample','Linear fit',...
%     '95% Prediction Interval')
ylim([ymin ymax]);
xlabel('BR index');
ylabel('C_c_h_l_a (\mug/L)');
% add title: fitness
rSquared = rsquared(y,y_fit);
title(sprintf('r^2 = %.4f', rSquared));

%%
% GLORIA dataset
ymax = 120;
ymin = 0;

% plot reconstructed spectra model
figure;
% set font size
set(gcf,'Position',[100,100,300,500])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);

x = ChlaEst3';
y = ChlaMeas3;
[p,S] = polyfit(x,y,1);
[y_fit,delta] = polyval(p,x,S);
scatter(x,y,80,...
    'MarkerEdgeColor',[0 .5 .5],...
    'MarkerFaceColor',[0 .7 .7],...
    'LineWidth',1.5);
hold on;
% plot confidence lines
plot(x,y_fit,'k');
hold on;
plot(x,y_fit+2*delta,':',...
    x,y_fit-2*delta,':',...
    'color',[.5 .5 .5])
box on;
% add legend('Data','Linear fit','95% Prediction Interval')
% legend('Sample','Low C_c_h_l_a sample','Linear fit',...
%     '95% Prediction Interval')
ylim([ymin ymax]);
xlabel('BR index');
ylabel('C_c_h_l_a (\mug/L)');
% add title: fitness
rSquared = rsquared(y,y_fit);
title(sprintf('r^2 = %.4f', rSquared));




% plot original multispectral model
figure;
% set font size
set(gcf,'Position',[100,100,300,500])
set(gcf, 'DefaultAxesFontSize', 14);
h = axes;
set(h,'FontSize', 14);

x = ChlaEstL73';
[p,S] = polyfit(x,y,1);
[y_fit,delta] = polyval(p,x,S);
scatter(x,y,80,...
    'MarkerEdgeColor',[0 .5 .5],...
    'MarkerFaceColor',[0 .7 .7],...
    'LineWidth',1.5);
hold on;
% plot confidence lines
plot(x,y_fit,'k');
plot(x,y_fit+2*delta,':',...
    x,y_fit-2*delta,':',...
    'color',[.5 .5 .5])
box on;
% add legend('Data','Linear fit','95% Prediction Interval')
% legend('Sample','Low C_c_h_l_a sample','Linear fit',...
%     '95% Prediction Interval')
ylim([ymin ymax]);
xlabel('BR index');
ylabel('C_c_h_l_a (\mug/L)');
% add title: fitness
rSquared = rsquared(y,y_fit);
title(sprintf('r^2 = %.4f', rSquared));


%% r squared function
function rsq = rsquared(y,yfit)
    SSerr = sum((yfit-y).^2);
    SStot = sum((y-mean(y)).^2);
    rsq = 1-(SSerr/SStot);
end