%interpolate spectrums
clc;close all;clear all;
load('Spectrums200.mat')
% ResultTest = Result;
ResultTest = Spectrums;
%define centers
Centers = 400:900; %extract 5nm band
CentersO = 400:5:900;
[m,n]   = size(ResultTest);
[m2,n2] = size(Centers);
ResultTest_interp = zeros(n2,n);

%interpolate
for Sample = 1:n
    Spectrum_sample = ResultTest(:,Sample)';
    ResultTest_interp(:,Sample) = interp1(CentersO,Spectrum_sample,Centers,'spline');
end