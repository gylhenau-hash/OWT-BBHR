%interpolate SRF
clc;close all;clear all;
load('SRF_OLIPAN.mat')
%define centers
Centers = 400:5:900;
CentersO = SRF(:,1)';
[m,n]   = size(SRF);
[m2,n2] = size(Centers);
SRF_interp = zeros(n2,n);

%interpolate
for Sample = 1:n
    SRF_sample = SRF(:,Sample)';
    SRF_interp(:,Sample) = interp1(CentersO,SRF_sample,Centers);
end