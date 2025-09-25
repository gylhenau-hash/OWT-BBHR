%apply SRF
clc;close all;clear all;
load('SRF_OLI_4Centers.mat')
load('centers.mat')
% Spectrums = data; %DicRecovery;%

%extract data
[mS,nS]    = size(SRF_interp);
[mT,nT]    = size(Spectrums);
SRF_interp = SRF_interp(:,2:nS);

SRF_total = sum(SRF_interp,1)';
TMP       = ones(1,nT);
SRF_total = SRF_total*TMP;


Spectrums = SRF_interp'*Spectrums./SRF_total;

DicRecovery = Spectrums;
