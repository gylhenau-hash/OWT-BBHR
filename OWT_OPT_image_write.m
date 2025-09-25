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

%load variable and save
load('LandsaHongze'); %('SpectraSatelliteTai');

DataOut = zeros(samples*lines,101);
DataOut(idx,:) = OutputSpectraCase1';


out      = reshape(DataOut, samples, lines, 101); 

info = geotiffinfo(imagefile);  
geotiffwrite('F:\output.tif',out,R, ...
             'GeoKeyDirectoryTag',info.GeoTIFFTags.GeoKeyDirectoryTag); % 原样拷 GeoKey