clear
close all

%% only parameter to change %%
patternDims = 22; % pattern dimension (assumed to be square), max 22
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


family = 'DICT_5X5_250'; % ChArUco family to use
displaySize=27.6; % eink screen size
einkResolution=200; % eink resolution (assumed to be square)
pixelPitch=displaySize / einkResolution; % mm per pixel

patternUnitSize=7; % 5 units with 1 unit black border

patternScale=floor((einkResolution-2)/((patternUnitSize+2).*patternDims)); % determine what scale to use (normally 1x or 2x)

markerSize=patternScale*patternUnitSize;

checkerSize=floor((einkResolution-2)./patternDims); % size of the checkerboards to maximize resolution

if mod(markerSize,2)~=mod(checkerSize,2) % check and make sure both are either even or odd to give even spacing
    checkerSize=checkerSize-1;
end

gridSize=pixelPitch*checkerSize; % true checkerboard size in mm

correctMargin=floor(0.5*(einkResolution-checkerSize*patternDims));

imageSizeUse=patternDims.*checkerSize+2*correctMargin; % check size

I = generateCharucoBoard(imageSizeUse.*[1 1],patternDims.*[1 1],family,checkerSize,markerSize,MarginSize=correctMargin);

if size(I,1)~=einkResolution
    I=padarray(I,[1 1],255,'pre');
end

imagesc2(I)

fprintf('Grid size = %f mm\n Checker size = %d\n Marker size = %d\n',gridSize,markerSize,checkerSize)
