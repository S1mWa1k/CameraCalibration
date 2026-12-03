clear
close all

%% Display & Grid Parameters
displaySize    = 27.6;     % Active display width/height in mm
einkResolution = 200;      % Display resolution in pixels (assumed square)
gridDims       = [16, 16]; % [rows, cols] of squares (scalar also works)
minBorder      = 1;        % Minimum white border outside outermost features (px)

% Top-left anchor of the 5-ring orientation cluster (1-indexed)
markerRow = 4;
markerCol = 4;

% Fixed relative offsets for the 5 outlined squares (4 corners + asymmetric top-row marker)
rowOffsets = [0, 0, 3, 3, 0];
colOffsets = [0, 3, 3, 0, 1];

if isscalar(gridDims)
    gridDims = [gridDims, gridDims];
end
nRows = gridDims(1);
nCols = gridDims(2);

%% 1. Compute Outlined Square Coordinates & Validate Bounds
outlineRows = markerRow + rowOffsets;
outlineCols = markerCol + colOffsets;

assert(min(outlineRows) >= 1 && max(outlineRows) <= nRows, ...
    "markerRow (%d) places rings outside 1..%d (valid range: %d..%d).", ...
    markerRow, nRows, 1 - min(rowOffsets), nRows - max(rowOffsets));
assert(min(outlineCols) >= 1 && max(outlineCols) <= nCols, ...
    "markerCol (%d) places rings outside 1..%d (valid range: %d..%d).", ...
    markerCol, nCols, 1 - min(colOffsets), nCols - max(colOffsets));

isOutline = false(nRows, nCols);
isOutline(sub2ind([nRows, nCols], outlineRows, outlineCols)) = true;

%% 2. Compute Exact Pixel Sizing
estSquareSize   = floor((einkResolution - 2*minBorder) / (2*max(gridDims) - 1));
outlineExpandPx = 1 + (estSquareSize >= 10); % 1 px/side (<10 px) or 2 px/side (>=10 px)
ringThicknessPx = outlineExpandPx;           % White interior matches normal square size

usablePx   = einkResolution - 2*(minBorder + outlineExpandPx);
squareSize = floor(usablePx / (2*max(gridDims) - 1));

assert(squareSize >= 1, ...
    "gridDims too large for %d px display.", einkResolution);
assert(2*outlineExpandPx < squareSize, ...
    "Adjacent outlined squares (0,0) & (0,1) would touch (squareSize=%d, expand=%d).", ...
    squareSize, outlineExpandPx);
assert(squareSize + 2*outlineExpandPx - 2*ringThicknessPx >= 1, ...
    "ringThicknessPx (%d) leaves no white interior.", ringThicknessPx);

%% 3. Build 200x200 Pattern (Exact Integer Pixels)
gridHeight = (2*nRows - 1) * squareSize;
gridWidth  = (2*nCols - 1) * squareSize;

padTop  = floor((einkResolution - gridHeight) / 2);
padLeft = floor((einkResolution - gridWidth)  / 2);

I = repmat(uint8(255), einkResolution, einkResolution);

for r = 1:nRows
    rStart = padTop + (r - 1) * 2 * squareSize + 1;
    rEnd   = rStart + squareSize - 1;

    for c = 1:nCols
        cStart = padLeft + (c - 1) * 2 * squareSize + 1;
        cEnd   = cStart + squareSize - 1;

        if isOutline(r, c)
            outR = (rStart - outlineExpandPx) : (rEnd + outlineExpandPx);
            outC = (cStart - outlineExpandPx) : (cEnd + outlineExpandPx);
            I(outR, outC) = 0;

            inR = (rStart - outlineExpandPx + ringThicknessPx) : (rEnd + outlineExpandPx - ringThicknessPx);
            inC = (cStart - outlineExpandPx + ringThicknessPx) : (cEnd + outlineExpandPx - ringThicknessPx);
            I(inR, inC) = 255;
        else
            I(rStart:rEnd, cStart:cEnd) = 0;
        end
    end
end

%% 4. Physical Measurements
pixelPitch     = displaySize / einkResolution;
squareSizeMm   = squareSize * pixelPitch;
centerPitchMm  = 2 * squareSize * pixelPitch;
outlineOuterMm = (squareSize + 2*outlineExpandPx) * pixelPitch;
adjRingGapPx   = squareSize - 2*outlineExpandPx;

fprintf("Square / gap size  = %d px (%.3f mm)\n", squareSize, squareSizeMm);
fprintf("Center-to-center   = %d px (%.3f mm)\n", 2*squareSize, centerPitchMm);
fprintf("Outline outer size = %d px (%.3f mm), gap between adjacent rings = %d px\n", ...
    squareSize + 2*outlineExpandPx, outlineOuterMm, adjRingGapPx);

%% 5. Display
imshow(I, InitialMagnification=400); % or imagesc2(I)