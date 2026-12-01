%Script for quantification of light-mediated recruitment in Xiong et al.
%% Initialization and Global Parameters
clc;        % Clear command window
clear;      % Clear workspace variables

% Suppress specific TIFF library warnings
warning('off', 'imageio:tiffutils:libtiffWarning');

% Number of cell files per dataset (Datasets 1 to 35)
numfilesA = [];

% Image processing & segmentation parameters
nm = 30;                        % Window size [nm x nm] for median filtering background
dmddialate = strel('disk', 11); % Structuring element for inner DMD (optogenetic) mask dilation
dmddialate2 = strel('disk', 22);% Structuring element for outer DMD exclusion zone
MTALL = 0.0008;                 % Global binarization threshold for median-filtered adhesions
it = 2;                         % Standard deviation multiplier for adhesion intensity thresholding
conversion = 0.0909^2;          % Pixel area to physical area (um^2) conversion factor

% Optogenetic stimulation frame timings
dmdstart = 17;                  % Frame when DMD illumination turns ON
dmdoff = 154;                   % Frame when DMD illumination turns OFF


%% PART 1: Image Processing & Adhesion Segmentation Pipeline
for dataset = 1

    % Set working directory and cell-specific binarization thresholds (AT) per dataset
    switch dataset
        case 1
            cd('C:\cells1')
            AT = [];
        case 2
            cd('C:\cells2\')
             AT = [];
     
    end

    % Initialize dataset-level storage matrices
    AallT = [];     % Mean adhesion area across all cells
    AEallT = [];    % Median adhesion area across all cells
    NallT = [];     % Mean adhesion intensity across all cells
    NallET = [];    % Total adhesion count across all cells
    IallT = [];     % Integrated adhesion intensity across all cells
    CellAA = [];    % Total cell area across all cells
    AallHHT = [];   % Cumulative histogram of adhesion areas
    IntIN = [];     % Mean adhesion intensity INSIDE DMD region
    IntOUT = [];    % Mean adhesion intensity OUTSIDE DMD region
    IntCIN = [];    % Mean cell intensity INSIDE DMD region
    IntCOUT = [];   % Mean cell intensity OUTSIDE DMD region
    AIN = [];       % Mean adhesion area INSIDE DMD region
    AOUT = [];      % Mean adhesion area OUTSIDE DMD region
    NIN = [];       % Number of adhesions INSIDE DMD region
    NOUT = [];      % Number of adhesions OUTSIDE DMD region
    ATOTIN = [];    % Total adhesion area INSIDE DMD region
    ATOTOUT = [];   % Total adhesion area OUTSIDE DMD region
    IBS = [];       % Binary cell area mask pixel counts

    numfiles = numfilesA(dataset);
    expression = zeros(numfiles, 1);  % Secondary channel baseline expression
    expressionT = zeros(numfiles, 1); % Primary channel baseline expression

    %% Loop through individual cells in the current dataset
    for SS = 1:numfiles
        AallH = [];

        % Set up output video writer for visual tracking of segmentation
        v = VideoWriter(['lowerthesh' num2str(SS) '.avi']);
        open(v);

        % Load primary cell image stack and DMD stimulation region stack
    
       
        tsStack = TIFFStack(['CELL' num2str(SS) '.tif']);
       
        tsStackD = TIFFStack(['CELL' num2str(SS) '-D.tif']);

        % Load secondary protein channel stack (if applicable for dataset)
     
            tsStackP = TIFFStack(['CELL' num2str(SS) '-G.tif']);
            tsStackP = [];
       

        % Determine number of frames to process
        imdim = size(tsStack);

        % Preallocate single-cell time-series vectors
        Ar = zeros(numframes, 1);
        ArE = zeros(numframes, 1);
        CellA = zeros(numframes, 1);
        IBN = zeros(numframes, 1);
        ATotIN = zeros(numframes, 1);
        ATotOUT = zeros(numframes, 1);
        intsav = zeros(numframes, 1);
        intsavIN = zeros(numframes, 1);
        intsavOUT = zeros(numframes, 1);
        intsavCIN = zeros(numframes, 1);
        intsavCOUT = zeros(numframes, 1);
        Nsav = zeros(numframes, 1);
        NEsav = zeros(numframes, 1);
        NsavIN = zeros(numframes, 1);
        NsavOUT = zeros(numframes, 1);
        ArIN = zeros(numframes, 1);
        ArOUT = zeros(numframes, 1);

        % Create dilated masks for the DMD optogenetic stimulation spot
        Iom = tsStackD(:, :, dmdstart + 1);
        IomD = imdilate(Iom > 0, dmddialate);     % Inner stimulation zone
        IomDD = imdilate(IomD, dmddialate2);      % Expanded exclusion zone for "outside" metrics

        if ~isempty(tsStackP)
            IoG = tsStackP(:, :, 1);
        else
            IoG = Iom;
        end

        %% Frame-by-Frame Segmentation and Analysis
        for i = 1:numframes
            I = tsStack(:, :, i);

            Icrga = imgaussfilt(I, 2);

            % Segment whole cell boundary (IB)
            IB = imbinarize(I, AT(SS));
            IB = imclose(IB, strel("disk", 4));
            IB = bwareaopen(IB, 500);
            IB = imfill(IB, "holes");

            % Subtract image background outside the cell mask
            noback = (1 - uint16(IB)) .* I;
            Inoback = uint16(IB) .* (I - mean(noback(:)));

            % Calculate baseline cytoplasmic intensity & std dev (excluding DMD region)
            celld = nonzeros(uint16(IB & ~IomDD) .* Inoback);
            cellm = mean(celld);
            cellstd = std(double(celld));

            % Record initial protein expression levels on Frame 1
            if i == 1
                InobackG = (1 - uint16(IB)) .* IoG;
                InobackG = uint16(IB) .* (IoG - mean(nonzeros(InobackG(:))));
                expression(SS) = mean(nonzeros(InobackG(:)));
                expressionT(SS) = mean(nonzeros(Inoback(:)));
            end

            % Focal Adhesion Segmentation: High-pass filter via median subtraction
            J = medfilt2(Inoback, [nm nm], 'symmetric');
            FAS = Inoback - J;
            FASb = imbinarize(FAS, MTALL);

            % Refine adhesions using cytoplasmic intensity threshold
            tfas = uint16(FASb) .* Inoback;
            IBFAS = tfas > (cellm + it * cellstd);

            % Morphological cleanup of segmented adhesions
            IBFASc = bwareaopen(IBFAS, 20);
            IBFASc = imclose(IBFASc, strel('disk', 1));
            IBFASc = imopen(IBFASc, strel('disk', 2));

            % Label adhesions globally, inside DMD spot, and outside DMD spot
            L = bwlabel(IBFASc);
            LIN = bwlabel(IBFASc & IomD);
            LOUT = bwlabel(IBFASc & ~IomDD);
            Madh = IBFASc & IB;

            % Extract adhesion area and intensity properties
            STATS = regionprops(L, Inoback, 'Area', 'MeanIntensity');
            Ar(i) = mean([STATS.Area]');
            ArE(i) = median([STATS.Area]');

            STATSIN = regionprops(LIN, Inoback, 'Area', 'MeanIntensity');
            ArIN(i) = mean([STATSIN.Area]');

            STATSOUT = regionprops(LOUT, Inoback, 'Area', 'MeanIntensity');
            ArOUT(i) = mean([STATSOUT.Area]');


            % Plot current frame segmentation and write to video
            figure(77); imagesc(I); axis image;
            figure(3);
            imagesc(double(IB) + double(Madh));
            axis image; colormap("jet"); clim([0 3]);
            hold on;
            BFdd = bwboundaries(IomD, 'noholes');
            for k = 1:length(BFdd)
                boundarydd = BFdd{k};
                plot(boundarydd(:, 2), boundarydd(:, 1), 'm', 'LineWidth', 2);
            end
            hold off;

            frame = getframe(gcf);
            writeVideo(v, frame);

            % Store frame-level metrics
            intsav(i) = sum(nonzeros(uint16(IBFASc) .* Inoback));
            intsavIN(i) = mean(nonzeros(uint16(IBFASc & IomD) .* Inoback));
            intsavOUT(i) = mean(nonzeros(uint16(IBFASc & ~IomDD) .* Inoback));
            intsavCIN(i) = mean(nonzeros(uint16(IB & IomD) .* Inoback));
            intsavCOUT(i) = mean(nonzeros(uint16(IB & ~IomDD) .* Inoback));

            ATotIN(i) = nnz(IBFASc & IomD);
            ATotOUT(i) = nnz(IBFASc & ~IomDD);

            NEsav(i) = max(L(:));
            NsavIN(i) = max(LIN(:));
            NsavOUT(i) = max(LOUT(:));

            IBN(i) = nnz(IB);
            Nsav(i) = mean([STATS.MeanIntensity]');
            CellA(i) = nnz(IB);

            % Adhesion area distribution histogram
            hh = histcounts([STATS.Area], [0:10:500 1000000]);
            AallH = horzcat(AallH, hh');
        end

        % Plot cumulative single-cell traces
        figure(1111); hold on; plot(1:numframes, (intsav - intsav(1)) / max(intsav - intsav(1)), 'r'); hold off;
        figure(111);  hold on; plot(1:numframes, (Nsav - Nsav(1)), 'r'); hold off;
        figure(11);   hold on; plot(1:numframes, (Ar - Ar(1)), 'r'); hold off;

        % Append single-cell metrics to dataset matrices
        NallET = horzcat(NallET, NEsav);
        AallT = horzcat(AallT, Ar);
        AEallT = horzcat(AEallT, ArE);
        NallT = horzcat(NallT, Nsav);
        IallT = horzcat(IallT, intsav);
        CellAA = horzcat(CellAA, CellA);
        IntIN = horzcat(IntIN, intsavIN);
        IntOUT = horzcat(IntOUT, intsavOUT);
        IntCIN = horzcat(IntCIN, intsavCIN);
        IntCOUT = horzcat(IntCOUT, intsavCOUT);
        AIN = horzcat(AIN, ArIN);
        AOUT = horzcat(AOUT, ArOUT);
        NIN = horzcat(NIN, NsavIN);
        NOUT = horzcat(NOUT, NsavOUT);
        ATOTIN = horzcat(ATOTIN, ATotIN);
        ATOTOUT = horzcat(ATOTOUT, ATotOUT);
        IBS = horzcat(IBS, IBN);

        if SS == 1
            AallHHT = AallH;
        else
            AallHHT = AallHHT + AallH;
        end

        close(v);
    end

    % Save workspace results for the current dataset
    save(['adhdata' num2str(dataset)]);

end


