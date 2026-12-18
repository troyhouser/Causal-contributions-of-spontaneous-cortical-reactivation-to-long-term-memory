function [vol, mat, dim] = getVolData(dataType, fileName, indVol, useGetMAT, useTCPData)

P = evalin('base', 'P');
mainLoopData = evalin('base', 'mainLoopData');

if useTCPData, tcp = evalin('base', 'tcp'); end

if isfield(mainLoopData,'matTemplMotCorr')
    matTemplMotCorr = mainLoopData.matTemplMotCorr;
    dimTemplMotCorr = mainLoopData.dimTemplMotCorr;
else
    matTemplMotCorr = [];
    dimTemplMotCorr = [];
end

vol = [];
dim = [];
mat = [];

switch dataType
    case 'DICOM'
        if useTCPData && (indVol > 1)
            while ~tcp.BytesAvailable, pause(0.01); end
            [hdr, vol] = tcp.ReceiveScan;
            dim = hdr.Dimensions;
            mat = hdr.mat;
        else
            while isempty(vol) || contains(lastwarn,'Suspicious fragmentary file')
                vol = double(dicomread(fileName));
            end
            dicomInfoVol = dicominfo(fileName);

            isMultiFrame = ...
                isfield(dicomInfoVol,'NumberOfFrames') && ...
                double(dicomInfoVol.NumberOfFrames) > 1;

            if P.isDicomSiemensXA30 || isMultiFrame

                if isempty(matTemplMotCorr)
                    dim = [ ...
                        double(dicomInfoVol.Rows), ...
                        double(dicomInfoVol.Columns), ...
                        double(dicomInfoVol.NumberOfFrames) ...
                    ];
                else
                    dim = dimTemplMotCorr;
                end

                vol = squeeze(vol);

                % Normalize enhanced/multiframe DICOM to:
                % Rows x Columns x Frames.
                %
                % Some DICOM readers return:
                % Frames x Rows x Columns.
                if size(vol,1) == double(dicomInfoVol.NumberOfFrames) && ...
                   size(vol,2) == double(dicomInfoVol.Rows) && ...
                   size(vol,3) == double(dicomInfoVol.Columns)

                    vol = permute(vol,[2 3 1]);
                end

                % At this point the volume MUST be:
                % Rows x Columns x Frames.
                expectedSize = [ ...
                    double(dicomInfoVol.Rows), ...
                    double(dicomInfoVol.Columns), ...
                    double(dicomInfoVol.NumberOfFrames) ...
                ];

                if ~isequal(size(vol), expectedSize)
                    error( ...
                        'Unexpected multiframe DICOM size: %s; expected %s', ...
                        mat2str(size(vol)), ...
                        mat2str(expectedSize));
                end

                % Siemens XA enhanced/multiframe orientation.
                %
                % Verified against dcm2niix conversion of the EXACT
                % same DICOM:
                %
                % rot90(vol,3):
                %   r             = 1.00000000
                %   mean abs diff = 0
                %   max diff      = 0
                %
                % Apply regardless of whether MATLAB originally returned
                % Frames x Rows x Columns OR Rows x Columns x Frames.
                vol = rot90(vol,3);

            else
                if isempty(matTemplMotCorr)
                    dicomInfoVol = dicominfo(fileName);
                    mxAct      = double(dicomInfoVol.AcquisitionMatrix(1));
                    if (mxAct == 0)
                        mxAct = double(dicomInfoVol.AcquisitionMatrix(3));
                    end
                    MatrixSizeX_Act = mxAct;
                    dim = [MatrixSizeX_Act, MatrixSizeX_Act, double(P.NrOfSlices)];
                else
                    dim = dimTemplMotCorr;
                end
                [slNrImg2DdimX, slNrImg2DdimY, img2DdimX, img2DdimY] = getMosaicDim(dim);
                vol = img2Dvol3D(vol, slNrImg2DdimX, slNrImg2DdimY, dim);
            end

            if useGetMAT && isempty(matTemplMotCorr)
                mat = getMAT(dicomInfoVol, dim, P);
            else
                mat = matTemplMotCorr;
            end

        end
        if P.isZeroPadding
            zeroPadVol = zeros(dim(1),dim(2),P.nrZeroPadVol);
            dim(3) = dim(3)+P.nrZeroPadVol*2;
            vol = cat(3, cat(3, zeroPadVol, dcmData), zeroPadVol);
        end
    case 'IMAPH'
        % Note, possibly corrupted Phillips rt data export
        vol  = spm_read_vols(spm_vol(fileName));
        % If necessary, flip rt time-series so that it matches the template
        % set in setupFirstVolume.m, setupProcParams.m, selectROI.m
        vol  = fliplr(vol);
        mat = matTemplMotCorr;
        dim = dimTemplMotCorr;
        if P.isZeroPadding
            zeroPadVol = zeros(dim(1),dim(2),P.nrZeroPadVol);
            dim(3) = dim(3)+P.nrZeroPadVol*2;
            vol = cat(3, cat(3, zeroPadVol, vol), zeroPadVol);
        end
    case 'NII'
        vol_info = spm_vol(fileName);
        mat = vol_info.mat;
        dim = vol_info.dim;
        vol = spm_read_vols(spm_vol(fileName));
        if P.isZeroPadding
            zeroPadVol = zeros(dim(1),dim(2),P.nrZeroPadVol);
            dim(3) = dim(3)+P.nrZeroPadVol*2;
            vol = cat(3, cat(3, zeroPadVol, vol), zeroPadVol);
        end
end

end