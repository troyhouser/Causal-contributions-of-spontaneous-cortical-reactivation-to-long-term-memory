function restVoxelwiseScalProc(procDir, motionFile, roiFile, outFile)

% ============================================================
% REST VOXELWISE scalProcTimeSeries REPLAY
%
% Replays saved REST procVols through the same basic OpenNFT
% voxelwise processing chain used for realtime MVPA:
%
% procVol
%   -> incremental GLM
%   -> modifKalman
%   -> scaleTimeSeries
%
% The TARGET ROI is defined AFTER REST by the localizer.
%
% OUTPUT MATRICES ARE:
%       time x voxel
% ============================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf('REST VOXELWISE scalProcTimeSeries REPLAY\n');
fprintf('============================================================\n');


%% ============================================================
% LOAD TARGET ROI
% ============================================================

Vroi = spm_vol(roiFile);
roiVol = spm_read_vols(Vroi) > 0;

voxelIndex = find(roiVol);
voxelIndex = voxelIndex(:);

nVox = numel(voxelIndex);

fprintf('TARGET voxels: %d\n', nVox);

if nVox ~= 200
    error('Expected exactly 200 TARGET voxels; found %d',nVox);
end


%% ============================================================
% FIND procVol FILES
% ============================================================

files = dir(fullfile(procDir,'procVol*.nii'));

if isempty(files)
    error('No procVol*.nii files found in %s',procDir);
end

nums = nan(numel(files),1);

for ii = 1:numel(files)

    tok = regexp( files(ii).name, 'procVol(\d+)', 'tokens','once');

    if isempty(tok)
        error('Cannot parse procVol number: %s',files(ii).name);
    end

    nums(ii) = str2double(tok{1});

end

[nums,ord] = sort(nums);
files = files(ord);

nT = numel(files);

fprintf('REST procVols: %d\n',nT);

if ~isequal(nums(:),(1:nT)')
    error('procVol numbering is not contiguous 1:%d',nT);
end


%% ============================================================
% LOAD MOTION PARAMETERS
% ============================================================

mot = load(motionFile);

fprintf('Motion matrix: %d x %d\n',size(mot,1),size(mot,2));

if size(mot,1) ~= nT
    error('Motion rows (%d) != procVols (%d)', size(mot,1),nT);
end

if size(mot,2) ~= 6
    error('Expected 6 motion regressors; found %d', size(mot,2));
end

% OpenNFT explicitly avoids exact zero alignment in preprSig.
mot(1,:) = 0.00001;


%% ============================================================
% LOAD RAW 200-VOXEL REST SERIES
% ============================================================

voxelRawTimeSeries = nan(nT,nVox);

for tt = 1:nT

    fname = fullfile(procDir,files(tt).name);

    V = spm_vol(fname);
    vol = double(spm_read_vols(V));

    if ~isequal(size(vol),size(roiVol))
        error('%s has dimensions %s; ROI has %s', files(tt).name, mat2str(size(vol)), mat2str(size(roiVol)));
    end

    voxelRawTimeSeries(tt,:) = vol(voxelIndex)';

end

fprintf('Raw matrix: %d x %d\n', size(voxelRawTimeSeries,1), size(voxelRawTimeSeries,2));


%% ============================================================
% OPENNFT PARAMETERS
% ============================================================

% From live setupProcParams.m
P = struct();

P.isAutoRTQA = false;

% Sliding window is effectively disabled in the live setup:
P.nrBlocksInSlidingWindow = 100;

% For REST replay, setting basBlockLength=nT makes:
%
%   slWind = nT * 100
%
% and therefore scaleTimeSeries always follows its cumulative
% first-period branch rather than attempting task-condition
% transitions that do not exist during REST.
P.basBlockLength = nT;

P.vectEncCond = ones(1,nT);

slWind = P.basBlockLength * P.nrBlocksInSlidingWindow;


%% ============================================================
% incremental GLM
%
% Match the non-AutoRTQA OpenNFT progression:
%
% nrRegrToCorrect = 8
%
% Before 8 observations:
%       intercept
%
% Before 16 observations:
%       intercept + linear
%
% Thereafter:
%       intercept + linear + 6 motion
%
% ============================================================

nrRegrToCorrect = 8;
nrBasFct = 0;

regrStep = nrBasFct + nrRegrToCorrect;

% Fixed full-run linear regressor.
% Each cumulative cGLM uses its prefix, matching P.linRegr(1:t).
linRegr = linspace(-1,1,nT)';

voxelGlmProcTimeSeries = nan(nT,nVox);


for tt = 1:nT

    Y = voxelRawTimeSeries(1:tt,:);

    if tt < regrStep

        X = ones(tt,1);

    elseif tt < 2*regrStep

        X = [ones(tt,1), linRegr(1:tt)];

    else

        % Live preprSig uses cumulative z-scored motion:
        %
        % zscore(P.motCorrParam(1:tt,:))
        %
        motZ = zscore(mot(1:tt,:));

        % Protect against any zero-variance motion column.
        motZ(~isfinite(motZ)) = 0;

        X = [ones(tt,1),linRegr(1:tt), motZ];
    end


    % Residualize all 200 voxels simultaneously.
    beta = pinv(X) * Y;
    resid = Y - X*beta;

    voxelGlmProcTimeSeries(tt,:) = resid(end,:);


    if tt == 1 || mod(tt,25)==0 || tt==nT
        fprintf( 'cGLM %3d/%d  mean=%+.6f sd=%.6f\n', ...
            tt,nT, mean(voxelGlmProcTimeSeries(tt,:),'omitnan'), std(voxelGlmProcTimeSeries(tt,:),'omitnan'));
    end
end


%% ============================================================
% VOXELWISE KALMAN + scaleTimeSeries
%
% Exact initialization from live setupProcParams.m:
%
% S.Q = 0
% S.P = S.Q
% S.x = 0
%
% spike counters = 0
% tmp_posMin = 0
% tmp_posMax = 0
%
% Then at every TR:
%
% tmpStd = std(glm history)
% Q = .25 * tmpStd^2
% R = tmpStd^2
% threshold = .9 * tmpStd
%
% ============================================================

voxelKalmanProcTimeSeries = nan(nT,nVox);
voxelScalProcTimeSeries   = nan(nT,nVox);

S = repmat(struct('Q',0, 'P',0, 'x',0, 'R',0), nVox,1);

fPositDerivSpike = zeros(nVox,1);
fNegatDerivSpike = zeros(nVox,1);

tmp_posMin = zeros(nVox,1);
tmp_posMax = zeros(nVox,1);

% OpenNFT:
%
% initLim = .005 * mean(rawTimeSeries(indRoi,:))
%
% Because the live arrays contain future zeros, this is based on
% the current stored time series. For the offline replay we
% reproduce the cumulative value explicitly at each TR.

for tt = 1:nT
    for vv = 1:nVox
        % ----------------------------------------------------
        % OpenNFT's GLM history
        % ----------------------------------------------------
        glmHist = voxelGlmProcTimeSeries(1:tt,vv);
        tmpStd = std(glmHist);
        if ~isfinite(tmpStd)
            tmpStd = 0;
        end
        % ----------------------------------------------------
        % Same dynamic Kalman parameters as preprSig.m
        % ----------------------------------------------------

        S(vv).Q = .25 * tmpStd^2;
        S(vv).R = tmpStd^2;
        kalmThreshold = .9 * tmpStd;

        % Avoid pathological 0/0 in the first observation.
        %
        % At t=1 the cGLM residual is exactly zero. The OpenNFT
        % state is also initialized at zero, so the corresponding
        % filtered output is zero.
        if tt == 1 || ...
                (S(vv).P == 0 && S(vv).Q == 0 && S(vv).R == 0)

            kalmOut = 0;
        else

            [kalmOut, S(vv), fPositDerivSpike(vv), fNegatDerivSpike(vv) ] = modifKalman(kalmThreshold, ...
                voxelGlmProcTimeSeries(tt,vv), S(vv), ...
                fPositDerivSpike(vv), fNegatDerivSpike(vv));
        end

        voxelKalmanProcTimeSeries(tt,vv) = kalmOut;


        % ----------------------------------------------------
        % OpenNFT initLim
        % ----------------------------------------------------

        initLim = .005 * mean(voxelRawTimeSeries(1:tt,vv),'omitnan');


        % ----------------------------------------------------
        % Same scaleTimeSeries.m
        %
        % Function expects complete history with current TR
        % indexed by tt.
        % ----------------------------------------------------

        kalHist = voxelKalmanProcTimeSeries(1:tt,vv)';
        [scaledOut, tmp_posMin(vv), tmp_posMax(vv)] = scaleTimeSeries(kalHist, tt, slWind, initLim, tmp_posMin(vv), tmp_posMax(vv), P);
        voxelScalProcTimeSeries(tt,vv) = scaledOut;

    end


    if tt == 1 || mod(tt,25)==0 || tt==nT

        fprintf(['SCALE %3d/%d  ' ...
             'mean=%+.6f sd=%.6f ' ...
             'min=%+.6f max=%+.6f\n'], ...
            tt,nT, mean(voxelScalProcTimeSeries(tt,:),'omitnan'), ...
            std(voxelScalProcTimeSeries(tt,:),'omitnan'), ...
            min(voxelScalProcTimeSeries(tt,:)), max(voxelScalProcTimeSeries(tt,:)));

    end

end



%% ============================================================
% REST TEMPLATE CORRELATION THRESHOLD
%
% Correlate each REST voxelwise-scaled 200-voxel pattern with
% the TARGET localizer template.
%
% threshold = mean(r) + 1.5 * population SD(r)
% ============================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf('REST TEMPLATE CORRELATION THRESHOLD\n');
fprintf('============================================================\n');

templateDir = fileparts(roiFile);
templateFile = fullfile(templateDir, 'TARGET_template.nii');

if ~exist(templateFile,'file')
    templateFile = fullfile(templateDir,'TARGET_template.nii.gz');

end

if ~exist(templateFile,'file')
    error('TARGET template not found in %s',templateDir);
end


% ------------------------------------------------------------
% Load TARGET template
% ------------------------------------------------------------

Vtempl = spm_vol(templateFile);
templateVol = double(spm_read_vols(Vtempl));

if ~isequal(size(templateVol),size(roiVol))
    error('TARGET template/ROI dimensions differ.');
end

templateVec = double(templateVol(voxelIndex));
templateVec = templateVec(:);

if std(templateVec) == 0
    error('TARGET template has zero variance.');
end


% ------------------------------------------------------------
% REST spatial correlations
% ------------------------------------------------------------

restTemplateCorrelation = nan(nT,1);

for tt = 1:nT
    currentVec = double(voxelScalProcTimeSeries(tt,:)');
    valid = isfinite(currentVec) & isfinite(templateVec);
    if sum(valid) >= 3 && std(currentVec(valid)) > 0 && std(templateVec(valid)) > 0
        C = corrcoef(currentVec(valid), templateVec(valid));
        restTemplateCorrelation(tt) = C(1,2);
    end
end


validR = restTemplateCorrelation(isfinite(restTemplateCorrelation));

if numel(validR) < 2
    error('Fewer than 2 valid REST correlations.');
end


% ------------------------------------------------------------
% THRESHOLD
% ------------------------------------------------------------
restCorrelationMean = mean(validR);
% population SD
restCorrelationSD = std(validR,1);
restCorrelationThreshold = restCorrelationMean + 1.5 * restCorrelationSD;
fprintf('Valid correlations: %d / %d\n', numel(validR),nT);
fprintf('Mean r:    %+.10f\n', restCorrelationMean);
fprintf('SD r:      %.10f\n', restCorrelationSD);
fprintf('Threshold: %+.10f\n', restCorrelationThreshold);
fprintf('Min r:     %+.10f\n',min(validR));
fprintf('Max r:     %+.10f\n',max(validR));
fprintf('\nPercentiles:\n');
fprintf('   5%% = %+.6f\n',prctile(validR,5));
fprintf('  25%% = %+.6f\n',prctile(validR,25));
fprintf('  50%% = %+.6f\n',prctile(validR,50));
fprintf('  75%% = %+.6f\n',prctile(validR,75));
fprintf('  95%% = %+.6f\n',prctile(validR,95));


% ------------------------------------------------------------
% WRITE THRESHOLD FILES USED BY OPENNFT
% ------------------------------------------------------------

thresholdFile = fullfile(templateDir, 'TARGET_threshold.txt');
meanFile = fullfile(templateDir, 'TARGET_rest_mean.txt');
sdFile = fullfile(templateDir, 'TARGET_rest_sd.txt');
fid = fopen(thresholdFile,'w');
fprintf(fid,'%.10f\n',restCorrelationThreshold);
fclose(fid);
fid = fopen(meanFile,'w');
fprintf(fid,'%.10f\n',restCorrelationMean);
fclose(fid);
fid = fopen(sdFile,'w');
fprintf(fid,'%.10f\n',restCorrelationSD);
fclose(fid);

% ------------------------------------------------------------
% ALSO SAVE UNDER REST
% ------------------------------------------------------------

restDir = fileparts(outFile);
fid = fopen(fullfile(restDir,'TARGET_threshold.txt'), 'w');
fprintf(fid,'%.10f\n',restCorrelationThreshold);
fclose(fid);
fid = fopen( fullfile(restDir,'TARGET_rest_mean.txt'), 'w');
fprintf(fid,'%.10f\n',restCorrelationMean);
fclose(fid);
fid = fopen( fullfile(restDir,'TARGET_rest_sd.txt'), 'w');
fprintf(fid,'%.10f\n',restCorrelationSD);
fclose(fid);


% ------------------------------------------------------------
% SAVE FULL CORRELATION SERIES
% ------------------------------------------------------------

corrFile = fullfile(restDir, 'TARGET_rest_scaled_correlations.tsv');
writematrix(restTemplateCorrelation, corrFile, 'FileType','text', 'Delimiter','tab');
fprintf('\nSaved OpenNFT threshold:\n');
fprintf('  %s\n',thresholdFile);
fprintf('============================================================\n');


%% ============================================================
% SAVE
% ============================================================

save(outFile, 'voxelIndex', 'voxelRawTimeSeries', 'voxelGlmProcTimeSeries', 'voxelKalmanProcTimeSeries', 'voxelScalProcTimeSeries', 'mot', '-v7.3');


% Also save simple TSV for Python/Jupyter.
[outDir,outName,~] = fileparts(outFile);
tsvFile = fullfile(outDir, [outName '.tsv']);
writematrix(voxelScalProcTimeSeries,tsvFile, 'FileType','text','Delimiter','tab');


fprintf('\n');
fprintf('============================================================\n');
fprintf('REST REPLAY COMPLETE\n');
fprintf('============================================================\n');
fprintf('TRs:       %d\n',nT);
fprintf('Voxels:    %d\n',nVox);
fprintf('Output:    %s\n',outFile);
fprintf('Scaled TSV:%s\n',tsvFile);
fprintf('\n');

fprintf('Final scaled matrix:\n');
fprintf('  mean = %+.8f\n',mean(voxelScalProcTimeSeries(:),'omitnan'));
fprintf('  SD   = %.8f\n',std(voxelScalProcTimeSeries(:),'omitnan'));
fprintf('  min  = %+.8f\n',min(voxelScalProcTimeSeries(:)));
fprintf('  max  = %+.8f\n',max(voxelScalProcTimeSeries(:)));
fprintf('============================================================\n');

end
