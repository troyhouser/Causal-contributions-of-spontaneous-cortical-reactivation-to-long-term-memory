clear;
bundle = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(bundle,'vendor','spm')));
addpath(genpath(fullfile(bundle,'vendor','opennft')));
root = getenv('RTFMRI_ROOT'); dicomRoot = getenv('RTFMRI_DICOM_ROOT');
if isempty(root), root = fullfile(bundle,'data','rtfMRI_subjects'); end
if isempty(dicomRoot), dicomRoot = fullfile(bundle,'data','devs_data'); end
assert(isfolder(root) && isfolder(dicomRoot),'Set data paths or populate bundle/data');
rois = {'FFA_original','PPA_original','FFA_VVS','PPA_VVS'};
restAll = table();
results = table();
failures = table();
for s = 102:107
    sub = sprintf('s%d',s);
    d = fullfile(root,sub,'day1');
    nf = fullfile(d,'OpenNFT');
    out = fullfile(d,'Four_ROI_reactivation');
    % REST: saved spatially preprocessed volumes, same grid as ROI.
    procDir = fullfile(d,'rest/procVols');
    mot = fullfile(d,'rest/motCorrParam.txt');
    files = dir(fullfile(procDir,'procVol*.nii'));
    assert(numel(files)==266,'Expected 266 REST volumes');
    idx = cell(1,2); templates = cell(1,2);
    mu = nan(1,2); threshold = mu; rest = table();
    for j = 1:numel(rois)
        src = fullfile(out,rois{j}); dest = fullfile(src,'REST');
        if ~isfolder(dest), mkdir(dest); end
        roiFile = fullfile(dest,'TARGET_ROI.nii');
        templateFile = fullfile(dest,'TARGET_template.nii');
        copyfile(fullfile(src,'TARGET_ROI.nii'),roiFile);
        copyfile(fullfile(src,'TARGET_template.nii'),templateFile);
        R = spm_vol(roiFile); H = spm_vol(templateFile);
        assert(isequal(R.dim,H.dim),'ROI/template dimension mismatch');
        ix = find(spm_read_vols(R)>0); T = spm_read_vols(H); T = double(T(ix));
        assert(numel(ix)==200 && all(isfinite(T)) && std(T)>0);
        for f = 1:numel(files)
            H = spm_vol(fullfile(files(f).folder,files(f).name));
            assert(isequal(H.dim,R.dim),'REST/ROI dimension mismatch');
        end
        matFile = fullfile(dest,'rest_scaled.mat');
        restVoxelwiseScalProc(procDir,mot,roiFile,matFile);
        B = load(matFile); Y = double(B.voxelScalProcTimeSeries);
        assert(isequal(size(Y),[266 200]) && isequal(B.voxelIndex(:),ix(:)));
        r = corr(Y',T); valid = isfinite(r); assert(sum(valid)>1);
        m = mean(r(valid)); sd = std(r(valid),1); assert(sd>0);
        thr = m+1.5*sd; hit = valid & r>thr;
        rest = [rest; table(string(sub),string(rois{j}),m,sd,thr,sum(hit),sum(valid),100*sum(hit)/sum(valid), ...
            'VariableNames',{'Subject','ROI','Mean','SD','Threshold','Count','Valid','Percent'})];
        writetable(table((1:size(Y,1))',r,hit,'VariableNames',{'TR','Pearson','Pearson_success'}),fullfile(dest,'rest_scores.csv'));
        if j<=2, idx{j}=ix; templates{j}=T; mu(j)=m; threshold(j)=thr; end
    end
    writetable(rest,fullfile(out,'rest_pearson_thresholds.csv'));
    restAll = [restAll; rest];
    writetable(restAll,fullfile(root,'rest_pearson_thresholds_all.csv'));
    roisNF = rois(1:2);
    target = 1+mod(s,2);
    fprintf('\n========== %s | %s ==========\n',sub,rois{target});
    for run = 1:4
        if s==104 && run==4, continue; end
        try
            D = fullfile(nf,sprintf('Data_Run_%d',run),sprintf('NF_Data_%d',run));
            pf = fullfile(D,sprintf('%s_%d_P.mat',sub,run));
            mf = fullfile(D,sprintf('%s_%d_mainLoopData.mat',sub,run)); % opennft data file
            assert(isfile(pf) && isfile(mf),'Missing MAT files');
            P = load(pf);
            mainLoopData = load(mf);
            M = mainLoopData;
            assert(isfield(M,'mvpaVoxelProc'));
            assert(isfield(M,'patternNF'));
            V = M.mvpaVoxelProc;
            onlineIdx = V.voxelIndex(:);
            nT = find(all(isfinite(V.raw),2),1,'last');
            assert(~isempty(nT));
            assert(all(isfinite(V.raw(1:nT,:)),'all'),'Missing internal raw rows');
            assert(size(P.motCorrParam,1)>=nT);
            % Direct DICOM directory
            folder = fullfile(dicomRoot,sprintf('subj%d',s), 'dicoms','eager','sorted_by_series', sprintf('rt_run%d',run));
            assert(isfolder(folder),'Missing DICOM directory');
            files = dir(fullfile(folder,'*.dcm'));
            if isempty(files)
                files = dir(fullfile(folder,'**','*.dcm'));
            end
            fprintf('DICOM directory: %s\\n',folder);
            fprintf('DICOM files found: %d\\n',numel(files));
            assert(numel(files)==270,'Expected 270 DICOMs');
            instances = zeros(numel(files),1);
            for i = 1:numel(files)
                h = dicominfo(fullfile(files(i).folder,files(i).name));
                instances(i) = double(h.InstanceNumber); % ensure ordered TRs
            end
            [instances,ord] = sort(instances); % order by acquisition
            files = files(ord);
            assert(isequal(instances,(1:270)'));
            fprintf('\nRun %d | %d saved TRs\n',run,nT);
            % Test constant offsets and possible duplicated first volume.
            probe = unique([1 2 3 5 10 20 40 nT]);
            probe = probe(probe<=nT);
            bestError = Inf;
            bestMap = [];
% confirm dicom pattern extracted from raw data is same pattern used in opennft
            for duplicate = 0:1
                for offset = -1:20
                    map = (1:nT)+offset;
                    if duplicate
                        map = max(1,(1:nT)-1)+offset;
                    end
                    if min(map)<1 || max(map)>numel(files)
                        continue;
                    end
                    errors = nan(numel(probe),1);
                    for k = 1:numel(probe)
                        t = probe(k);
                        f = fullfile(files(map(t)).folder, files(map(t)).name);
                        vol = replayVolume(f,t,P,M);
                        x = double(vol(onlineIdx));
                        errors(k) = max(abs(x(:)-double(V.raw(t,:)')));
                        % Reject incorrect candidates early.
                        if errors(k)>1e-5
                            break;
                        end
                    end
                    if all(isfinite(errors))
                        e = max(errors);
                        if e<bestError
                            bestError = e;
                            bestMap = map;
                        end
                    end
                end
            end
            assert(~isempty(bestMap) && bestError<1e-5,'No DICOM mapping reproduced online raw patterns');
            fprintf('DICOM mapping validated: error %.9g\n',bestError);
            fprintf('First DICOM indices: %s\n',mat2str(bestMap(1:min(10,nT))));
            % Reconstruct both original ROIs and online reference.
            raw = nan(nT,200,3);
            for t = 1:nT
                f = fullfile(files(bestMap(t)).folder, files(bestMap(t)).name);
                vol = replayVolume(f,t,P,M);
                raw(t,:,1) = vol(idx{1});
                raw(t,:,2) = vol(idx{2});
                raw(t,:,3) = vol(onlineIdx);
                if mod(t,50)==0
                    fprintf('Reconstructed %d/%d TRs\n',t,nT);
                end
            end
            % Validate every reconstructed online raw voxel.
            delta = abs(raw(:,:,3)-double(V.raw(1:nT,:))); % subtract saved from reconstructed activity
            rawError = max(delta,[],'all');
            assert(rawError<1e-5,'Full raw validation failed');
            % Replay temporal preprocessing for all three patterns.
            scaled = nan(size(raw));
            glm = scaled;
            kalman = scaled;
            for j = 1:3
                [glm(:,:,j),kalman(:,:,j),scaled(:,:,j)] = replayTemporal(raw(:,:,j),P,M);
            end
            % Validate original online scaled pattern.
            saved = double(V.scaled(1:nT,:));
            rebuilt = scaled(:,:,3);
            assert(isequal(isfinite(saved),isfinite(rebuilt)), 'Scaled finite-value mismatch');
            delta = abs(saved-rebuilt);
            scaledError = max(delta,[],'all','omitnan');
            assert(scaledError<1e-5,'Scaled validation failed');
            fprintf('Raw validation error: %.9g\n',rawError);
            fprintf('Scaled validation error: %.9g\n',scaledError);
            % Verify online threshold crossings.
            onlineTemplate = double(M.patternNF.templateVec(:));
            onlineThreshold = M.patternNF.threshold;
            oldR = corr(saved',onlineTemplate);
            newR = corr(rebuilt',onlineTemplate);
            assert(isequal(oldR>onlineThreshold, newR>onlineThreshold),'Online reactivation decisions differ');
            % Calculate Pearson scores.
            scores = nan(nT,2);
            for j = 1:2
                scores(:,j) = corr(scaled(:,:,j)',templates{j});
                T = table((1:nT)',bestMap(:),scores(:,j), scores(:,j)>threshold(j), 'VariableNames',{'TR','DICOM','Pearson', 'Pearson_success'});
                writetable(T,fullfile(out,sprintf('Run_%d_%s_pearson_scores.csv',run,rois{j})));
            end
            % Count every valid suprathreshold volume independently for each ROI.
            for j = 1:2
                valid = isfinite(scores(:,j)); N = sum(valid);
                count = sum(valid & scores(:,j)>threshold(j));
                results = [results; table(string(sub),run,string(rois{j}),j==target,N,count,100*count/N,rawError,scaledError, ...
                    'VariableNames',{'Subject','Run','ROI','Trained','Valid','Count','Percent','Raw_error','Scaled_error'})];
            end
            save(fullfile(out,sprintf('Run_%d_rest_nf_patterns.mat',run)), ...
                'raw','glm','kalman','scaled','scores','bestMap', 'idx','templates','mu','threshold','roisNF','-v7.3');
            writetable(results,fullfile(root, 'rest_nf_reactivation.csv'));
        catch ME
            fprintf('FAILED %s Run %d: %s\n',sub,run,ME.message);
            failures = [failures; table(string(sub),run, string(ME.message),'VariableNames', ...
                {'Subject','Run','Reason'})];
            writetable(failures,fullfile(root, 'rest_nf_failures.csv'));
        end
    end
end
disp(results);
disp(failures);
% Spatial reconstruction
function vol = replayVolume(file,t,P,M)
    R = M.R;
    flags = M.flagsSpmRealign;
    d = [flags.interp*ones(3,1),flags.wrap(:)];
    [R(2).Vol,R(2).mat,R(2).dim] = getVolData(P.DataType,file,t,P.getMAT,false);
    if t==1
        mc = P.offsetMCParam;
    else
        mc = P.motCorrParam(t,:)+P.offsetMCParam;
    end
    R(2).mat = spm_matrix(mc)*R(1).mat;
    R(2).C = spm_bsplinc(R(2).Vol,d);
    resl = spm_reslice_rt(R,M.flagsSpmReslice);
    if P.isZeroPadding
        p = P.nrZeroPadVol;
        resl = resl(:,:,p+1:end-p);
    end
    vol = zeros(size(resl));
    spm_smooth(resl,vol,M.gKernel);
end
% Temporal reconstruction
function [glm,kalman,scaled] = replayTemporal(Y,P,M)
    [nT,nVox] = size(Y);
    glm = nan(nT,nVox);
    kalman = glm;
    scaled = glm;
    P.motCorrParam(1,:) = 0.00001;
    if P.isAutoRTQA
        nrRegrToCorrect = 2;
        slWind = P.NrOfVolumes-P.nrSkipVol;
    else
        nrRegrToCorrect = 8;
        slWind = P.basBlockLength*P.nrBlocksInSlidingWindow;
    end
    step = P.nrBasFct+nrRegrToCorrect;
    S = repmat(M.mvpaVoxelProc.S(1),nVox,1);
    for v = 1:nVox
        S(v).Q = 0;
        S(v).R = 0;
        S(v).P = 0;
        S(v).x = 0;
    end
    posSpike = zeros(nVox,1);
    negSpike = posSpike;
    posMin = posSpike;
    posMax = posSpike;
    Yglm = Y;
    if P.cglmAR1
        Yglm(1,:) = (1-P.aAR1).*Y(1,:);
        for t = 2:nT
            Yglm(t,:) = Y(t,:)-P.aAR1.*Yglm(t-1,:);
        end
    end
    for t = 1:nT
        X = ones(t,1);
        if t>=step
            X = [X P.linRegr(1:t)];
        end
        if t>=2*step
            X = [X zscore(P.motCorrParam(1:t,:))];
        end
        if P.cglmAR1
            X = arRegr(P.aAR1,X);
        end
        if t>=3*step && ~P.isAutoRTQA
            X = [X M.signalPreprocGlmDesign(1:t,:)];
        end
        beta = pinv(X)*Yglm(1:t,:);
        if t>=3*step && ~P.isAutoRTQA
            ns = M.nrSignalPreprocGlmDesign;
            if ns>0
                beta(end-ns+1:end,:) = 0;
            end
        end
        residual = Yglm(1:t,:)-X*beta;
        glm(t,:) = residual(end,:);
        for v = 1:nVox
            h = glm(1:t,v);
            h = h(isfinite(h));
            if isempty(h), continue; end
            sd = std(h);
            S(v).Q = .25*sd^2;
            S(v).R = sd^2;
            [kalman(t,v),S(v),posSpike(v),negSpike(v)] = modifKalman(.9*sd,glm(t,v),S(v), posSpike(v),negSpike(v));
            initLim = .005*mean(Y(1:t,v),'omitnan');
            [scaled(t,v),posMin(v),posMax(v)] = scaleTimeSeries(kalman(1:t,v)',t,slWind, initLim,posMin(v),posMax(v),P);
        end
    end
end
